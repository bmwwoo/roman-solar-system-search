"""Bright Roman point sources in the HLWAS tiles with no Legacy Survey DR10 counterpart (candidate movers)."""
import io, os, time, urllib.request, urllib.parse, numpy as np, pandas as pd
from scipy.spatial import cKDTree
from concurrent.futures import ThreadPoolExecutor
R = pd.read_parquet('data/hlwas/all_src.parquet')
def ls(root, ra, dec):
    f = f'data/hlwas/ls/{root}.csv'
    if os.path.exists(f) and os.path.getsize(f) > 1000: return pd.read_csv(f)
    q = f"SELECT ra,dec,type,mag_g,mag_i,mag_z,maskbits FROM ls_dr10.tractor WHERE 't'=q3c_radial_query(ra,dec,{ra:.5f},{dec:.5f},0.56)"
    for a in range(4):
        try:
            u = 'https://datalab.noirlab.edu/tap/sync?' + urllib.parse.urlencode(dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', MAXREC=3000000, QUERY=q))
            s = urllib.request.urlopen(u, timeout=600).read().decode()
            if s.startswith('ra,'): open(f, 'w').write(s); return pd.read_csv(io.StringIO(s))
        except Exception as e: time.sleep(5)
    return None
cen = R.groupby('root').agg(ra=('ra', 'median'), dec=('dec', 'median'))
with ThreadPoolExecutor(3) as ex: L = dict(zip(cen.index, ex.map(lambda r: ls(r.Index, r.ra, r.dec), cen.itertuples())))
out = []
for root, g in R.groupby('root'):
    l = L[root]
    if l is None: print('LS failed', root); continue
    cd = np.cos(np.radians(g.dec.median())); t = cKDTree(np.c_[l.ra * cd, l.dec])
    d, j = t.query(np.c_[g.ra * cd, g.dec]); b = (g.sn > 50) & (d * 3600 < 0.5)
    dra = np.median((g.ra.values[b] - l.ra.values[j[b]]) * cd) * 3600; ddec = np.median(g.dec.values[b] - l.dec.values[j[b]]) * 3600
    d, j = t.query(np.c_[(g.ra - dra / 3600 / cd) * cd, g.dec - ddec / 3600]); k = t.query_ball_point(np.c_[(g.ra - dra / 3600 / cd) * cd, g.dec - ddec / 3600], 3.0 / 3600, return_length=True)
    g = g.assign(ls_sep=d * 3600, ls_z=l.mag_z.values[j], ls_i=l.mag_i.values[j], ls_g=l.mag_g.values[j], ls_type=l.type.values[j], ls_n3=k, off_ra=dra, off_dec=ddec, ls_rows=len(l))
    out.append(g)
A = pd.concat(out, ignore_index=True); A.to_parquet('data/hlwas/all_src_ls.parquet', index=False)
pt = A[(A.ell < 0.35) & (A.ext < 0.5) & (A.sn > 20) & (A.n >= 2)]
print('tiles', A.root.nunique(), 'offsets mas', (A.groupby('root').off_ra.first() * 1e3).round(0).describe()[['min', 'max']].tolist(), (A.groupby('root').off_dec.first() * 1e3).round(0).describe()[['min', 'max']].tolist())
print(pt.groupby(pd.cut(pt.mag, [14, 18, 19, 20, 21, 21.5, 22, 22.5, 23, 23.5, 24]), observed=True).agg(N=('mag', 'size'), orphan1=('ls_sep', lambda x: (x > 1.0).mean()), orph_n=('ls_sep', lambda x: (x > 1.0).sum()), med_sep=('ls_sep', 'median')).round(4))
