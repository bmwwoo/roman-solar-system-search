"""Aggregate HLWAS-tiling short-arc results: slow (TNO-like) motion candidates among bright point sources, checked against Legacy Survey DR10."""
import glob, sys, io, time, urllib.request, urllib.parse, numpy as np, pandas as pd
from scipy.spatial import cKDTree
A = []
for f in sorted(glob.glob('data/hlwas/*_src.parquet')):
    R = pd.read_parquet(f); nmax = R.n.max()
    b = R[(R.n == nmax) & (R.sn > 30) & (R.ell < 0.3)]
    R['vx'] -= b.vx.median(); R['vy'] -= b.vy.median()
    # velocity scatter vs S/N (bins) from the bulk
    R['svx'] = np.nan; R['svy'] = np.nan
    for n_ in (2, 3):
        for lo, hi in ((10, 15), (15, 20), (20, 30), (30, 50), (50, 100), (100, 1e9)):
            m = (R.n == n_) & (R.sn >= lo) & (R.sn < hi) & (R.ell < 0.3)
            if m.sum() > 30:
                R.loc[m, 'svx'] = 1.4826 * np.median(abs(R.vx[m] - np.median(R.vx[m]))); R.loc[m, 'svy'] = 1.4826 * np.median(abs(R.vy[m] - np.median(R.vy[m])))
    A.append(R)
R = pd.concat(A, ignore_index=True); print('tiles', len(A), 'sources', len(R))
G = np.load('data/K/stack/vgrid.npz'); tr = cKDTree(np.c_[G['vE'], G['vN']])
pt = R[(R.ell < 0.3) & (R.ext < 0.5) & (R.sn > 15) & R.svx.notna() & (R.n >= 2)].copy()
# significance of motion and consistency with the TNO velocity wedge
pt['z0'] = np.hypot(pt.vx / pt.svx, pt.vy / pt.svy)
d, j = tr.query(np.c_[pt.vx, pt.vy]); pt['zw'] = np.hypot((pt.vx - G['vE'][j]) / pt.svx, (pt.vy - G['vN'][j]) / pt.svy); pt['Dw'] = G['D'][j]
# also require the best wedge point within 2.5 sigma to be a real motion: project
c = pt[(pt.z0 > 3.5) & (pt.zw < 2.0) & (pt.vx < -0.25) & (pt.chi1 < 12)].copy()
print('point sources', len(pt), 'slow-motion candidates', len(c)); print(c.groupby('n').size())
# --- Legacy Survey DR10 counterparts
def ls(ra, dec, rad=1.2 / 3600):
    q = f"SELECT ra,dec,type,mag_g,mag_i,mag_z FROM ls_dr10.tractor WHERE 't'=q3c_radial_query(ra,dec,{ra:.6f},{dec:.6f},{rad:.6f})"
    for a in range(4):
        try:
            u = 'https://datalab.noirlab.edu/tap/sync?' + urllib.parse.urlencode(dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=q))
            return pd.read_csv(io.StringIO(urllib.request.urlopen(u, timeout=120).read().decode()))
        except Exception as e: err = e; time.sleep(3)
    return None
from concurrent.futures import ThreadPoolExecutor
c = c.sort_values('mag').reset_index(drop=True)
with ThreadPoolExecutor(6) as ex: res = list(ex.map(lambda r: ls(r.ra, r.dec), c.itertuples()))
c['ls_n'] = [(-1 if x is None else len(x)) for x in res]
c['ls_z'] = [np.nan if (x is None or not len(x)) else x.mag_z.replace([np.inf, -np.inf], np.nan).min() for x in res]
c['ls_sep'] = [np.nan if (x is None or not len(x)) else (np.hypot((x.ra - r.ra) * np.cos(np.radians(r.dec)), x.dec - r.dec) * 3600).min() for x, r in zip(res, c.itertuples())]
c.to_csv('data/hlwas/slow_cands.csv', index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_rows', 500)
o = c[c.ls_n == 0]
print('orphans (no LS DR10 source within 1.2"):', len(o), 'of', len(c), ' query failures', (c.ls_n < 0).sum())
print(o[['root', 'ra', 'dec', 'n', 'sn', 'mag', 'kron', 'vx', 'vy', 'rate', 'pa', 'z0', 'zw', 'Dw', 'chi1', 'ell', 'fwhm', 'sharp', 'flag', 'ndet']].round(3).to_string())
print('bright with counterparts (sanity):'); print(c[c.ls_n > 0].head(15)[['root', 'ra', 'dec', 'n', 'sn', 'mag', 'vx', 'vy', 'z0', 'zw', 'ls_z', 'ls_sep']].round(3).to_string())
