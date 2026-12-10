"""Very slow movers (r > ~250 AU) from the three deep per-filter co-add catalogues of field K: sources present in one epoch only
that line up F146 -> F106 -> F158 with constant velocity.  -> data/K/coadd/triplets.csv"""
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
E = pd.read_csv('data/K/exptable.csv'); e1 = E[E.det == 1]; T = {f: e1[e1.filt == f].mjd_mid.mean() * 24 for f in ('f146', 'f106', 'f158')}
dt12, dt23 = T['f106'] - T['f146'], T['f158'] - T['f106']; print('epoch separations (h): %.2f %.2f' % (dt12, dt23))
cd = np.cos(np.radians(-19.93)); C = {}
for f in T:
    a = pd.read_parquet(f'data/K/coadd/{f}.parquet'); a['x'] = (a.ra_centroid - 303.1226) * cd * 3600; a['y'] = (a.dec_centroid + 19.9260) * 3600
    a['sn'] = a.psf_flux / a.psf_flux_err; a['mag'] = 31.4 - 2.5 * np.log10(a.psf_flux.clip(lower=1e-3)); C[f] = a
ref = C['f106']; tr = cKDTree(ref[['x', 'y']].values)
for f in ('f146', 'f158'):                      # register to F106 with bright compact sources
    a = C[f]; b = a[(a.sn > 50) & (a.ellipticity < 0.2)]; d, j = tr.query(b[['x', 'y']].values); m = d < 0.15
    ox, oy = np.median(b.x.values[m] - ref.x.values[j[m]]), np.median(b.y.values[m] - ref.y.values[j[m]]); a['x'] -= ox; a['y'] -= oy
    d, j = tr.query(b[['x', 'y']].values - [ox, oy]); print(f, 'offset vs f106 (mas): %.1f %.1f  matched %d  scatter %.0f mas' % (ox * 1000, oy * 1000, m.sum(), 1000 * np.median(d[d < 0.15])))
trees = {f: cKDTree(C[f][['x', 'y']].values) for f in T}; O = {}
for f in T:
    a = C[f]; ok = (a.sn > 6) & (a.psf_flags == 0) & (a.ellipticity < 0.6) & (a.semimajor < 3.5); orph = ok.values.copy()
    for g in T:
        if g != f: d, _ = trees[g].query(a[['x', 'y']].values); orph &= d > 0.30
    dn, _ = trees[f].query(a[['x', 'y']].values, k=2); orph &= dn[:, 1] > 0.6          # isolated within its own catalogue
    O[f] = a[orph].reset_index(drop=True); print(f, 'S/N>6 compact:', ok.sum(), ' orphans:', orph.sum())
o1, o2, o3 = O['f146'], O['f106'], O['f158']; t2 = cKDTree(o2[['x', 'y']].values); t3 = cKDTree(o3[['x', 'y']].values)
RMAX = 0.30 * dt12; pairs = t2.query_ball_point(o1[['x', 'y']].values, RMAX); rows = []
for i, js in enumerate(pairs):
    for j in js:
        dx, dy = o2.x[j] - o1.x[i], o2.y[j] - o1.y[i]; d = np.hypot(dx, dy)
        if d < 0.012 * dt12: continue
        px, py = o2.x[j] + dx * dt23 / dt12, o2.y[j] + dy * dt23 / dt12; tol = 0.10 + 0.08 * d
        for k in t3.query_ball_point([px, py], tol):
            rows.append(dict(i=i, j=j, k=k, ra=o2.ra_centroid[j], dec=o2.dec_centroid[j], vE=dx / dt12, vN=dy / dt12, rate=d / dt12, pa=np.degrees(np.arctan2(dx, dy)) % 360,
                             miss=np.hypot(o3.x[k] - px, o3.y[k] - py), sn1=o1.sn[i], sn2=o2.sn[j], sn3=o3.sn[k], m1=o1.mag[i], m2=o2.mag[j], m3=o3.mag[k], e1=o1.ellipticity[i], e2=o2.ellipticity[j], e3=o3.ellipticity[k]))
R = pd.DataFrame(rows); R.to_csv('data/K/coadd/triplets.csv', index=False); print('triplets', len(R))
if len(R):
    R['dpa'] = (R.pa - 257 + 180) % 360 - 180; R['mspread'] = R[['m1', 'm2', 'm3']].max(axis=1) - R[['m1', 'm2', 'm3']].min(axis=1)
    G = R[(R.mspread < 1.2)]
    print('by direction sector (expected reflex direction PA 257):'); print(pd.cut(G.dpa, [-180, -135, -90, -45, -20, 20, 45, 90, 135, 180]).value_counts().sort_index().to_string())
    pd.set_option('display.width', 230); print(G[abs(G.dpa) < 25].sort_values('sn2', ascending=False).head(25).round(3).to_string())
