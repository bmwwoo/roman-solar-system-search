"""Velocity search region for shift-and-stack of field K: apparent motions (arcsec/hr, east/north) of bound prograde orbits r=28..3000 AU seen from Roman.
writes data/K/stack/vgrid.npz"""
import numpy as np, pandas as pd
from astropy.time import Time
from astropy.coordinates import get_body_barycentric_posvel
import astropy.units as u
AU = 1.495978707e8; GM = 1.32712440018e11  # km^3/s^2
E = pd.read_csv('data/K/exptable.csv'); e = E.drop_duplicates(['root', 'exp']).sort_values('mjd_mid')
tm = 0.5 * (e.mjd_mid.min() + e.mjd_mid.max()); i0 = np.argmin(abs(e.eph_mjd.values - tm)); r0 = e.iloc[i0]
tt = Time(r0.eph_mjd, format='mjd', scale='utc'); sp, sv = get_body_barycentric_posvel('sun', tt)
po = np.array([r0.ox, r0.oy, r0.oz]) - sp.xyz.to_value(u.km); vo = np.array([r0.ovx, r0.ovy, r0.ovz]) - sv.xyz.to_value(u.km / u.s)
# observer acceleration by finite difference of ephemeris velocities
a = (e[['ovx', 'ovy', 'ovz']].values[-1] - e[['ovx', 'ovy', 'ovz']].values[0]) / ((e.eph_mjd.values[-1] - e.eph_mjd.values[0]) * 86400)
ra0, dec0 = np.radians(303.1226), np.radians(-19.9260)
los = np.array([np.cos(dec0) * np.cos(ra0), np.cos(dec0) * np.sin(ra0), np.sin(dec0)])
east = np.array([-np.sin(ra0), np.cos(ra0), 0]); north = np.cross(los, east)
eps = np.radians(23.4392911); pole = np.array([0, -np.sin(eps), np.cos(eps)])   # ecliptic pole in ICRS
print('obs helio r AU', np.linalg.norm(po) / AU, 'v km/s', np.linalg.norm(vo), 'transverse v', vo @ east, vo @ north, 'acc m/s2', a * 1e3, 'acc trans E,N', a @ east * 1e3, a @ north * 1e3)
print('elong deg', np.degrees(np.arccos(los @ (-po) / np.linalg.norm(po))))
rng = np.random.default_rng(1); N = 400000
r = np.exp(rng.uniform(np.log(28), np.log(3000), N))
# object position: along los at heliocentric distance r -> solve Delta
b = los @ po; D = -b + np.sqrt(b * b - (po @ po) + (r * AU)**2); P = po[None] + D[:, None] * los[None]
rh = P / np.linalg.norm(P, axis=1)[:, None]
tdir = np.cross(pole[None], rh); tdir /= np.linalg.norm(tdir, axis=1)[:, None]     # prograde in-plane direction
ndir = np.cross(rh, tdir)
vt = np.sqrt(GM / (r * AU)) * rng.uniform(0.6, 1.25, N); inc = np.radians(rng.uniform(-35, 35, N))
V = vt[:, None] * (np.cos(inc)[:, None] * tdir + np.sin(inc)[:, None] * ndir)
rel = V - vo[None]; K = 206265 * 3600 / D
vE = rel @ east * K; vN = rel @ north * K
acc = -(a @ east) * K * 3600, -(a @ north) * K * 3600        # arcsec/hr^2 east, north (per object)
print('vE range', vE.min(), vE.max(), 'vN', vN.min(), vN.max())
def grid(step):
    iE = np.round(vE / step).astype(int); iN = np.round(vN / step).astype(int)
    df = pd.DataFrame(dict(iE=iE, iN=iN, D=D / AU, aE=acc[0], aN=acc[1], r=r)).groupby(['iE', 'iN']).agg(D=('D', 'median'), aE=('aE', 'median'), aN=('aN', 'median'), r=('r', 'median'), n=('r', 'count')).reset_index()
    return df
gc = grid(0.14)
# fine grid: all fine cells within the hull of sampled cells (dilate coarse occupancy)
step = 0.014; gf = grid(step)
iE0, iN0 = gf.iE.min() - 3, gf.iN.min() - 3; occ = np.zeros((gf.iE.max() - iE0 + 4, gf.iN.max() - iN0 + 4), bool); occ[gf.iE - iE0, gf.iN - iN0] = True
from scipy import ndimage
occ = ndimage.binary_closing(occ, iterations=6); occ = ndimage.binary_dilation(occ, iterations=2)
fe, fn = np.nonzero(occ); fvE = (fe + iE0) * step; fvN = (fn + iN0) * step
# distance / curvature for each fine cell from nearest sampled cell
from scipy.spatial import cKDTree
tr = cKDTree(np.c_[gf.iE * step, gf.iN * step]); _, j = tr.query(np.c_[fvE, fvN])
print('coarse cells', len(gc), 'fine cells', len(fvE), 'area', len(fvE) * step**2)
np.savez('data/K/stack/vgrid.npz', vE=fvE, vN=fvN, D=gf.D.values[j], aE=gf.aE.values[j], aN=gf.aN.values[j], r=gf.r.values[j], step=step, east=east, north=north, tm=tm)
c = pd.read_csv('data/K/clean1.csv'); t = c[c.cls == 'TNO']
d, _ = cKDTree(np.c_[fvE, fvN]).query(np.c_[t.vx, t.vy]); print('known TNO tracks: max dist to grid', d.max(), ' n outside (>0.02):', (d > 0.02).sum())
print(t[d > 0.02][['tid', 'vx', 'vy', 'rate', 'pa', 'mag']])
