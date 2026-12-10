"""Match tracks to JPL SB_IDENT known objects. usage: matchknown.py tracks.csv sbident.json exptable.csv root exp"""
import sys, json, numpy as np, pandas as pd
from astropy.coordinates import Angle
import astropy.units as u
R = pd.read_csv(sys.argv[1]); J = json.load(open(sys.argv[2])); E = pd.read_csv(sys.argv[3])
r = E[(E.root == sys.argv[4]) & (E.exp == int(sys.argv[5])) & (E.det == 1)].iloc[0]
RA0, DEC0 = 303.1226, -19.9260
def tan(ra, dec):
    r_, d, r0, d0 = map(np.radians, (ra, dec, RA0, DEC0))
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(r_ - r0)
    return (np.degrees(np.cos(d) * np.sin(r_ - r0) / c) * 3600,
            np.degrees((np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(r_ - r0)) / c) * 3600)
rows = J.get('data_second_pass') or []
K = pd.DataFrame(rows, columns=['name', 'ra', 'dec', 'dra', 'ddec', 'dnorm', 'V', 'rra', 'rdec'][:len(rows[0])])
K['ra_deg'] = Angle(K.ra.values, u.hourangle).deg
K['dec_deg'] = Angle([s.replace("'", 'm').replace('"', 's').replace(' ', 'd', 1) for s in K.dec], u.deg).deg
K['x'], K['y'] = tan(K.ra_deg.values, K.dec_deg.values)
K['rra'] = pd.to_numeric(K.rra, errors='coerce'); K['rdec'] = pd.to_numeric(K.rdec, errors='coerce'); K['V'] = pd.to_numeric(K.V, errors='coerce')
tmin_mjd = float(sys.argv[6]) if len(sys.argv) > 6 else None
t0 = E.mjd_mid.min(); tq = (r.eph_mjd - t0) * 24
R['xq'] = R.x0 + R.vx * (tq - R.tmid); R['yq'] = R.y0 + R.vy * (tq - R.tmid)
K['in_fov'] = (abs(K.x) < 1500) & (abs(K.y) < 1200)
out = []
for i, k in K.iterrows():
    d = np.hypot(R.xq - k.x, R.yq - k.y); dv = np.hypot(R.vx - k.rra, R.vy - k.rdec)
    j = np.where((d < 30) & (dv < 1.0))[0]
    if len(j):
        j = j[np.argmax(R.n.values[j])]
        out.append(dict(name=k['name'], V=k.V, kx=k.x, ky=k.y, krate=np.hypot(k.rra, k.rdec), tid=R.tid[j], n=R.n[j], sep=d[j], dv=dv[j], mag=R.med_mag[j]))
    else:
        out.append(dict(name=k['name'], V=k.V, kx=k.x, ky=k.y, krate=np.hypot(k.rra, k.rdec), tid=-1, n=0, sep=np.nan, dv=np.nan, mag=np.nan))
M = pd.DataFrame(out); M.to_csv(sys.argv[1].replace('_tracks.csv', '_known.csv'), index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_rows', 500)
print('known total', len(K), 'matched', (M.tid >= 0).sum())
print(M[M.tid >= 0].round(2).to_string())
print('unmatched but roughly in FoV box:'); print(M[(M.tid < 0) & (abs(M.kx) < 1500) & (abs(M.ky) < 1200)].round(1).to_string())
print('slow known (rate<5):'); print(M[M.krate < 5].round(2).to_string())
