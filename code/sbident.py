"""Query JPL SB_IDENT for known small bodies in a field as seen from Roman.
usage: sbident.py exptable.csv root exp outjson [hwidth_deg] [bary|helio-asis]"""
import sys, json, urllib.request, urllib.parse, numpy as np, pandas as pd
from astropy.time import Time
from astropy.coordinates import get_body_barycentric_posvel, solar_system_ephemeris, Angle
import astropy.units as u
solar_system_ephemeris.set('de440s')
E = pd.read_csv(sys.argv[1]); root, exp, out = sys.argv[2], int(sys.argv[3]), sys.argv[4]
hw = float(sys.argv[5]) if len(sys.argv) > 5 else 0.6
mode = sys.argv[6] if len(sys.argv) > 6 else 'bary'
r = E[(E.root == root) & (E.exp == exp) & (E.det == 1)].iloc[0]
t = Time(r.eph_mjd, format='mjd', scale='utc')
AU = 1.495978707e8
p = np.array([r.ox, r.oy, r.oz]) / AU; v = np.array([r.ovx, r.ovy, r.ovz]) * 86400 / AU
if mode == 'bary':
    sp, sv = get_body_barycentric_posvel('sun', t)
    p = p - sp.xyz.to_value(u.au); v = v - sv.xyz.to_value(u.au / u.d)
def fmt(a, h):
    s = Angle(a, u.deg).to_string(unit=u.hourangle if h else u.deg, sep='-', precision=2, pad=True)
    return s.replace('-', 'M', 1) if s.startswith('-') else s
q = {'xobs-hel': ','.join(f'{x:.12f}' for x in list(p) + list(v)), 'obs-time': f'{t.utc.jd:.6f}',
     'fov-ra-center': fmt(r.tra, True), 'fov-dec-center': fmt(r.tdec, False), 'fov-ra-hwidth': hw, 'fov-dec-hwidth': hw,
     'two-pass': 'true', 'mag-required': 'false', 'req-elem': 'false', 'sb-kind': 'a'}
url = 'https://ssd-api.jpl.nasa.gov/sb_ident.api?' + urllib.parse.urlencode(q)
print(url)
x = json.load(urllib.request.urlopen(url, timeout=600))
json.dump(x, open(out, 'w'))
print({k: v for k, v in x.items() if k not in ('data_second_pass', 'data_first_pass')})
for k in ('n_first_pass', 'n_second_pass'): print(k, x.get(k))
print(x.get('fields_second'))
for row in (x.get('data_second_pass') or [])[:60]: print(row)
