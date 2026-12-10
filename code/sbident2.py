"""JPL SB_IDENT at given exposures incl. first-pass error estimates. usage: sbident2.py exptable.csv outprefix hwidth root:exp [root:exp ...]"""
import sys, json, urllib.request, urllib.parse, numpy as np, pandas as pd, time
from astropy.time import Time
from astropy.coordinates import get_body_barycentric_posvel, solar_system_ephemeris, Angle
import astropy.units as u
solar_system_ephemeris.set('de440s')
E = pd.read_csv(sys.argv[1]); pre = sys.argv[2]; hw = float(sys.argv[3]); AU = 1.495978707e8
def fmt(a, h):
    s = Angle(a, u.deg).to_string(unit=u.hourangle if h else u.deg, sep='-', precision=2, pad=True)
    return s.replace('-', 'M', 1) if s.startswith('-') else s
def hms(s): return Angle(s, u.hourangle).deg
def dms(s): return Angle(s.replace("'", 'm').replace('"', 's').replace(' ', 'd', 1), u.deg).deg
for spec in sys.argv[4:]:
    root, exp = spec.split(':'); r = E[(E.root == root) & (E.exp == int(exp))].sort_values('det').iloc[0]
    t = Time(r.eph_mjd, format='mjd', scale='utc')
    sp, sv = get_body_barycentric_posvel('sun', t)
    p = np.array([r.ox, r.oy, r.oz]) / AU - sp.xyz.to_value(u.au); v = np.array([r.ovx, r.ovy, r.ovz]) * 86400 / AU - sv.xyz.to_value(u.au / u.d)
    frames = []
    for kind in ('a', 'c'):
        q = {'xobs-hel': ','.join(f'{x:.12f}' for x in list(p) + list(v)), 'obs-time': f'{t.utc.jd:.6f}',
             'fov-ra-center': fmt(r.tra, True), 'fov-dec-center': fmt(r.tdec, False), 'fov-ra-hwidth': hw, 'fov-dec-hwidth': hw,
             'two-pass': 'true', 'suppress-first-pass': 'false', 'mag-required': 'false', 'sb-kind': kind}
        x = json.load(urllib.request.urlopen('https://ssd-api.jpl.nasa.gov/sb_ident.api?' + urllib.parse.urlencode(q), timeout=900))
        json.dump(x, open(f'{pre}_{root}_{exp}_{kind}.json', 'w'))
        f1 = x.get('data_first_pass') or []; f2 = x.get('data_second_pass') or []
        print(spec, kind, 'first', len(f1), 'second', len(f2), flush=True)
        if not f2: continue
        A = pd.DataFrame(f2, columns=['name', 'ra', 'dec', 'dra', 'ddec', 'dnorm', 'V', 'rra', 'rdec'])
        B = pd.DataFrame(f1, columns=['name', 'ra1', 'dec1', 'dra', 'ddec', 'dnorm', 'V1', 'rra1', 'rdec1', 'era', 'edec'])[['name', 'era', 'edec']]
        A = A.merge(B.drop_duplicates('name'), on='name', how='left')
        A['ra_deg'] = [hms(s) for s in A.ra]; A['dec_deg'] = [dms(s) for s in A.dec]
        for c in ('V', 'rra', 'rdec', 'era', 'edec'): A[c] = pd.to_numeric(A[c], errors='coerce')
        A['kind'] = kind; A['mjd'] = r.eph_mjd; frames.append(A[['name', 'kind', 'mjd', 'ra_deg', 'dec_deg', 'V', 'rra', 'rdec', 'era', 'edec']])
    pd.concat(frames).to_csv(f'{pre}_{root}_{exp}.csv', index=False)
