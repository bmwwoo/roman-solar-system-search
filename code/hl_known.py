"""Known small bodies in the HLWAS tiling footprint as seen from Roman (JPL SB_IDENT, one query per 4-tile block). writes data/hlwas/known.csv"""
import re, json, time, urllib.request, urllib.parse, numpy as np, pandas as pd
from astropy.time import Time
from astropy.coordinates import get_body_barycentric_posvel, Angle
import astropy.units as u
AU = 1.495978707e8
v = pd.read_csv('lists/visits.csv'); h = v[v.prog == 1086].sort_values('mjd').reset_index(drop=True)
def eph(root):
    key = f"roman/public/1086/L2/{root}_0002_wfi01_f106_wcs.asdf"
    req = urllib.request.Request('https://stpubdata.s3.amazonaws.com/' + key, headers={'Range': 'bytes=0-30000'}); y = urllib.request.urlopen(req, timeout=60).read().decode('latin1')
    g = lambda k: float(re.search(k + r': ([-\d.eE+]+)', y).group(1))
    return dict(mjd=g('time'), p=np.array([g('spatial_x'), g('spatial_y'), g('spatial_z')]), v=np.array([g('velocity_x'), g('velocity_y'), g('velocity_z')]))
def fmt(a, hh):
    s = Angle(a, u.deg).to_string(unit=u.hourangle if hh else u.deg, sep='-', precision=2, pad=True); return s.replace('-', 'M', 1) if s.startswith('-') else s
K = []
for i, r in h.iterrows():
    e = eph(r.root); tt = Time(e['mjd'], format='mjd', scale='utc'); sp, sv = get_body_barycentric_posvel('sun', tt)
    p = e['p'] / AU - sp.xyz.to_value(u.au); vv = e['v'] * 86400 / AU - sv.xyz.to_value(u.au / u.d)
    for kind in ('a', 'c'):
        qd = {'xobs-hel': ','.join(f'{x:.12f}' for x in list(p) + list(vv)), 'obs-time': f'{tt.utc.jd:.6f}', 'fov-ra-center': fmt(r.tra, True), 'fov-dec-center': fmt(r.tdec, False),
              'fov-ra-hwidth': round(0.50 / np.cos(np.radians(r.tdec)), 3), 'fov-dec-hwidth': 0.50, 'two-pass': 'true', 'mag-required': 'false', 'sb-kind': kind}
        js = {}
        for a in range(4):
            try: js = json.load(urllib.request.urlopen('https://ssd-api.jpl.nasa.gov/sb_ident.api?' + urllib.parse.urlencode(qd), timeout=900)); break
            except Exception as ex: time.sleep(5)
        rows = js.get('data_second_pass') or []
        if rows:
            k = pd.DataFrame(rows, columns=['name', 'ra', 'dec', 'dra', 'ddec', 'dnorm', 'V', 'rra', 'rdec'])
            k['ra_deg'] = Angle(list(k.ra), u.hourangle).deg; k['dec_deg'] = Angle([s.replace("'", 'm').replace('"', 's').replace(' ', 'd', 1) for s in k.dec], u.deg).deg
            for c in ('V', 'rra', 'rdec'): k[c] = pd.to_numeric(k[c], errors='coerce')
            k['root'] = r.root; k['mjd'] = e['mjd']; K.append(k[['root', 'mjd', 'name', 'ra_deg', 'dec_deg', 'V', 'rra', 'rdec']])
    print(i, r.root, sum(len(x) for x in K), flush=True)
    pd.concat(K).to_csv('data/hlwas/known.csv', index=False)
print('KNOWNDONE')
