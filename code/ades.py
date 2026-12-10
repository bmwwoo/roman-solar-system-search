"""Draft ADES (PSV) astrometry for the single-frame-linked distant candidates, for the user to review; NOT submitted anywhere.
Observer positions are geocentric ICRF km derived from the Roman ephemeris in the image headers. -> results/ades_draft_*.psv"""
import numpy as np, pandas as pd, glob, os
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
import astropy.units as u
BAND = {'f062': 'R', 'f087': 'I', 'f106': 'Y', 'f129': 'J', 'f146': 'W', 'f158': 'H', 'f184': 'H', 'f213': 'K'}
def write(df, fn, note):
    t = Time(df.mjd_utc.values, format='mjd', scale='utc'); e = get_body_barycentric('earth', t).xyz.to(u.km).value.T
    g = df[['obs_x_km', 'obs_y_km', 'obs_z_km']].values - e
    with open(fn, 'w') as f:
        f.write('# version=2017\n# observatory\n! mpcCode XXX\n! name Nancy Grace Roman Space Telescope (code to be filled in)\n# comment\n! line ' + note + '\n')
        f.write('trkSub|mode|stn|obsTime|ra|dec|rmsRA|rmsDec|mag|band|sys|ctr|pos1|pos2|pos3|remarks\n')
        for r, p in zip(df.itertuples(), g):
            iso = Time(r.mjd_utc, format='mjd', scale='utc').isot[:23] + 'Z'
            f.write(f"{r.trk}|CCD|XXX|{iso}|{r.ra_deg:.7f}|{r.dec_deg:+.7f}|0.03|0.03|{r.mag_ab:.2f}|{BAND.get(r.filt, 'W')}|ICRF_KM|399|{p[0]:.3f}|{p[1]:.3f}|{p[2]:.3f}|{r.filt.upper()} AB mag\n")
    print(fn, len(df), 'observations', df.trk.nunique(), 'objects', ' geocentric distance of observer (1e6 km): %.2f-%.2f' % (np.linalg.norm(g, axis=1).min() / 1e6, np.linalg.norm(g, axis=1).max() / 1e6))
A = pd.read_csv('results/K_catalog_astrometry.csv'); A['catalogued'] = A.catalogued.fillna(''); A = A[(A.catalogued == '') & A.id.str.startswith('KT')].copy(); A['trk'] = 'R' + A.id.str[1:]
write(A, 'results/ades_draft_fieldK.psv', 'Roman public archive, program 1083 field at RA 303.12 Dec -19.93; single-night arcs; positions from L4 catalogue centroids re-registered on field stars')
O = pd.read_csv('results/otherfields_astrometry.csv'); C = pd.read_csv('results/otherfields_candidates.csv'); C['known'] = C.known.fillna(''); ids = C[(C.cls == 'distant') & (C.known == '')]
O = O[O.id.isin(ids.id)].merge(ids[['id', 'group']], on='id'); P = []
for g, d in O.groupby('group'):
    e = pd.read_csv(f'data/trawl/{g}_eph.csv').sort_values('mjd'); d = d.copy()
    for k in ('ox', 'oy', 'oz'): d['obs_' + k[1] + '_km'] = np.interp(d.mjd_utc, e.mjd, e[k])
    P.append(d)
O = pd.concat(P); O['trk'] = ['R' + ''.join(ch for ch in i if ch.isdigit())[-6:] for i in O.id]
print('unique short ids ok:', O.groupby('trk').id.nunique().max() == 1)
write(O, 'results/ades_draft_otherfields.psv', 'Roman public archive, program 1020/1083 pointings; single-night arcs; positions from L4 catalogue centroids re-registered on field stars')
