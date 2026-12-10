"""Per-field summary table of the catalogue-level searches -> results/fields_searched.csv (+ markdown on stdout)"""
import glob, os, numpy as np, pandas as pd
from astropy.coordinates import SkyCoord, get_sun
from astropy.time import Time
import astropy.units as u
V = pd.read_csv('data/trawl/all_vet.csv').drop_duplicates(['group', 'cid']); V['known'] = V.known.fillna('').astype(str)
good = V[(V.persfrac <= 0.5) & (V.fixfrac <= 0.5) & (V.rchi_lin < 4) & (V.static_frac < 0.5) & (V.n >= 6)].copy(); good['dchi'] = good.near_chi2.fillna(1e9) - good.far_pro_chi2.fillna(1e9)
good['distant'] = (good.dchi > -2) & (good.far_pro_r < 2000) & (good.far_pro_inc < 60) & (good.rate < 4.5); rows = []
for f in sorted(glob.glob('data/trawl/*_exp.csv')):
    g = os.path.basename(f)[:-8]; e = pd.read_csv(f)
    if not os.path.exists(f'logs/vet_{g}.log') or 'VETDONE' not in open(f'logs/vet_{g}.log').read(): continue
    ra, dec = e.tra.median(), e.tdec.median(); t = Time(e.mjd_start.median(), format='mjd'); c = SkyCoord(ra * u.deg, dec * u.deg); ecl = c.barycentrictrueecliptic; s = get_sun(t)
    nexp = e.groupby(['root', 'exp']).ngroups; gg = good[good.group == g]; deep = os.path.exists(f'logs/vetdeep_{g}.log') and 'VETDONE' in open(f'logs/vetdeep_{g}.log').read()
    rows.append(dict(field=g, program=int(g[1:5]), ra=round(ra, 2), dec=round(dec, 2), ecl_lat=round(ecl.lat.deg, 1), solar_elong=round(c.separation(SkyCoord(s.ra, s.dec)).deg, 0), mjd=round(e.mjd_start.median(), 2), exposures=nexp, span_h=round((e.mjd_end.max() - e.mjd_start.min()) * 24, 1),
                     filters=e.filt.nunique(), known_recovered=int((gg.known != '').sum()), new_distant=int(((gg.known == '') & gg.distant).sum()), new_inner=int(((gg.known == '') & ~gg.distant).sum()), deep_slow_pass=deep))
T = pd.DataFrame(rows).sort_values('ecl_lat', key=abs); T.to_csv('results/fields_searched.csv', index=False); print(T.to_string(index=False)); print('fields', len(T), ' total exposures', T.exposures.sum())
