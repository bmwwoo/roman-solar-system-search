"""Summarise all vet tables: flag unknown candidates whose distant (>=20 AU) circular solution is competitive, estimate H."""
import glob, numpy as np, pandas as pd, sys
fs = [f for f in sorted(glob.glob('data/trawl/*_vet.csv')) if 'all_vet' not in f]; A = []
for f in fs:
    try: d = pd.read_csv(f)
    except Exception: continue
    if len(d): A.append(d)
V = pd.concat(A, ignore_index=True)
V['known'] = V.known.fillna('')
V['dof'] = 2 * V.n - 4; V['rchi_lin'] = V.chi2_lin / V.dof
for c in ('far_pro_chi2', 'near_chi2', 'far_pro_r', 'near_r', 'far_pro_inc', 'far_pro_delta'):
    if c not in V: V[c] = np.nan
V['dchi'] = V.near_chi2.fillna(1e9) - V.far_pro_chi2.fillna(1e9)      # >0: far preferred
r = V.far_pro_r; dl = V.far_pro_delta.fillna(r)
V['H_far'] = V.mag_psf + 0.95 - 5 * np.log10(r * dl) - 0.15 * np.degrees(np.arcsin(np.clip(1.0 / r, 0, 1))) * 0.9
V.to_csv('data/trawl/all_vet.csv', index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_rows', 400)
print('groups', V.group.nunique(), 'candidates', len(V), 'known', (V.known != '').sum())
for c in ('persfrac', 'fixfrac'):
    if c not in V: V[c] = 0.0
V[['persfrac', 'fixfrac']] = V[['persfrac', 'fixfrac']].fillna(0)
good = V[(V.persfrac <= 0.5) & (V.fixfrac <= 0.5) & (V.rchi_lin < 4) & (V.static_frac < 0.5) & (V.n >= 6)]
far = good[(good.dchi > -2) & (good.far_pro_r < 2000) & (good.far_pro_inc < 60)]
cols = ['group', 'cid', 'src', 'known', 'n', 'nfilt', 'span_h', 'ra', 'dec', 'rate', 'pa', 'rms', 'med_sn', 'mag_psf', 'ell', 'rchi_lin', 'near_r', 'near_chi2', 'far_pro_r', 'far_pro_inc', 'far_pro_chi2', 'dchi', 'H_far']
print('--- candidates with competitive distant solution'); print(far.sort_values('dchi', ascending=False)[cols].round(2).to_string())
print('--- per group: n good, unknown good'); print(good.groupby('group').agg(n=('cid', 'count'), unknown=('known', lambda x: (x == '').sum()), far=('dchi', lambda x: (x > 2).sum())).to_string())
