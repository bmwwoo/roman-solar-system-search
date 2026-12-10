"""Summarise the deep slow-mover pass (m < 26.3, rate < 1.1"/hr): candidates passing the artefact cuts, with distant circular solutions. -> data/trawl/all_vet_deep.csv"""
import glob, os, numpy as np, pandas as pd
A = []
for f in sorted(glob.glob('data/trawl/*_vet_deep.csv')):
    try: d = pd.read_csv(f)
    except Exception: continue
    if len(d): d['group'] = os.path.basename(f)[:-13]; A.append(d)
V = pd.concat(A, ignore_index=True); V['known'] = V.known.fillna('')
for c in ('far_pro_chi2', 'near_chi2', 'far_pro_r', 'near_r', 'far_pro_inc', 'far_pro_delta', 'persfrac', 'fixfrac'):
    if c not in V: V[c] = np.nan
V[['persfrac', 'fixfrac']] = V[['persfrac', 'fixfrac']].fillna(0)
V['dof'] = 2 * V.n - 4; V['rchi_lin'] = V.chi2_lin / V.dof; V['dchi'] = V.near_chi2.fillna(1e9) - V.far_pro_chi2.fillna(1e9)
r = V.far_pro_r; dl = V.far_pro_delta.fillna(r); V['H_far'] = V.mag_psf + 0.95 - 5 * np.log10(r * dl) - 0.15 * np.degrees(np.arcsin(np.clip(1.0 / r, 0, 1))) * 0.9
V.to_csv('data/trawl/all_vet_deep.csv', index=False)
good = V[(V.persfrac <= 0.5) & (V.fixfrac <= 0.5) & (V.rchi_lin < 4) & (V.static_frac < 0.5) & (V.n >= 6)]
far = good[(good.dchi > -2) & (good.far_pro_r < 3000) & (good.far_pro_inc < 90) & (good.far_pro_chi2 < 10 * good.dof)]     # the distant circular orbit must actually fit
pd.set_option('display.width', 250); pd.set_option('display.max_rows', 400)
print('fields', len(glob.glob('data/trawl/*_vet_deep.csv')), 'with candidates', V.group.nunique(), 'candidates', len(V), 'pass artefact cuts', len(good), 'with distant solution', len(far))
cols = ['group', 'cid', 'src', 'known', 'n', 'nfilt', 'span_h', 'ra', 'dec', 'rate', 'pa', 'rms', 'med_sn', 'mag_psf', 'static_frac', 'rchi_lin', 'far_pro_r', 'far_pro_inc', 'dchi', 'H_far']
print(far.sort_values('H_far')[cols].round(2).to_string())
print('reasons for rejection:', dict(pers=(V.persfrac > 0.5).sum(), fixed=(V.fixfrac > 0.5).sum(), nonlinear=(V.rchi_lin >= 4).sum(), static=(V.static_frac >= 0.5).sum(), few=(V.n < 6).sum()))
