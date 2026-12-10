"""Write the catalogue-level deliverables: candidate tables and per-detection astrometry.  -> results/"""
import os, glob, numpy as np, pandas as pd
os.makedirs('results', exist_ok=True)
# ---------- field K (program 1083, 120 undithered exposures over 13.8 h)
C = pd.read_csv('data/K/cands1.csv'); D = pd.read_parquet('data/K/link1_trackdets.parquet'); E = pd.read_csv('data/K/exptable.csv')
C['catalogued'] = C.known.fillna('').astype(str); C['id'] = ['K%s%03d' % ({'TNO': 'T', 'slow': 'J', 'MBA': 'M'}[c], t) for c, t in zip(C.cls, C.tid)]
keep = ['id', 'cls', 'catalogued', 'n', 'span_h', 'mjd_ref', 'ra', 'dec', 'mura', 'mudec', 'rate', 'pa', 'rms_mas', 'det', 'm_f146', 'm_f106', 'm_f158', 'r_circ', 'delta', 'inc_circ', 'allsol', 'V_est', 'H_est']
C[keep].sort_values(['cls', 'H_est']).to_csv('results/K_catalog_candidates.csv', index=False, float_format='%.6f')
E['iexp'] = E.groupby('det').cumcount() if 'iexp' not in E else E.iexp
e1 = E[E.det == 1].sort_values('mjd_mid').reset_index(drop=True)
d = D.merge(C[['tid', 'id', 'catalogued']], on='tid'); j = np.searchsorted(e1.mjd_mid.values, d.mjd.values).clip(0, len(e1) - 1)
j = np.where(abs(e1.mjd_mid.values[(j - 1).clip(0)] - d.mjd.values) < abs(e1.mjd_mid.values[j] - d.mjd.values), (j - 1).clip(0), j)
out = pd.DataFrame(dict(id=d.id.values, catalogued=d.catalogued.values, mjd_utc=d.mjd.values, ra_deg=d.ra_centroid.values, dec_deg=d.dec_centroid.values, mag_ab=(31.4 - 2.5 * np.log10(d.psf_flux.clip(lower=1e-3))).values,
                        mag_err=(1.0857 * d.psf_flux_err / d.psf_flux.clip(lower=1e-3)).values, filt=d.filt.values, det=d.det.values,
                        obs_x_km=e1.ox.values[j], obs_y_km=e1.oy.values[j], obs_z_km=e1.oz.values[j]))
out.sort_values(['id', 'mjd_utc']).to_csv('results/K_catalog_astrometry.csv', index=False, float_format='%.7f')
print('K: objects', len(C), 'uncatalogued', (C.catalogued == '').sum(), C[C.catalogued == ''].cls.value_counts().to_dict(), 'astrometry rows', len(out))
# ---------- other fields
V = pd.read_csv('data/trawl/all_vet.csv').drop_duplicates(['group', 'cid'])
V['known'] = V.known.fillna('').astype(str)
good = V[(V.persfrac <= 0.5) & (V.fixfrac <= 0.5) & (V.rchi_lin < 4) & (V.static_frac < 0.5) & (V.n >= 6)].copy()
good['dchi'] = good.near_chi2.fillna(1e9) - good.far_pro_chi2.fillna(1e9)
good['cls'] = np.where((good.dchi > -2) & (good.far_pro_r < 2000) & (good.far_pro_inc < 60) & (good.rate < 4.5), 'distant', 'inner')
good['id'] = [g.split('_', 1)[1].replace('_', '') + '-%d' % c for g, c in zip(good.group, good.cid)]
good['pass'] = 'standard'; good['note'] = ''; good['sfx'] = ''
# ---- deeper slow-mover pass (m < 26.3, rate < 1.1"/hr): add the distant candidates it found that the standard pass did not
if os.path.exists('data/trawl/all_vet_deep.csv'):
    Dp = pd.read_csv('data/trawl/all_vet_deep.csv').drop_duplicates(['group', 'cid']); Dp['known'] = Dp.known.fillna('').astype(str)
    dg = Dp[(Dp.persfrac <= 0.5) & (Dp.fixfrac <= 0.5) & (Dp.rchi_lin < 4) & (Dp.static_frac < 0.5) & (Dp.n >= 6) & (Dp.dchi > -2) & (Dp.far_pro_r < 3000) & (Dp.far_pro_inc < 90) & (Dp.far_pro_chi2 < 10 * Dp.dof)].copy()
    new = [not ((good.group == r.group) & (np.hypot((good.ra - r.ra) * np.cos(np.radians(r.dec)), good.dec - r.dec) * 3600 < 5)).any() for r in dg.itertuples()]; dg = dg[new]
    dg['cls'] = 'distant'; dg['pass'] = 'deep'; dg['note'] = ''; dg['sfx'] = '_deep'; dg['id'] = [g.split('_', 1)[1].replace('_', '') + '-d%d' % c for g, c in zip(dg.group, dg.cid)]
    # tracks of one object seen on two nights (verified by a single-orbit fit, code/twonight.py): keep one row with the fitted distance
    for (g_, ca, cb), o in {('p1020_140.8_26.9', 66, 64): dict(r=76.6, inc=21.2, H=8.0, arc=7.79)}.items():
        ia = dg.index[(dg.group == g_) & (dg.cid == ca)]; ib = dg.index[(dg.group == g_) & (dg.cid == cb)]
        if len(ia) and len(ib):
            dg.loc[ia, ['far_pro_r', 'far_pro_inc', 'H_far']] = [o['r'], o['inc'], o['H']]; dg.loc[ia, 'n'] = int(dg.n[ia[0]] + dg.n[ib[0]]); dg.loc[ia, 'span_h'] = o['arc'] * 24
            dg.loc[ia, 'note'] = 'seen on two nights %.1f d apart (also track %d); distance from a single-orbit fit to both' % (o['arc'], cb); dg.loc[ia, 'cid2'] = cb; dg = dg.drop(ib)
    good = pd.concat([good, dg], ignore_index=True)
cols = ['id', 'group', 'cid', 'cls', 'pass', 'known', 'n', 'nfilt', 'span_h', 'mjd', 'ra', 'dec', 'vx', 'vy', 'rate', 'pa', 'rms', 'med_sn', 'mag_psf', 'near_r', 'near_chi2', 'far_pro_r', 'far_pro_inc', 'far_pro_chi2', 'H_far', 'note']
good[[c for c in cols if c in good]].sort_values(['cls', 'group', 'cid']).to_csv('results/otherfields_candidates.csv', index=False, float_format='%.6f')
A = []
if 'cid2' not in good: good['cid2'] = np.nan
for (g, sfx), gg in good.groupby(['group', 'sfx']):
    f = f'data/trawl/{g}_vetdets{sfx}.parquet'
    if not os.path.exists(f): continue
    m2 = gg.dropna(subset=['cid2']); gg2 = pd.concat([gg[['cid', 'id', 'known']], m2.assign(cid=m2.cid2.astype(int))[['cid', 'id', 'known']]])
    v = pd.read_parquet(f); v = v[v.cid.isin(gg2.cid)].merge(gg2, on='cid')
    A.append(pd.DataFrame(dict(id=v.id, catalogued=v.known, mjd_utc=v.mjd, ra_deg=v.ra_centroid, dec_deg=v.dec_centroid, mag_ab=31.4 - 2.5 * np.log10(v.psf_flux.clip(lower=1e-3)), filt=v.filt, det=v.det, root=v.root, exp=v.exp)))
if A: pd.concat(A).sort_values(['id', 'mjd_utc']).to_csv('results/otherfields_astrometry.csv', index=False, float_format='%.7f')
print('other fields: good', len(good), 'uncatalogued', (good.known == '').sum(), good[good.known == ''].cls.value_counts().to_dict())
print(good[(good.cls == 'distant') & (good['pass'] == 'deep')][['id', 'known', 'n', 'span_h', 'ra', 'dec', 'rate', 'pa', 'mag_psf', 'far_pro_r', 'far_pro_inc', 'H_far']].round(3).to_string())
