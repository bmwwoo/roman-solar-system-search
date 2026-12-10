"""Select shift-and-stack candidates from peaks_detNN.csv (and the control files), cluster aliases, convert to sky, match to catalog-level tracks.
usage: stack_cands.py [snr_min]  -> data/K/stack/cands.csv"""
import glob, sys, numpy as np, pandas as pd
sd = 'data/K/stack'; SN = float(sys.argv[1]) if len(sys.argv) > 1 else 6.8
W = np.load(f'{sd}/wcsfit.npz'); G = np.load(f'{sd}/vgrid.npz')
def load(pat):
    fs = sorted(glob.glob(pat)); return (pd.concat([pd.read_csv(f) for f in fs], ignore_index=True) if fs else pd.DataFrame()), len(fs)
def select(P):
    P = P[P.snr >= 6.0].copy()
    P['minf'] = P[['sn_f146', 'sn_f106', 'sn_f158']].min(axis=1) / P.snr; P['minh'] = P[['sn_h1', 'sn_h2']].min(axis=1) / P.snr
    P['ok'] = ((P.zmax < 5.5) | (P.snr > 20)) & (P.minf > 0.25) & (P.minh > 0.30) & (P.nz >= 90) & (P.x > 10) & (P.x < 4078) & (P.y > 10) & (P.y < 4078)
    return P
def sky(r):
    I = W[f'I_{int(r.det)}_{int(r.tile) // 4}_{int(r.tile) % 4}']; return I @ np.array([r.x, r.y, 1.0])
def dedupe(q):
    q = q.sort_values('snr', ascending=False).reset_index(drop=True)
    if not len(q): return q
    s = np.array([sky(r) for r in q.itertuples()]); q['xi'] = s[:, 0]; q['eta'] = s[:, 1]; keep = np.ones(len(q), bool); q['alias'] = False
    for i in range(len(q)):
        if not keep[i]: continue
        d = np.hypot(q.xi - q.xi[i], q.eta - q.eta[i]); later = np.arange(len(q)) > i
        keep[(d < 2.0) & later] = False                                             # same object
        keep[(d < 14.0) & later & (q.snr.values < 0.45 * q.snr[i]) & ~q.ok.values] = False     # unbalanced sidelobes of a bright object
        keep[(d < 10.0) & later & (q.snr.values < 0.35 * q.snr[i])] = False
    return q[keep].reset_index(drop=True)
A, na = load(f'{sd}/peaks_det??.csv'); C, nc = load(f'{sd}/peaks_det??_ctl.csv')
bins = [6, 6.2, 6.4, 6.6, 6.8, 7, 7.5, 8, 10, 1e4]
qa = dedupe(select(A)); print('search detectors', na, ' peaks>=6 after dedupe', len(qa), ' balanced:', qa.ok.sum()); print('  hist balanced', np.histogram(qa.snr[qa.ok], bins)[0])
if len(C):
    qc = dedupe(select(C)); print('control detectors', nc, ' balanced hist', np.histogram(qc.snr[qc.ok], bins)[0], ' (scale by %.1f)' % (na / nc))
    A_c = A[A.det.isin(C.det.unique())]; qac = dedupe(select(A_c)); qc[qc.ok].to_csv(f'{sd}/sel_ctl.csv', index=False); qac[qac.ok].to_csv(f'{sd}/sel_search_ctldets.csv', index=False); print('search, same detectors     ', np.histogram(qac.snr[qac.ok], bins)[0])
cand = qa[qa.ok & (qa.snr >= SN)].copy()
# match to catalog-level tracks
c = pd.read_csv('data/K/clean1.csv'); td = pd.read_parquet('data/K/link1_trackdets.parquet', columns=['tid', 'th', 'mjd', 'xc', 'yc', 'det'])
off = np.median(td.mjd - td.th / 24); thm = (float(G['tm']) - off) * 24; pos = {}
for tid, d in td[td.tid.isin(c.tid)].groupby('tid'):
    deg = 2 if len(d) > 8 else 1; pos[tid] = (np.polyfit(d.th - thm, d.xc, deg)[-1], np.polyfit(d.th - thm, d.yc, deg)[-1])
c['xr'] = [pos[t][0] for t in c.tid]; c['yr'] = [pos[t][1] for t in c.tid]
cand['cat'] = ''; cand['cat_mag'] = np.nan
for i, r in cand.iterrows():
    d = np.hypot(c.xr - r.xi, c.yr - r.eta); j = d.idxmin()
    if d[j] < 1.5: cand.loc[i, 'cat'] = f'{c.cls[j]}{c.tid[j]}'; cand.loc[i, 'cat_mag'] = c.mag[j]
RA0, DEC0 = np.radians(303.1226), np.radians(-19.9260)
xi, eta = np.radians(cand.xi / 3600), np.radians(cand.eta / 3600); den = np.cos(DEC0) - eta * np.sin(DEC0)
cand['ra'] = np.degrees(RA0 + np.arctan2(xi, den)); cand['dec'] = np.degrees(np.arctan2((np.sin(DEC0) + eta * np.cos(DEC0)) * np.cos(np.arctan2(xi, den)), den))
cand['rate'] = np.hypot(cand.rvE, cand.rvN); cand['pa'] = np.degrees(np.arctan2(cand.rvE, cand.rvN)) % 360
cand.to_csv(f'{sd}/cands.csv', index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_rows', 500)
print('candidates snr>=%.1f:' % SN, len(cand), ' already in catalog-level list:', (cand.cat != '').sum(), ' new:', (cand.cat == '').sum())
print(cand[['det', 'y', 'x', 'ra', 'dec', 'snr', 'snr0', 'rvE', 'rvN', 'rate', 'pa', 'D', 'sn_f146', 'sn_f106', 'sn_f158', 'sn_h1', 'sn_h2', 'nz', 'cat', 'cat_mag']].round(3).to_string())
tn = c[c.cls == 'TNO']; found = set(cand.cat); miss = [t for t in tn.tid if f'TNO{t}' not in found]
dets_done = set(A.det.unique()); td1 = td.groupby('tid').det.agg(lambda x: x.mode()[0])
print('catalog TNO tracks on searched detectors not recovered:', [(t, round(float(tn.mag[tn.tid == t].iloc[0]), 2)) for t in miss if td1[t] in dets_done])
