"""Final table of shift-and-stack detections in field K: refined astrometry (local affine from catalog stars), per-filter photometry from stamps,
circular-orbit distance and H.  usage: stack_final.py [snr_min]   -> results/K_stack_candidates.csv, figs/stack_stamps_*.png"""
import sys, os, glob, numpy as np, pandas as pd
sys.path.insert(0, 'code'); import mover
from scipy.optimize import brentq
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sd = 'data/K/stack'; SN = float(sys.argv[1]) if len(sys.argv) > 1 else 7.0
ZP = {'f146': 51.0, 'f106': 160.4, 'f158': 154.3}       # nJy per DN/s
RA0, DEC0 = 303.1226, -19.9260; AU = 1.495978707e8; GM = 1.32712440018e11
C = pd.read_csv(f'{sd}/cands.csv'); C = C[(C.snr >= SN) & C.sid.notna() & (C.snr0 >= 6.3)].reset_index(drop=True)
E = pd.read_csv('data/K/exptable.csv'); G = np.load(f'{sd}/vgrid.npz'); tm = float(G['tm'])
e1 = E[E.det == 1].sort_values('mjd_mid'); ee = e1.iloc[np.argmin(abs(e1.mjd_mid.values - tm))]
O = np.array([ee.ox, ee.oy, ee.oz]); Od = np.array([ee.ovx, ee.ovy, ee.ovz])
eps = np.radians(23.4392911); pole = np.array([0, -np.sin(eps), np.cos(eps)])
def circ(ra, dec, mura, mudec):
    a, d = np.radians(ra), np.radians(dec); s = np.array([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)])
    ea = np.array([-np.sin(a), np.cos(a), 0]); ed = np.array([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)]); sdot = (mura * ea + mudec * ed) * (np.pi / 180 / 3600) / 3600.0
    def state(r):
        b = O @ s; c = O @ O - (r * AU)**2; Dl = -b + np.sqrt(b * b - c); P = O + Dl * s; Dld = -((Od + Dl * sdot) @ P) / (s @ P); return P, Od + Dl * sdot + Dld * s, Dl
    f = lambda r: np.linalg.norm(state(r)[1]) - np.sqrt(GM / (r * AU)); rs = np.geomspace(1.2, 3000, 500); fv = np.array([f(r) for r in rs]); sols = []
    for i in np.flatnonzero(np.sign(fv[:-1]) != np.sign(fv[1:])):
        r = brentq(f, rs[i], rs[i + 1]); P, V, Dl = state(r); h = np.cross(P, V); sols.append((r, Dl / AU, np.degrees(np.arccos(h @ pole / np.linalg.norm(h)))))
    return sols
rows = []; ims = []
for det, cd in C.groupby('det'):
    S = np.load(f'{sd}/stamps_det{det:02d}.npz', allow_pickle=True); M = np.load(f'{sd}/meta_det{det:02d}.npz', allow_pickle=True)
    st = S['stamps'].astype(np.float32); a = S['a']; filt = S['filt'].astype(str); fn = M['fnoise']
    cat = pd.read_parquet(f'data/K/compact/det{det:02d}.parquet', columns=['x_centroid', 'y_centroid', 'ra_centroid', 'dec_centroid', 'psf_flux', 'psf_flux_err', 'iexp'])
    cat = cat[(cat.psf_flux / cat.psf_flux_err > 15) & (cat.iexp % 10 == 0)].dropna(); cxi, ceta = mover.tanproj(cat.ra_centroid.values, cat.dec_centroid.values, RA0, DEC0)
    for r in cd.itertuples():
        s = st[int(r.sid)]; stack = (s * a[:, None, None]).sum(axis=0)
        # sub-pixel centroid of the stacked S/N stamp around the centre
        sub = np.clip(stack[2:7, 2:7], 0, None); yy, xx = np.mgrid[-2:3, -2:3]; cx = (sub * xx).sum() / sub.sum(); cy = (sub * yy).sum() / sub.sum()
        px, py = r.x + cx, r.y + cy
        m = (abs(cat.x_centroid.values - px) < 350) & (abs(cat.y_centroid.values - py) < 350)
        A = np.c_[cat.x_centroid.values[m], cat.y_centroid.values[m], np.ones(m.sum())]; kx, *_ = np.linalg.lstsq(A, cxi[m], rcond=None); ke, *_ = np.linalg.lstsq(A, ceta[m], rcond=None)
        res = np.hypot(A @ kx - cxi[m], A @ ke - ceta[m]); k = res < 3 * np.median(res); kx, *_ = np.linalg.lstsq(A[k], cxi[m][k], rcond=None); ke, *_ = np.linalg.lstsq(A[k], ceta[m][k], rcond=None)
        xi, eta = np.array([px, py, 1]) @ kx, np.array([px, py, 1]) @ ke
        x_, e_ = np.radians(xi / 3600), np.radians(eta / 3600); d0 = np.radians(DEC0); den = np.cos(d0) - e_ * np.sin(d0)
        ra = RA0 + np.degrees(np.arctan2(x_, den)); dec = np.degrees(np.arctan2((np.sin(d0) + e_ * np.cos(d0)) * np.cos(np.arctan2(x_, den)), den))
        # sky velocity from pixel velocity with the local affine
        vE = kx[0] * r.vx + kx[1] * r.vy; vN = ke[0] * r.vx + ke[1] * r.vy
        ringm = np.ones((9, 9), bool); ringm[1:8, 1:8] = False; ring = float(np.median(stack[ringm]))
        out = dict(det=det, sid=int(r.sid), ring=ring, x=px, y=py, ra=ra, dec=dec, mjd=tm, vE=vE, vN=vN, rate=np.hypot(vE, vN), pa=np.degrees(np.arctan2(vE, vN)) % 360, snr=r.snr, nz=r.nz, cat=r.cat if isinstance(r.cat, str) else '',
                   sn_f146=r.sn_f146, sn_f106=r.sn_f106, sn_f158=r.sn_f158, sn_h1=r.sn_h1, sn_h2=r.sn_h2, wcs_rms=np.median(res[k]), nstar=int(k.sum()))
        fl = {}
        for f in ZP:
            mf = filt == f; z = s[mf][:, 3:6, 3:6]; w = 1 / fn[mf]**2; img = (z * (1 / fn[mf])[:, None, None]).sum(axis=0) / w.sum()     # flux image (DN/s) per filter, 3x3 around centre
            F = img.max() * ZP[f]; sF = ZP[f] / np.sqrt(w.sum()); fl[f] = (F, sF); out['f_' + f] = F; out['e_' + f] = sF
        # combined F146-equivalent flux assuming median TNO colours (filled in later) -> store raw
        sols = circ(ra, dec, vE, vN); far = [s_ for s_ in sols if s_[0] > 15 and s_[2] < 90]
        if far: out.update(r_au=far[0][0], delta_au=far[0][1], inc=far[0][2])
        out['nsol'] = len(sols); rows.append(out); ims.append(stack)
T = pd.DataFrame(rows); nb = len(T)
# ---- empirical flux calibration against catalogue photometry of bright objects (stack estimator reads low for moving, undersampled sources)
K1 = pd.read_csv('data/K/cands1.csv'); K1['cat'] = K1.cls + K1.tid.astype(str); NF = {'f146': 24, 'f106': 48, 'f158': 48}; CAL = {}
Mc = T[T.cat != ''].merge(K1[['cat', 'm_f146', 'm_f106', 'm_f158', 'n_f146', 'n_f106', 'n_f158']], on='cat', how='left')
for f in ZP:
    g = Mc[(~Mc.det.isin([3, 8, 12, 16])) & (Mc['n_' + f] >= 0.7 * NF[f]) & (Mc['m_' + f] < 26.6)]
    ratio = 10 ** ((31.4 - g['m_' + f]) / 2.5) / g['f_' + f]; CAL[f] = float(np.median(ratio)) if len(g) >= 1 else np.nan
    print('calibration', f, 'n', len(g), 'factor %.2f' % CAL[f], 'scatter (mag) %.2f' % (2.5 * np.std(np.log10(ratio)) if len(g) > 1 else np.nan))
cm = np.nanmedian(list(CAL.values())) if np.isfinite(list(CAL.values())).any() else 1.8
for f in ZP:
    c = CAL[f] if np.isfinite(CAL[f]) else cm; T['f_' + f] *= c; T['e_' + f] *= c
T = T.merge(K1[['cat', 'm_f146', 'm_f106', 'm_f158']].rename(columns={'m_f146': 'cat_m146', 'm_f106': 'cat_m106', 'm_f158': 'cat_m158'}), on='cat', how='left'); T = T[T.ring < np.maximum(1.2, 0.15 * T.snr)].reset_index(drop=True); print('rejected for elevated stamp background (artifact):', nb - len(T))
# colours from the bright ones, then a combined magnitude
b = T[T.snr > 25]; c106 = np.median(b.f_f106 / b.f_f146); c158 = np.median(b.f_f158 / b.f_f146); print('median flux ratios F106/F146 %.3f  F158/F146 %.3f  (n=%d)' % (c106, c158, len(b)))
w = 1 / T.e_f146**2 + c106**2 / T.e_f106**2 + c158**2 / T.e_f158**2
T['f146eq'] = (T.f_f146 / T.e_f146**2 + c106 * T.f_f106 / T.e_f106**2 + c158 * T.f_f158 / T.e_f158**2) / w; T['e146eq'] = 1 / np.sqrt(w)
T['m146'] = 31.4 - 2.5 * np.log10(T.f146eq.clip(lower=1e-3))
cm146 = np.nanmean(np.c_[T.cat_m146, T.cat_m106 + 2.5 * np.log10(c106), T.cat_m158 + 2.5 * np.log10(c158)], axis=1) if len(T) else []
T['m146'] = np.where(np.isfinite(cm146) & (T.snr > 40), cm146, T.m146)      # bright objects: catalogue photometry (stack values are clipped)
T['V_est'] = T.m146 + 0.95
ph = np.degrees(np.arcsin(np.clip(np.sin(np.radians(113.7)) * 1.01 / T.r_au, 0, 1)))
T['H_est'] = T.V_est - 5 * np.log10(T.r_au * T.delta_au) - 0.15 * ph
T['nfilt3'] = (T[['sn_f146', 'sn_f106', 'sn_f158']] >= 3).sum(axis=1)     # filters (= separate time blocks) in which the object is individually seen at S/N >= 3
SLOW_OK = [(302.68383, -20.04381)]     # slow tracks reproduced by the independent targeted stack of raw cutouts (track_test.py / local_control.py)
okslow = np.array([any(abs(r - a) < 2e-4 and abs(d - b) < 2e-4 for a, b in SLOW_OK) for r, d in zip(T.ra, T.dec)])
T['grade'] = np.where((T.rate < 0.35) & ~okslow, 'X', np.where((T.nfilt3 < 2) & (T.snr < 12), 'C', np.where(T.snr >= 8, 'A', 'B')))     # C: signal in one filter block only -> doubtful     # X: slow track (>~200 AU); template self-subtraction and static-source residuals make these unverified
T = T.sort_values(['snr'], ascending=False).reset_index(drop=True); T.insert(0, 'id', [f'KS{i + 1:03d}' for i in range(len(T))])
def pubid(c):     # internal 'TNO91' -> public id 'KT091' used in results/K_catalog_candidates.csv
    c = '' if not isinstance(c, str) else c
    for k, p in (('TNO', 'KT'), ('slow', 'KJ'), ('MBA', 'KM')):
        if c.startswith(k): return '%s%03d' % (p, int(c[len(k):]))
    return c
T['cat'] = [pubid(c) for c in T.cat]
os.makedirs('results', exist_ok=True); T.to_csv('results/K_stack_candidates.csv', index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_rows', 500)
print(T[['id', 'det', 'ra', 'dec', 'rate', 'pa', 'snr', 'sn_f146', 'sn_f106', 'sn_f158', 'm146', 'r_au', 'inc', 'H_est', 'cat', 'wcs_rms']].round(3).to_string())
print('grades', T.grade.value_counts().to_dict()); print('total', len(T), 'new', (T.cat == '').sum(), ' with distant circular solution', T.r_au.notna().sum())
