"""Short-arc search of one HLWAS-tiling visit (3 dithered exposures within minutes).
usage: hlwas.py root outdir   -> outdir/<root>_src.parquet (bright sources with fitted motion), <root>_fast.csv (3-point fast movers)"""
import sys, os, time, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__)); import catfetch, mover
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
root, out = sys.argv[1], sys.argv[2]; os.makedirs(out, exist_ok=True)
prog = str(int(root[1:6]))
keys = [l.split('\t')[0] for l in open(f'lists/L4/{prog}.tsv') if l.split('/')[-1].split('_')[0] == root]
t = time.time(); T, M = catfetch.fetch_group(keys, 16)
T = T[np.isfinite(T.ra_centroid) & np.isfinite(T.dec_centroid)].reset_index(drop=True)
if os.environ.get('POS') == 'psf':
    k = np.isfinite(T.ra_psf.values) & np.isfinite(T.dec_psf.values) & (T.psf_flags.values == 0); T.loc[k, 'ra_centroid'] = T.ra_psf.values[k]; T.loc[k, 'dec_centroid'] = T.dec_psf.values[k]; print('psf positions used for', k.mean())
ra0, dec0 = np.nanmedian(M.tra), np.nanmedian(M.tdec); t0 = M.mjd_start.min()
T['xc'], T['yc'] = mover.tanproj(T.ra_centroid.values, T.dec_centroid.values, ra0, dec0); T['th'] = (T.mjd.values - t0) * 24
T['eid'] = pd.factorize(T.root + '_' + T.exp.astype(str))[0]; nexp = T.eid.nunique()
print(root, 'cats', len(keys), 'rows', len(T), 'nexp', nexp, 'times h', np.round(np.sort(T.groupby('eid').th.mean().values), 4), 'fetch', round(time.time() - t), 's', flush=True)
def polycal(T, niter=3, link=0.3):
    """per (exposure, detector) polynomial re-registration in detector coordinates onto mean positions of matched point sources"""
    x = T.xc.values.copy(); y = T.yc.values.copy(); u = T.x_centroid.values / 2044 - 1; v = T.y_centroid.values / 2044 - 1
    with np.errstate(all='ignore'): s_ = np.fmax(T.aper04_flux.values / T.aper04_flux_err.values, T.psf_flux.values / T.psf_flux_err.values)
    good = np.flatnonzero((s_ > 15) & (T.ellipticity.values < 0.3) & np.isfinite(x) & np.isfinite(u))
    chip = T.eid.values.astype(np.int64) * 32 + T.det.values
    for it in range(niter):
        tr = cKDTree(np.c_[x[good], y[good]]); pr = tr.query_pairs(link if it == 0 else 0.15, output_type='ndarray')
        g = coo_matrix((np.ones(len(pr), np.int8), (pr[:, 0], pr[:, 1])), shape=(len(good), len(good))); nc, lab = connected_components(g, directed=False)
        N = np.bincount(lab, minlength=nc); ne = pd.Series(T.eid.values[good]).groupby(lab).nunique().reindex(range(nc)).values
        mx = np.bincount(lab, weights=x[good], minlength=nc) / N; my = np.bincount(lab, weights=y[good], minlength=nc) / N
        ok = (N[lab] >= 2) & (N[lab] == ne[lab]); gi = good[ok]; dx = x[gi] - mx[lab[ok]]; dy = y[gi] - my[lab[ok]]; nfit = N[lab[ok]]
        sh = []
        for c in np.unique(chip):
            m = np.flatnonzero(chip[gi] == c); allm = np.flatnonzero(chip == c)
            if len(m) < 12: continue
            def basis(uu, vv, o): return np.stack([uu**i * vv**j for i in range(o + 1) for j in range(o + 1 - i)], axis=1)
            o = 3 if len(m) >= 150 else 2 if len(m) >= 50 else 1 if len(m) >= 20 else 0
            # residual to the mean includes only (1-1/N) of this chip's offset -> rescale
            f = nfit[m] / (nfit[m] - 1.0); A = basis(u[gi[m]], v[gi[m]], o); k = (abs(dx[m] - np.median(dx[m])) < 0.12) & (abs(dy[m] - np.median(dy[m])) < 0.12)
            cx, *_ = np.linalg.lstsq(A[k], (dx[m] * f)[k], rcond=None); cy, *_ = np.linalg.lstsq(A[k], (dy[m] * f)[k], rcond=None)
            B = basis(u[allm], v[allm], o); x[allm] -= 0.7 * (B @ cx); y[allm] -= 0.7 * (B @ cy); sh.append(np.sqrt(np.mean((A @ cx)**2 + (A @ cy)**2)))
        print(f'  polycal iter {it}: chips {len(sh)} rms correction {1e3 * np.median(sh):.1f} mas', flush=True)
    T['xc'] = x; T['yc'] = y
polycal(T, niter=6)
with np.errstate(all='ignore'): T['sn'] = np.fmax(T.aper04_flux / T.aper04_flux_err, T.psf_flux / T.psf_flux_err)
x, y, th, sn, eid = T.xc.values, T.yc.values, T.th.values, T.sn.values, T.eid.values
# ---- clusters of detections (static or slow): FoF 0.30"
sel = np.flatnonzero(sn > 5)
tree = cKDTree(np.c_[x[sel], y[sel]]); pr = tree.query_pairs(0.30, output_type='ndarray')
g = coo_matrix((np.ones(len(pr), np.int8), (pr[:, 0], pr[:, 1])), shape=(len(sel), len(sel))); nc, lab = connected_components(g, directed=False)
D = T.iloc[sel].assign(lab=lab)
gb = D.groupby('lab'); N = gb.size(); neid = gb.eid.nunique()
good = N.index[(N == neid) & (N >= 2)]            # one detection per exposure
D = D[D.lab.isin(good)]
sig = np.maximum(0.012, 0.15 / D.sn.values); w = 1 / sig**2
def wsum(v): return pd.Series(v * w, index=D.lab.values).groupby(level=0).sum()
S = wsum(np.ones(len(D))); tm = wsum(D.th.values) / S; xm = wsum(D.xc.values) / S; ym = wsum(D.yc.values) / S
dt = D.th.values - tm.reindex(D.lab.values).values; dx = D.xc.values - xm.reindex(D.lab.values).values; dy = D.yc.values - ym.reindex(D.lab.values).values
Stt = wsum(dt * dt); vx = wsum(dt * dx) / Stt; vy = wsum(dt * dy) / Stt; sv = 1 / np.sqrt(Stt)
rx = dx - vx.reindex(D.lab.values).values * dt; ry = dy - vy.reindex(D.lab.values).values * dt; chi1 = wsum(rx * rx + ry * ry)
gb = D.groupby('lab')
R = pd.DataFrame(dict(n=gb.size(), span=gb.th.agg(np.ptp), vx=vx, vy=vy, sv=sv, chi1=chi1, x0=xm, y0=ym, tmid=tm, ra=gb.ra_centroid.median(), dec=gb.dec_centroid.median(), sn=gb.sn.median(),
                      psf=gb.psf_flux.median(), ell=gb.ellipticity.median(), ext=gb.is_extended.mean(), fwhm=gb.fwhm.median(), sharp=gb.sharpness.median(), flag=gb.image_flags.max(), ndet=gb.det.nunique(),
                      kron=gb.kron_abmag.median()))
R['rate'] = np.hypot(R.vx, R.vy); R['pa'] = np.degrees(np.arctan2(R.vx, R.vy)) % 360; R['sig'] = R.rate / R.sv; R['mag'] = 31.4 - 2.5 * np.log10(R.psf.clip(lower=1e-3))
R['root'] = root; R['mjd'] = t0 + R.tmid / 24
R = R[R.sn > 10].reset_index(drop=True); R.to_parquet(f'{out}/{root}_src.parquet', index=False)
b = R[(R.n == nexp) & (R.sn > 30) & (R.ell < 0.3)]
print('  clusters', len(R), ' n=3 bright point-like', len(b), ' velocity scatter (MAD, "/hr): vx %.3f vy %.3f  median sv %.3f' % (1.4826 * np.median(abs(b.vx - b.vx.median())), 1.4826 * np.median(abs(b.vy - b.vy.median())), b.sv.median()), flush=True)
# ---- fast movers: detections not in any multi-exposure cluster, linked as 3-point uniform-motion triplets (up to 150"/hr)
used = np.zeros(len(T), bool); used[D.index.values] = True
cand = np.flatnonzero(~used & (sn > 5) & (T.ellipticity.values < 0.6)); e = eid[cand]; order = np.argsort(T.groupby('eid').th.mean().values)
ix = [cand[e == k] for k in order]; rows = []
if nexp == 3 and all(len(i) for i in ix):
    tt = [th[i].mean() for i in ix]; t2 = cKDTree(np.c_[x[ix[1]], y[ix[1]]]); t3 = cKDTree(np.c_[x[ix[2]], y[ix[2]]])
    rmax = 150.0 * (tt[1] - tt[0])
    for a in ix[0]:
        for jb in t2.query_ball_point([x[a], y[a]], rmax):
            b_ = ix[1][jb]; d = np.hypot(x[b_] - x[a], y[b_] - y[a])
            if d < 0.35: continue
            f = (tt[2] - tt[0]) / (tt[1] - tt[0]); px, py = x[a] + (x[b_] - x[a]) * f, y[a] + (y[b_] - y[a]) * f
            for jc in t3.query_ball_point([px, py], 0.25):
                c = ix[2][jc]; m = [a, b_, c]; d_ = T.iloc[m]
                fl = d_.psf_flux.values
                rows.append(dict(root=root, ra=d_.ra_centroid.values[1], dec=d_.dec_centroid.values[1], mjd=d_.mjd.values[1], vx=(x[c] - x[a]) / (th[c] - th[a]), vy=(y[c] - y[a]) / (th[c] - th[a]),
                                 resid=np.hypot(x[c] - px, y[c] - py), sn=np.median(sn[m]), mag=31.4 - 2.5 * np.log10(max(np.nanmedian(fl), 1e-3)), fratio=np.nanmax(fl) / max(np.nanmin(fl), 1e-3),
                                 ell=np.median(d_.ellipticity), x0=x[b_], y0=y[b_], ra1=d_.ra_centroid.values[0], dec1=d_.dec_centroid.values[0], ra3=d_.ra_centroid.values[2], dec3=d_.dec_centroid.values[2],
                                 mjd1=d_.mjd.values[0], mjd3=d_.mjd.values[2]))
F = pd.DataFrame(rows)
if len(F): F['rate'] = np.hypot(F.vx, F.vy); F['pa'] = np.degrees(np.arctan2(F.vx, F.vy)) % 360
F.to_csv(f'{out}/{root}_fast.csv', index=False)
print('  unclustered dets per exp', [len(i) for i in ix], ' fast triplets', len(F), ' good (sn>7, fratio<2.5):', int(((F.sn > 7) & (F.fratio < 2.5)).sum()) if len(F) else 0, flush=True)
print('HLDONE', root, flush=True)
