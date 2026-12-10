"""Fetch one F146 exposure of field K for all 18 detectors, keep only a 4x4-binned copy.
Output: data/K/cut/fieldmap_f146.npz  (img_NN = 1022x1022 float32, aff_NN = 2x3 pixel->(xi,eta) deg)"""
import sys, numpy as np, pandas as pd
sys.path.insert(0, 'code')
import romanimg

RA0, DEC0 = 303.1226, -19.9260
B = 4
E = pd.read_csv('data/K/exptable.csv')
e0 = E[(E.filt == 'f146')].sort_values('mjd_mid').iloc[0]
root, exp = e0.root, int(e0.exp)


def tan(ra, dec):
    a, d, a0, d0 = np.radians(ra), np.radians(dec), np.radians(RA0), np.radians(DEC0)
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0)
    xi = np.cos(d) * np.sin(a - a0) / c
    eta = (np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / c
    return np.degrees(xi), np.degrees(eta)


out = {}
for det in range(1, 19):
    key = romanimg.calkey(root, exp, det, 'f146')
    data, _ = romanimg.read_cal(key, want_dq=False)
    d = np.where(np.isfinite(data), data, np.nan)
    med = np.nanmedian(d)
    d = np.where(np.isfinite(d), d, med)
    img = d.reshape(4088 // B, B, 4088 // B, B).mean(axis=(1, 3)).astype('f4')
    C = pd.read_parquet(f'data/K/compact/det{det:02d}.parquet', columns=['x_psf', 'y_psf', 'ra_psf', 'dec_psf', 'iexp', 'det_significance'])
    C = C[(C.iexp == 0) & (C.det_significance > 20)].dropna()
    xi, eta = tan(C.ra_psf.values, C.dec_psf.values)
    A = np.c_[C.x_psf.values, C.y_psf.values, np.ones(len(C))]
    for it in range(3):
        cx, *_ = np.linalg.lstsq(A, xi, rcond=None)
        cy, *_ = np.linalg.lstsq(A, eta, rcond=None)
        r = np.hypot(A @ cx - xi, A @ cy - eta) * 3600
        ok = r < max(3 * np.median(r), 0.3)
        A, xi, eta = A[ok], xi[ok], eta[ok]
    out[f'img_{det:02d}'] = img
    out[f'aff_{det:02d}'] = np.array([cx, cy])
    print(det, key.split('/')[-1], 'median %.3f' % med, 'affine rms %.2f"' % np.sqrt(np.mean(r[ok] ** 2)), 'n', ok.sum(), flush=True)
np.savez_compressed('data/K/cut/fieldmap_f146.npz', root=root, exp=exp, **out)
print('FETCHDONE')
