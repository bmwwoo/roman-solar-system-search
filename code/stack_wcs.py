"""Per-detector, per-tile affine maps between tangent-plane arcsec (east,north about field centre) and detector pixels, from the catalogs. writes data/K/stack/wcsfit.npz"""
import numpy as np, pandas as pd, sys, os
sys.path.insert(0, 'code'); import mover
RA0, DEC0 = 303.1226, -19.9260; NT = 4; CORE = 1022; out = {}
for det in range(1, 19):
    d = pd.read_parquet(f'data/K/compact/det{det:02d}.parquet', columns=['x_centroid', 'y_centroid', 'ra_centroid', 'dec_centroid', 'psf_flux', 'psf_flux_err', 'iexp'])
    d = d[(d.psf_flux / d.psf_flux_err > 20) & (d.iexp < 6)].dropna()
    xi, eta = mover.tanproj(d.ra_centroid.values, d.dec_centroid.values, RA0, DEC0)
    for ty in range(NT):
        for tx in range(NT):
            m = (d.y_centroid.values > ty * CORE - 150) & (d.y_centroid.values < (ty + 1) * CORE + 150) & (d.x_centroid.values > tx * CORE - 150) & (d.x_centroid.values < (tx + 1) * CORE + 150)
            A = np.c_[xi[m], eta[m], np.ones(m.sum())]
            cx, *_ = np.linalg.lstsq(A, d.x_centroid.values[m], rcond=None); cy, *_ = np.linalg.lstsq(A, d.y_centroid.values[m], rcond=None)
            res = np.hypot(A @ cx - d.x_centroid.values[m], A @ cy - d.y_centroid.values[m])
            out[f'J_{det}_{ty}_{tx}'] = np.array([cx[:2], cy[:2]]); out[f'C_{det}_{ty}_{tx}'] = np.array([cx, cy])
            # inverse: sky from pixel
            B = np.c_[d.x_centroid.values[m], d.y_centroid.values[m], np.ones(m.sum())]
            ix, *_ = np.linalg.lstsq(B, xi[m], rcond=None); ie, *_ = np.linalg.lstsq(B, eta[m], rcond=None); out[f'I_{det}_{ty}_{tx}'] = np.array([ix, ie])
    print(det, 'stars', len(d), 'last tile med resid pix', round(float(np.median(res)), 3), 'J', out[f'J_{det}_1_1'].round(3).tolist(), flush=True)
np.savez('data/K/stack/wcsfit.npz', **out)
