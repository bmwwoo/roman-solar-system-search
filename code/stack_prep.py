"""Shift-and-stack preparation for one detector of an undithered field.
Downloads data+dq of every exposure (range requests, nothing kept on disk), builds per-filter median templates, difference
images, per-pixel noise from the time series, and matched-filter S/N frames Z_i (float16 cube).
usage: stack_prep.py exptable.csv det outdir
outputs: outdir/Z_detNN.npy (nframe,4088,4088 float16), outdir/meta_detNN.npz (times, filters, kernels, norm maps)"""
import sys, os, time, numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
from scipy import ndimage
sys.path.insert(0, os.path.dirname(__file__)); import romanimg
NY = NX = 4088
BAD = 0x1 | 0x2          # DO_NOT_USE, SATURATED

def load(r):
    d, q = romanimg.read_cal(romanimg.calkey(r.root, int(r.exp), int(r.det), r.filt))
    d = d.astype(np.float32, copy=True); bad = (q & BAD) != 0; d[bad | ~np.isfinite(d)] = np.nan
    return d, (q & 0x2) != 0

def chunked(fn, cube, step=128):
    out = np.empty(cube.shape[1:], np.float32)
    for y in range(0, cube.shape[1], step): out[y:y + step] = fn(cube[:, y:y + step], axis=0)
    return out

def epsf(tmpl, sky_sig, half=3):
    """empirical pixel-phase-averaged PSF from bright unsaturated isolated stars of the template"""
    t = np.nan_to_num(tmpl, nan=0.0); mx = ndimage.maximum_filter(t, 9)
    pk = np.argwhere((t == mx) & (t > 80 * sky_sig) & (t < 4000 * sky_sig))
    st = []
    for y, x in pk:
        if y < 8 or x < 8 or y > NY - 9 or x > NX - 9: continue
        c = tmpl[y - half:y + half + 1, x - half:x + half + 1]
        if not np.isfinite(c).all(): continue
        big = t[y - 7:y + 8, x - 7:x + 8].copy(); ring = big.copy(); ring[3:12, 3:12] = 0
        if ring.max() > 0.08 * t[y, x]: continue
        s = c.sum()
        if c[half, half] / s < 0.12: continue      # extended
        st.append(c / s)
    st = np.array(st)
    if len(st) < 20: return None, len(st)
    k = np.median(st, axis=0); k = np.clip(k, 0, None); return (k / k.sum()).astype(np.float32), len(st)

def main():
    E = pd.read_csv(sys.argv[1]); det = int(sys.argv[2]); out = sys.argv[3]; os.makedirs(out, exist_ok=True)
    e = E[E.det == det].sort_values('mjd_mid').reset_index(drop=True); n = len(e)
    Z = np.lib.format.open_memmap(f'{out}/Z_det{det:02d}.npy', mode='w+', dtype=np.float16, shape=(n, NY, NX))
    meta = dict(mjd=e.mjd_mid.values, filt=e.filt.values.astype(str), root=e.root.values.astype(str), exp=e.exp.values)
    fnoise = np.zeros(n, np.float32); zstd = np.zeros(n, np.float32)
    for filt, g in e.groupby('filt', sort=False):
        t = time.time(); idx = g.index.values
        with ThreadPoolExecutor(4) as ex: res = list(ex.map(load, [r for r in g.itertuples()]))
        cube = np.stack([r[0] for r in res]); satfrac = np.mean([r[1] for r in res], axis=0, dtype=np.float32); del res
        print(det, filt, 'loaded', cube.shape, round(time.time() - t), 's', flush=True)
        for i in range(len(cube)): cube[i] -= np.nanmedian(cube[i, ::7, ::7])
        tmpl = chunked(np.nanmedian, cube)
        cube -= tmpl
        for i in range(len(cube)): cube[i] -= np.nanmedian(cube[i, ::7, ::7])
        sig = chunked(np.nanmedian, np.abs(cube)) if False else None
        sig = np.empty((NY, NX), np.float32)
        for y in range(0, NY, 128): sig[y:y + 128] = 1.4826 * np.nanmedian(np.abs(cube[:, y:y + 128]), axis=0)
        gs = np.nanmedian(sig[::5, ::5]); sig = np.where(np.isfinite(sig) & (sig > 0), sig, np.inf)
        sm = ndimage.median_filter(np.where(np.isfinite(sig), sig, gs), 5)
        sig = np.maximum(sig, sm).astype(np.float32)
        # bright-star mask: template far above sky, grown
        star = ndimage.binary_dilation(np.nan_to_num(tmpl, nan=0.0) > 1000 * gs, iterations=2) | ndimage.binary_dilation(satfrac > 0.5, iterations=5)
        nfin = np.isfinite(cube).sum(axis=0)
        w = np.where(star | (nfin < 0.6 * len(cube)), 0.0, 1.0 / sig**2).astype(np.float32)
        k, nst = epsf(tmpl, gs)
        if k is None:
            yy, xx = np.mgrid[-3:4, -3:4]; k = np.exp(-(xx**2 + yy**2) / (2 * 0.8**2)); k = (k / k.sum()).astype(np.float32)
        print(det, filt, 'sky sigma', round(float(gs), 4), 'psf stars', nst, 'peak frac', round(float(k[3, 3]), 3), 'masked frac', round(float((w == 0).mean()), 4), flush=True)
        den = ndimage.correlate(w, k**2, mode='constant'); sden = np.sqrt(np.maximum(den, 1e-12))
        meta[f'k_{filt}'] = k; meta[f'den_{filt}'] = den.astype(np.float32); meta[f'tmpl_{filt}'] = tmpl.astype(np.float16) if False else np.zeros(1)
        for j, i in enumerate(idx):
            d = cube[j]; ok = np.isfinite(d)
            num = ndimage.correlate(np.where(ok, d, 0) * w, k, mode='constant')
            # correct denominator for this frame's missing pixels (approx: scale by local valid fraction)
            z = num / sden; z[den <= 1e-10] = 0
            s = 1.4826 * np.median(np.abs(z[::5, ::5][z[::5, ::5] != 0])); zstd[i] = s
            z /= s; fnoise[i] = np.median(1 / sden[::9, ::9][den[::9, ::9] > 1e-10]) * s
            Z[i] = np.clip(z, -60, 60).astype(np.float16)
        del cube
        print(det, filt, 'done', round(time.time() - t), 's  zstd', zstd[idx].round(3)[:6], flush=True)
    Z.flush(); meta['fnoise'] = fnoise; meta['zstd'] = zstd
    np.savez(f'{out}/meta_det{det:02d}.npz', **meta); print('PREPDONE', det, flush=True)

if __name__ == '__main__': main()
