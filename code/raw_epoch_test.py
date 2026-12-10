"""Raw (un-differenced) per-epoch test of a slow track: is there a point source at the predicted position in each filter epoch,
and is that sky position empty in the other epochs?   usage: raw_epoch_test.py NAME vE vN"""
import sys, numpy as np
from scipy import ndimage
nm = sys.argv[1]; vE, vN = float(sys.argv[2]), float(sys.argv[3])
Z = np.load(f'data/K/cut/{nm}_cube.npz', allow_pickle=True); cube = Z['cube'].astype(float); f = Z['filt'].astype(str); det = int(Z['det']); H = 40
t = Z['mjd'] * 24 - float(np.load('data/K/stack/vgrid.npz')['tm']) * 24
W = np.load('data/K/stack/wcsfit.npz'); ty, tx = min(int(float(Z['y']) // 1022), 3), min(int(float(Z['x']) // 1022), 3); v = W[f'J_{det}_{ty}_{tx}'] @ np.array([vE, vN])
fx, fy = float(Z['x']) - int(Z['x0']), float(Z['y']) - int(Z['y0']); k = np.exp(-(np.mgrid[-3:4, -3:4]**2).sum(0) / (2 * 0.75**2)); k /= k.sum()
eps = ['f146', 'f106', 'f158']; pos = {e: (H + fx + v[0] * t[f == e].mean(), H + fy + v[1] * t[f == e].mean()) for e in eps}; print(nm, 'pixel velocity', v.round(3), 'predicted epoch positions', {e: tuple(np.round(p, 1)) for e, p in pos.items()})
def snmap(c, tt, track):
    med = np.nanmedian(c, axis=0); s = 1.4826 * np.nanmedian(abs(c - med), axis=0); s = np.maximum(s, np.nanmedian(s)); bad = ~np.isfinite(c) | (abs(c - med) > 6 * s); w = np.where(bad, 0, 1 / s**2); cw = np.where(bad, 0, c) * w; N = 0; D = 0
    for i in range(len(c)):
        sh = (-v[1] * (tt[i] - tt.mean()), -v[0] * (tt[i] - tt.mean())) if track else (0, 0); N = N + ndimage.shift(cw[i], sh, order=1); D = D + ndimage.shift(w[i], sh, order=1)
    M = N / np.maximum(D, 1e-30); M = M - ndimage.median_filter(M, 13)                  # remove smooth local background
    z = ndimage.correlate(M, k) / np.sqrt((k**2).sum()); return z / (1.4826 * np.median(abs(z - np.median(z))))    # empirical normalisation of the S/N map
print('rows: image epoch; columns: S/N at the position predicted for the F146 / F106 / F158 epoch.  A real mover lights up the diagonal only.')
for e in eps:
    m = f == e; c = cube[m] - np.nanmedian(cube[m], axis=(1, 2))[:, None, None]; zs = snmap(c, t[m], False); zt = snmap(c, t[m], True); row = []
    for g in eps:
        x, y = pos[g]; xi, yi = int(round(x)), int(round(y)); zz = zt if g == e else zs; row.append('%5.1f' % zz[yi - 1:yi + 2, xi - 1:xi + 2].max())
    print('  %s  %s    (tracked map: max anywhere %.1f)' % (e, '  '.join(row), zt[8:-8, 8:-8].max()))
