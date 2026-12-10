"""Targeted shift-and-stack on a raw cutout cube for a hypothesised track.  usage: track_test.py name vE vN [tref_filter]
(vE, vN in arcsec/hr; cutout centred on the position at the mid-time of tref_filter, default f106)"""
import sys, numpy as np, pandas as pd
from scipy import ndimage
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
nm = sys.argv[1]; vE, vN = float(sys.argv[2]), float(sys.argv[3]); tf = sys.argv[4] if len(sys.argv) > 4 else 'f106'
Z = np.load(f'data/K/cut/{nm}_cube.npz', allow_pickle=True); cube = Z['cube'].astype(float); f = Z['filt'].astype(str); t = Z['mjd'] * 24; det = int(Z['det']); H = cube.shape[1] // 2
W = np.load('data/K/stack/wcsfit.npz'); ty, tx = min(int(float(Z['y']) // 1022), 3), min(int(float(Z['x']) // 1022), 3); J = W[f'J_{det}_{ty}_{tx}']
t = (t - float(np.load('data/K/stack/vgrid.npz')['tm']) * 24) if tf == 'tm' else (t - t[f == tf].mean() if tf != 'mid' else t - t.mean()); fx, fy = float(Z['x']) - int(Z['x0']), float(Z['y']) - int(Z['y0'])
k = np.exp(-(np.mgrid[-3:4, -3:4]**2).sum(0) / (2 * 0.75**2)); k /= k.sum()
D = np.zeros_like(cube); S = np.zeros_like(cube)
for ff in ('f146', 'f106', 'f158'):
    m = f == ff; c = cube[m] - np.nanmedian(cube[m], axis=(1, 2))[:, None, None]; tmpl = np.nanmedian(c, axis=0); d = c - tmpl
    sig = 1.4826 * np.nanmedian(abs(d), axis=0); sig = np.maximum(sig, np.nanmedian(sig)); D[m] = d; S[m] = sig
bad = ~np.isfinite(D) | (abs(D) > 8 * S); w = np.where(bad, 0, 1 / S**2); Dw = np.where(bad, 0, D) * w
num = np.stack([ndimage.correlate(x, k) for x in Dw]); den = np.stack([ndimage.correlate(x, k**2) for x in w])       # flux = num/den, var = 1/den
def stack(vx, vy, sel=None, half=12):
    sel = np.ones(len(t), bool) if sel is None else sel; N = np.zeros((2 * half + 1, 2 * half + 1)); Dn = np.zeros_like(N)
    for i in np.flatnonzero(sel):
        sh = (-(fy + vy * t[i]), -(fx + vx * t[i])); a = ndimage.shift(num[i], sh, order=1)[H - half:H + half + 1, H - half:H + half + 1]; b = ndimage.shift(den[i], sh, order=1)[H - half:H + half + 1, H - half:H + half + 1]; N += a; Dn += b
    return N / np.sqrt(np.maximum(Dn, 1e-30)), N / np.maximum(Dn, 1e-30)
def pix(vE, vN): v = J @ np.array([vE, vN]); return v[0], v[1]
vx, vy = pix(vE, vN); print(nm, 'det', det, 'tile', ty, tx, 'pixel velocity (%.3f, %.3f) pix/hr' % (vx, vy), ' frames', len(t))
sn, fl = stack(vx, vy); c = sn[11:14, 11:14]; print('tracked stack: S/N at predicted position (3x3 max) %.1f ; max in 25x25 box %.1f ; box rms %.2f' % (c.max(), sn.max(), 1.4826 * np.median(abs(sn - np.median(sn)))))
for ff in ('f146', 'f106', 'f158'):
    s1, _ = stack(vx, vy, f == ff); print('   %s: %.1f' % (ff, s1[11:14, 11:14].max()))
s0, _ = stack(0, 0); print('static (v=0) stack at same place: %.1f ; mirrored velocity: %.1f' % (s0[11:14, 11:14].max(), stack(-vx, -vy)[0][11:14, 11:14].max()))
best = (0, 0, 0)
for de in np.arange(-0.08, 0.081, 0.01):
    for dn in np.arange(-0.08, 0.081, 0.01):
        a, b = pix(vE + de, vN + dn); s1, _ = stack(a, b, half=3); v = s1[2:5, 2:5].max()
        if v > best[0]: best = (v, vE + de, vN + dn)
print('velocity scan +-0.08"/hr: best S/N %.1f at vE %.3f vN %.3f' % best)
fig, ax = plt.subplots(1, 5, figsize=(13, 2.9))
for a, (im, ttl) in zip(ax, [(sn, 'tracked, all'), (stack(vx, vy, f == 'f146')[0], 'tracked F146'), (stack(vx, vy, f == 'f106')[0], 'tracked F106'), (stack(vx, vy, f == 'f158')[0], 'tracked F158'), (s0, 'not tracked (v=0)')]):
    a.imshow(im, origin='lower', cmap='gray_r', vmin=-3, vmax=8, interpolation='nearest'); a.set_title(f'{ttl}  peak {im[11:14, 11:14].max():.1f}', fontsize=8); a.set_xticks([]); a.set_yticks([])
plt.suptitle(f'{nm}: difference-image stack along ({vE:.3f}, {vN:.3f}) arcsec/hr', fontsize=9); plt.tight_layout(); plt.savefig(f'figs/tracktest_{nm}.png', dpi=110)
