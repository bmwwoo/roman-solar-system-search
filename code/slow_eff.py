"""Recovery efficiency of the difference-image stack versus sky rate (template self-subtraction for slow movers), by injecting
synthetic sources into a blank raw cutout cube."""
import numpy as np
from scipy import ndimage
Z = np.load('data/K/cut/T8_cube.npz', allow_pickle=True); cube0 = Z['cube'].astype(float); f = Z['filt'].astype(str); t = Z['mjd'] * 24; t = t - t.mean(); H = 40
J = np.load('data/K/stack/wcsfit.npz')['J_4_0_3']; k = np.exp(-(np.mgrid[-3:4, -3:4]**2).sum(0) / (2 * 0.75**2)); k /= k.sum(); yy, xx = np.mgrid[0:81, 0:81]
sig0 = np.array([1.4826 * np.nanmedian(abs(c - np.nanmedian(c))) for c in cube0]); k2 = 1 / (4 * np.pi * 0.75**2)
def run(rate, snr_tot=15.0, x0=40.0, y0=52.0):
    v = J @ (rate * np.array([np.sin(np.radians(257)), np.cos(np.radians(257))])); cube = cube0.copy()
    for i in range(len(t)):
        F = snr_tot / np.sqrt(len(t)) * sig0[i] / np.sqrt(k2); cube[i] += F * np.exp(-((xx - (x0 + v[0] * t[i]))**2 + (yy - (y0 + v[1] * t[i]))**2) / (2 * 0.75**2)) / (2 * np.pi * 0.75**2)
    N = 0; Dn = 0; out = {}
    for ff in ('f146', 'f106', 'f158'):
        m = np.flatnonzero(f == ff); c = cube[m] - np.nanmedian(cube[m], axis=(1, 2))[:, None, None]; d = c - np.nanmedian(c, axis=0); s = 1.4826 * np.nanmedian(abs(d), axis=0); s = np.maximum(s, np.nanmedian(s))
        bad = ~np.isfinite(d) | (abs(d) > 8 * s); w = np.where(bad, 0, 1 / s**2); dw = np.where(bad, 0, d) * w; n_ = 0; d_ = 0
        for j, i in enumerate(m):
            sh = (-(y0 - H + v[1] * t[i]), -(x0 - H + v[0] * t[i])); n_ = n_ + ndimage.shift(ndimage.correlate(dw[j], k), sh, order=1)[H - 1:H + 2, H - 1:H + 2]; d_ = d_ + ndimage.shift(ndimage.correlate(w[j], k**2), sh, order=1)[H - 1:H + 2, H - 1:H + 2]
        out[ff] = (n_ / np.sqrt(d_)).max(); N = N + n_; Dn = Dn + d_
    return (N / np.sqrt(Dn)).max(), out
base = run(1.2)[0]
print('rate("/hr)  ~distance(AU)  recovered S/N (injected 15)  relative to fast case   per filter')
for rate in (1.2, 0.8, 0.5, 0.35, 0.25, 0.19, 0.14, 0.10, 0.07, 0.05):
    s, o = run(rate); print('  %.2f        %5.0f          %5.1f                      %.2f               %s' % (rate, 0.191 * 300 / rate if rate < 0.5 else np.nan, s, s / base, {a: round(b, 1) for a, b in o.items()}))
