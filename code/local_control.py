"""Local false-alarm test for a slow stack detection: stack the same raw cutout along slow velocities in ALL directions and
compare the strongest peaks in unphysical directions with the candidate's.  usage: local_control.py NAME vE vN"""
import sys, numpy as np
from scipy import ndimage
nm = sys.argv[1]; vE0, vN0 = float(sys.argv[2]), float(sys.argv[3])
Z = np.load(f'data/K/cut/{nm}_cube.npz', allow_pickle=True); cube = Z['cube'].astype(float); f = Z['filt'].astype(str); det = int(Z['det']); H = 40
t = Z['mjd'] * 24 - float(np.load('data/K/stack/vgrid.npz')['tm']) * 24
W = np.load('data/K/stack/wcsfit.npz'); ty, tx = min(int(float(Z['y']) // 1022), 3), min(int(float(Z['x']) // 1022), 3); J = W[f'J_{det}_{ty}_{tx}']
k = np.exp(-(np.mgrid[-3:4, -3:4]**2).sum(0) / (2 * 0.75**2)); k /= k.sum(); num = []; den = []
for ff in ('f146', 'f106', 'f158'):
    m = f == ff; c = cube[m] - np.nanmedian(cube[m], axis=(1, 2))[:, None, None]; d = c - np.nanmedian(c, axis=0); s = 1.4826 * np.nanmedian(abs(d), axis=0); s = np.maximum(s, np.nanmedian(s))
    bad = ~np.isfinite(d) | (abs(d) > 8 * s); w = np.where(bad, 0, 1 / s**2); dw = np.where(bad, 0, d) * w
    num += [ndimage.correlate(x, k) for x in dw]; den += [ndimage.correlate(x, k**2) for x in w]
order = np.r_[np.flatnonzero(f == 'f146'), np.flatnonzero(f == 'f106'), np.flatnonzero(f == 'f158')]; tt = t[order]; num = np.array(num); den = np.array(den)
def stack(vE, vN):
    v = J @ np.array([vE, vN]); N = 0; D = 0
    for i in range(len(tt)):
        sh = (-v[1] * tt[i], -v[0] * tt[i]); N = N + ndimage.shift(num[i], sh, order=1); D = D + ndimage.shift(den[i], sh, order=1)
    return (N / np.sqrt(np.maximum(D, 1e-30)))[12:-12, 12:-12]
s0 = stack(vE0, vN0); c = s0.shape[0] // 2; print(nm, 'candidate velocity: S/N at centre %.1f (max in map %.1f)' % (s0[c - 1:c + 2, c - 1:c + 2].max(), s0.max()))
sp = np.hypot(vE0, vN0); pa0 = np.degrees(np.arctan2(vE0, vN0)); res = []
for dpa in range(0, 360, 20):
    best = 0
    for fac in (0.7, 1.0, 1.4):
        a = np.radians(pa0 + dpa); s = stack(fac * sp * np.sin(a), fac * sp * np.cos(a))
        if dpa == 0: s[c - 3:c + 4, c - 3:c + 4] = 0
        best = max(best, s.max())
    res.append((dpa, best))
print('strongest peak anywhere in the cutout, by direction offset from the candidate (same speeds x0.7/1/1.4):'); print('  '.join('%d:%.1f' % r for r in res))
print('peaks >= candidate in unphysical directions (|offset| > 60 deg): %d of %d direction bins' % (sum(1 for d, b in res if 60 < d < 300 and b >= s0[c - 1:c + 2, c - 1:c + 2].max()), sum(1 for d, b in res if 60 < d < 300)))
