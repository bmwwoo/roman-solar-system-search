"""Zoomed multi-epoch view of one catalogue-level object of field K.
usage: zoom_obj.py KT013      -> data/K/cut/zoom_<id>.npz (cached cutouts), figs/zoom_<id>.png"""
import sys, os, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.ndimage import map_coordinates
sys.path.insert(0, 'code')
import romanimg

OID = sys.argv[1]
RA0, DEC0 = 303.1226, -19.9260
INK, MUTED, BLUE = '#191919', '#666666', '#257de0'
PICK = [('f146', 1), ('f106', 13), ('f158', 1), ('f158', 48)]
WIDE, TIGHT, S_W, S_T = 24.0, 4.0, 0.055, 0.0275      # arcsec across, arcsec per output pixel


def tan(ra, dec):
    a, d, a0, d0 = np.radians(ra), np.radians(dec), np.radians(RA0), np.radians(DEC0)
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0)
    return (np.degrees(np.cos(d) * np.sin(a - a0) / c),
            np.degrees((np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / c))


K = pd.read_csv('results/K_catalog_candidates.csv'); k = K[K.id == OID].iloc[0]; det = int(k.det)
A = pd.read_csv('results/K_catalog_astrometry.csv'); A = A[A.id == OID].sort_values('mjd_utc')
E = pd.read_csv('data/K/exptable.csv'); E = E[E.det == det]
t0 = E.mjd_mid.min()
xi, eta = tan(A.ra_deg.values, A.dec_deg.values); th = (A.mjd_utc.values - t0) * 24
px, py = np.polyfit(th, xi, 1), np.polyfit(th, eta, 1)                    # linear sky track (deg vs hours)
pos = lambda h: (np.polyval(px, h), np.polyval(py, h))
print(OID, 'det', det, 'n', len(A), 'rate %.3f "/hr' % (np.hypot(px[0], py[0]) * 3600),
      'track rms %.0f mas' % (1000 * 3600 * np.sqrt(np.mean((np.polyval(px, th) - xi) ** 2 + (np.polyval(py, th) - eta) ** 2))))
hmid = 0.5 * (th.min() + th.max()); cx, cy = pos(hmid)

cache = f'data/K/cut/zoom_{OID}.npz'
if os.path.exists(cache):
    Z = dict(np.load(cache))
else:
    Z = {}
    for n, (filt, exp) in enumerate(PICK):
        e = E[(E.filt == filt) & (E.exp == exp)].iloc[0]
        data, _ = romanimg.read_cal(romanimg.calkey(e.root, exp, det, filt), want_dq=False)
        C = pd.read_parquet(f'data/K/compact/det{det:02d}.parquet', columns=['x_psf', 'y_psf', 'ra_psf', 'dec_psf', 'mjd', 'det_significance'])
        C = C[(np.abs(C.mjd - e.mjd_mid) < 2e-4) & (C.det_significance > 20)].dropna()
        sx, sy = tan(C.ra_psf.values, C.dec_psf.values)
        M = np.c_[sx, sy, np.ones(len(C))]; X, Y = C.x_psf.values, C.y_psf.values
        near = np.hypot(sx - cx, sy - cy) < 0.03                         # local fit (within ~1.8') -> no distortion error
        M, X, Y = M[near], X[near], Y[near]
        for it in range(3):
            ax_, *_ = np.linalg.lstsq(M, X, rcond=None); ay_, *_ = np.linalg.lstsq(M, Y, rcond=None)
            r = np.hypot(M @ ax_ - X, M @ ay_ - Y); ok = r < max(3 * np.median(r), 0.3); M, X, Y = M[ok], X[ok], Y[ok]
        h = (e.mjd_mid - t0) * 24; ox, oy = pos(h)
        print(filt, exp, 'h=%.2f' % h, 'local sky->pixel rms %.2f px, n=%d' % (np.sqrt(np.mean(r[ok] ** 2)), ok.sum()), flush=True)

        def cut(x0, y0, width, s):
            m = int(round(width / s)); j, i = np.meshgrid(np.arange(m), np.arange(m))
            gx = x0 - (j - (m - 1) / 2) * s / 3600; gy = y0 + (i - (m - 1) / 2) * s / 3600      # east left, north up
            return map_coordinates(np.nan_to_num(data, nan=np.nanmedian(data)), [ay_[0] * gx + ay_[1] * gy + ay_[2], ax_[0] * gx + ax_[1] * gy + ax_[2]], order=1).astype('f4')
        Z[f'w{n}'] = cut(cx, cy, WIDE, S_W); Z[f't{n}'] = cut(ox, oy, TIGHT, S_T); Z[f'h{n}'] = h
        del data
    np.savez_compressed(cache, **Z)


def stretch(img, ref=None):
    ref = img if ref is None else ref
    m = np.median(ref); s = 1.4826 * np.median(np.abs(ref - m))
    return np.arcsinh(np.clip((img - m) / s, -3, None) / 5.0)


plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 10})
fig = plt.figure(figsize=(16, 8.2))
hw = WIDE / 2
for n, (filt, exp) in enumerate(PICK):
    h = float(Z[f'h{n}']); ox, oy = pos(h); dx, dy = (ox - cx) * 3600, (oy - cy) * 3600
    ax = fig.add_axes([0.035 + n * 0.24, 0.375, 0.225, 0.225 * 16 / 8.2])
    ax.imshow(stretch(Z[f'w{n}']), origin='lower', cmap='gray_r', vmin=-0.5, vmax=3.4, extent=(hw, -hw, -hw, hw), interpolation='nearest')
    a, b = pos(th.min()), pos(th.max())
    ax.plot([(a[0] - cx) * 3600, (b[0] - cx) * 3600], [(a[1] - cy) * 3600 - 1.6, (b[1] - cy) * 3600 - 1.6], color=BLUE, lw=1, ls=(0, (4, 3)), alpha=0.9)
    ax.plot(dx, dy, 'o', mfc='none', mec='white', mew=3.2, ms=22); ax.plot(dx, dy, 'o', mfc='none', mec=BLUE, mew=1.8, ms=22)
    ax.set_title(f'{h:.1f} hours   ({filt.upper()} filter)', fontsize=12.5, color=INK, loc='left', pad=6)
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_color('#cccccc')
    if n == 0:
        ax.plot([hw - 1.5, hw - 6.5], [-hw + 1.5, -hw + 1.5], color=INK, lw=2, solid_capstyle='butt')
        ax.text(hw - 4, -hw + 2.0, '5 arcsec', ha='center', va='bottom', color=INK, fontsize=10)
        ax.text(hw - 1.2, hw - 1.2, 'N up, E left', ha='left', va='top', color=MUTED, fontsize=9.5)
    ax2 = fig.add_axes([0.035 + n * 0.24 + 0.045, 0.03, 0.135, 0.135 * 16 / 8.2])
    ax2.imshow(stretch(Z[f't{n}'], Z[f'w{n}']), origin='lower', cmap='gray_r', vmin=-0.5, vmax=3.4, extent=(TIGHT / 2, -TIGHT / 2, -TIGHT / 2, TIGHT / 2), interpolation='nearest')
    ax2.set_xticks([]); ax2.set_yticks([])
    for s in ax2.spines.values(): s.set_color(BLUE); s.set_linewidth(1.5)
    if n == 0:
        ax2.plot([TIGHT / 2 - 0.3, TIGHT / 2 - 1.3], [-TIGHT / 2 + 0.3, -TIGHT / 2 + 0.3], color=INK, lw=2, solid_capstyle='butt')
        ax2.text(TIGHT / 2 - 0.8, -TIGHT / 2 + 0.42, '1 arcsec', ha='center', va='bottom', color=INK, fontsize=9.5)
rate = np.hypot(px[0], py[0]) * 3600
SHARE = len(sys.argv) > 2 and sys.argv[2] == 'share'     # version for posting: no internal label in the headline, data credit added
fig.text(0.035, 0.95, ('A possible new Kuiper belt object, crossing the star field in one night' if SHARE else f'{OID}: the brightest new Kuiper belt candidate, crossing the star field in one night'), fontsize=18, color=INK, weight='bold')
if SHARE: fig.text(0.985, 0.317, f'Public Roman Space Telescope data (program 1083), 30 Sep - 1 Oct 2026. Working label {OID}; candidate, not independently verified.', fontsize=9.5, color=MUTED, ha='right')
fig.text(0.035, 0.908, f'Same {WIDE:.0f}-arcsecond patch of sky at four times. The circled dot moves {rate * (th.max() - th.min()):.0f} arcseconds in {th.max() - th.min():.1f} hours '
         f'along the dashed line (drawn just below the path); everything else stays put.', fontsize=11.5, color=MUTED)
fig.text(0.035, 0.315, f'Close-up of the object itself in each frame ({TIGHT:.0f} arcseconds across)', fontsize=12.5, color=INK)
fig.savefig(f'figs/zoom_{OID}_share.png' if SHARE else f'figs/zoom_{OID}.png', dpi=170, facecolor='white')
print('wrote', f'figs/zoom_{OID}.png')
