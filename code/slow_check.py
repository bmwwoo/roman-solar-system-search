"""Independent check of a slow stack detection from raw cutouts: per-filter-epoch mean images (no template subtraction);
a real mover is a point source whose position steps along the track between the filter epochs.  usage: slow_check.py ID [snapshot.csv]"""
import sys, numpy as np, pandas as pd
from scipy import ndimage
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
cid = sys.argv[1]; T = pd.read_csv(sys.argv[2] if len(sys.argv) > 2 else 'results/K_stack_candidates.csv'); r = T[T.id == cid].iloc[0]
P = pd.read_csv(f'data/K/stack/peaks_det{int(r.det):02d}.csv'); p = P[P.sid == r.sid].iloc[0]; vx, vy = p.vx, p.vy
G = np.load('data/K/stack/vgrid.npz'); tm = float(G['tm'])
Z = np.load(f'data/K/cut/{cid}_cube.npz', allow_pickle=True); cube = Z['cube'].astype(float); t = (Z['mjd'] - tm) * 24; f = Z['filt'].astype(str); H = cube.shape[1] // 2
dx0, dy0 = float(Z['x']) - int(Z['x0']), float(Z['y']) - int(Z['y0'])
print(cid, 'det', int(r.det), 'pixel velocity (%.3f, %.3f) pix/hr' % (vx, vy), 'snr', round(r.snr, 2))
k = np.exp(-(np.mgrid[-3:4, -3:4]**2).sum(0) / (2 * 0.75**2)); k /= k.sum()
def mf(im):
    im = im - np.nanmedian(im); s = 1.4826 * np.nanmedian(abs(im)); im = np.nan_to_num(im); z = ndimage.correlate(im, k) / np.sqrt((k**2).sum()) / s; return z
eps = [('F146', f == 'f146'), ('F106', f == 'f106'), ('F158', f == 'f158')]
fig, ax = plt.subplots(3, 4, figsize=(11, 8.4)); pos = []
for i, (name, m) in enumerate(eps):
    tmid = t[m].mean(); px, py = H + dx0 + vx * tmid, H + dy0 + vy * tmid; pos.append((px, py))
for i, (name, m) in enumerate(eps):
    cl = cube[m].copy(); med = np.nanmedian(cl, axis=(1, 2)); cl -= med[:, None, None]
    sd = 1.4826 * np.nanmedian(abs(cl - np.nanmedian(cl, axis=0)), axis=0); cc = np.where(abs(cl - np.nanmedian(cl, axis=0)) > 6 * sd, np.nan, cl)     # reject cosmic rays
    A = np.nanmean(cc, axis=0)                                                   # static-sky mean of this filter epoch
    tr = np.stack([ndimage.shift(np.nan_to_num(c), (-(vy * (tt - t[m].mean())), -(vx * (tt - t[m].mean()))), order=1) for c, tt in zip(cc, t[m])]); B = tr.mean(0)   # tracked mean
    zA, zB = mf(A), mf(B)
    row = ['%s epoch (t=%+.1f h): matched-filter S/N at predicted positions of' % (name, t[m].mean())]
    for j, (nm, _) in enumerate(eps):
        x, y = pos[j]; xi, yi = int(round(x)), int(round(y)); row.append('%s: %.1f' % (nm, zB[yi - 1:yi + 2, xi - 1:xi + 2].max()))
    print('  ', '  '.join(row))
    for j, (im, ttl) in enumerate([(A, 'mean (sky-fixed)'), (zA, 'S/N map (sky-fixed)'), (zB, 'S/N map (tracked)')]):
        a = ax[i, j]; s = 1.4826 * np.nanmedian(abs(im - np.nanmedian(im)))
        a.imshow(im, origin='lower', cmap='gray_r', vmin=np.nanmedian(im) - 2 * s, vmax=np.nanmedian(im) + 6 * s, interpolation='nearest'); a.set_xlim(H - 16, H + 16); a.set_ylim(H - 16, H + 16)
        for jj, (x, y) in enumerate(pos): a.plot([x], [y], 'o', ms=13, mfc='none', mec=['tab:blue', 'tab:green', 'tab:red'][jj], mew=1.2 if jj == i else 0.5)
        a.set_title(f'{name} {ttl}', fontsize=8); a.set_xticks([]); a.set_yticks([])
    # difference: this epoch minus mean of the other two (static sources cancel if colours similar)
    ax[i, 3].axis('off')
plt.suptitle(f'{cid}: circles = predicted position in F146 (blue), F106 (green), F158 (red) epochs', fontsize=9); plt.tight_layout(); plt.savefig(f'figs/slowcheck_{cid}.png', dpi=110); print('saved figs/slowcheck_%s.png' % cid)
