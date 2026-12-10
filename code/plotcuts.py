"""usage: plotcuts.py cutdir out.png tid [tid...]  -- rows=objects, cols=epochs; fixed sky frame, circle = predicted position"""
import sys, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
cd, out, tids = sys.argv[1], sys.argv[2], sys.argv[3:]
Z = [np.load(f'{cd}/cut_{t}.npz') for t in tids]; n = max(len(z['cut']) for z in Z)
fig, ax = plt.subplots(len(tids), n + 1, figsize=(1.9 * (n + 1), 2.0 * len(tids)), squeeze=False)
for r, (t, z) in enumerate(zip(tids, Z)):
    comov = []
    for c in range(n):
        a = ax[r, c]; a.set_xticks([]); a.set_yticks([])
        if c >= len(z['cut']): continue
        im = z['cut'][c] - np.nanmedian(z['cut'][c]); s = 1.4826 * np.nanmedian(abs(im))
        a.imshow(im, origin='lower', vmin=-2 * s, vmax=8 * s, cmap='gray_r', interpolation='nearest')
        a.add_patch(plt.Circle((z['xp'][c], z['yp'][c]), 7, fill=False, ec='r', lw=0.8))
        a.set_title(f"{z['filt'][c]} t={z['th'][c]:.1f}h", fontsize=7)
        xi, yi = int(round(float(z['xp'][c]))), int(round(float(z['yp'][c])))
        if 12 <= xi < im.shape[1] - 12 and 12 <= yi < im.shape[0] - 12: comov.append(im[yi - 12:yi + 13, xi - 12:xi + 13] / s)
    a = ax[r, n]; a.set_xticks([]); a.set_yticks([])
    if comov: a.imshow(np.nanmedian(comov, axis=0), origin='lower', cmap='gray_r', vmin=-1, vmax=6, interpolation='nearest'); a.set_title('co-moving median (2.7")', fontsize=7)
    ax[r, 0].set_ylabel(f'track {t}', fontsize=8)
plt.tight_layout(); plt.savefig(out, dpi=110); print(out)
