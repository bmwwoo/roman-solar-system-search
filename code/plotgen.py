"""Montage of image cutouts for vetted candidates in other fields. usage: plotgen.py out.png"""
import glob, sys, os, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fs = sorted(glob.glob(os.environ.get('CUTDIR', 'data/cut') + '/*.npz')); V = pd.read_csv(os.environ.get('VETCSV', 'data/trawl/all_vet.csv'))
n = len(fs); fig, ax = plt.subplots(n, 6, figsize=(10.5, 1.8 * n), squeeze=False)
for i, f in enumerate(fs):
    z = np.load(f, allow_pickle=True); name = os.path.basename(f)[:-4]; g, cid = name.rsplit('_', 1)
    r = V[(V.group == g) & (V.cid == int(cid))]; lab = ''
    if len(r):
        r = r.iloc[0]; k = r.known if isinstance(r.known, str) and r.known else 'uncatalogued'
        lab = f"{g} #{cid}  {k}  m={r.mag_psf:.1f}  {r.rate:.2f}\"/hr PA {r.pa:.0f}  r~{r.far_pro_r:.0f} AU"
    for j in range(6):
        a = ax[i, j]; a.set_xticks([]); a.set_yticks([])
        if j < len(z['cuts']):
            c = z['cuts'][j]; s = 1.4826 * np.nanmedian(abs(c - np.nanmedian(c))); a.imshow(c, origin='lower', cmap='gray_r', vmin=-2 * s, vmax=8 * s, interpolation='nearest')
            a.set_title(f"{z['filt'][j]}  t={z['th'][j]:.2f} h", fontsize=7, pad=2)
            a.plot([20], [20], marker='o', ms=14, mfc='none', mec='tab:red', mew=0.6)
        else: a.axis('off')
    ax[i, 0].set_ylabel(lab, fontsize=6.5, rotation=0, ha='left', va='bottom', labelpad=0); ax[i, 0].yaxis.set_label_coords(0.0, 1.16)
plt.subplots_adjust(hspace=0.55, wspace=0.05, left=0.01, right=0.99, top=0.97, bottom=0.01)
plt.savefig(sys.argv[1], dpi=110); print('saved', sys.argv[1], n)
