"""Montage of shift-and-stack detections: co-added S/N stamps (all, per filter, first/second half). usage: stack_plot.py out_prefix"""
import sys, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sd = 'data/K/stack'; T = pd.read_csv('results/K_stack_candidates.csv'); C = pd.read_csv(f'{sd}/cands.csv')
per = 30; cache = {}
for p0 in range(0, len(T), per):
    tt = T.iloc[p0:p0 + per]; fig, ax = plt.subplots(len(tt), 6, figsize=(7.2, 1.22 * len(tt)), squeeze=False)
    for i, r in enumerate(tt.itertuples()):
        if r.det not in cache: cache[r.det] = np.load(f'{sd}/stamps_det{r.det:02d}.npz', allow_pickle=True)
        S = cache[r.det]; s = np.clip(S['stamps'][int(r.sid)].astype(np.float32), -7, 7); a = S['a']; f = S['filt'].astype(str); t = S['t']; h = t < np.median(t)
        sel = [np.ones(len(a), bool), f == 'f146', f == 'f106', f == 'f158', h, ~h]; lab = ['all 120', 'F146', 'F106', 'F158', '1st half', '2nd half']
        for j, m in enumerate(sel):
            im = (s[m] * a[m, None, None]).sum(axis=0) / np.sqrt((a[m]**2).sum()); A = ax[i, j]
            A.imshow(im, origin='lower', cmap='gray_r', vmin=-2.5, vmax=max(6, 0.8 * im.max()), interpolation='nearest'); A.set_xticks([]); A.set_yticks([])
            A.text(0.04, 0.96, f'{lab[j]}  {im[3:6, 3:6].max():.1f}', transform=A.transAxes, fontsize=5.5, va='top', color='tab:red')
        known = r.cat if isinstance(r.cat, str) and r.cat else 'new'
        ax[i, 0].set_ylabel(f'{r.id} ({r.grade})\n{known}\nS/N {r.snr:.1f}', fontsize=6, rotation=0, ha='right', va='center', labelpad=4)
    plt.subplots_adjust(hspace=0.06, wspace=0.04, left=0.11, right=0.995, top=0.995, bottom=0.005)
    out = f'{sys.argv[1]}_{p0 // per + 1}.png'; plt.savefig(out, dpi=120); plt.close(); print('saved', out)
