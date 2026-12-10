"""Verify wide-area fast-mover candidates: find their three detections in the per-exposure catalogues and cut image stamps.
usage: hl_cut.py ID[,ID...]  -> data/hlwas/cut_<ID>.npz + figs/hlwas_fast_<ID>.png"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__)); import catfetch, romanimg
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
B = pd.read_csv('results/hlwas_fast_candidates.csv'); B = B[B.id.isin(sys.argv[1].split(','))]
for root, g in B.groupby('root'):
    keys = [l.split('\t')[0] for l in open('lists/L4/1086.tsv') if l.split('/')[-1].split('_')[0] == root]; T, M = catfetch.fetch_group(keys, 16)
    T = T[np.isfinite(T.ra_centroid)]; cd = np.cos(np.radians(g.dec.mean()))
    for r in g.itertuples():
        dt = (T.mjd.values - r.mjd) * 24; sep = np.hypot((T.ra_centroid.values - (r.ra + r.vx * dt / 3600 / cd)) * cd, T.dec_centroid.values - (r.dec + r.vy * dt / 3600)) * 3600
        d = T[sep < 1.0].assign(sep=sep[sep < 1.0]).sort_values('mjd'); print(r.id, 'detections within 1" of the track:', len(d))
        print(d[['root', 'exp', 'det', 'filt', 'mjd', 'x_centroid', 'y_centroid', 'ra_centroid', 'dec_centroid', 'sep', 'psf_flux', 'kron_abmag', 'ellipticity', 'image_flags']].round(5).to_string())
        cuts = []; H = 30
        for q in d.itertuples():
            im, _ = romanimg.read_cal(romanimg.calkey(q.root, int(q.exp), int(q.det), q.filt), want_dq=False); x, y = int(round(q.x_centroid)), int(round(q.y_centroid)); c = np.full((2 * H + 1, 2 * H + 1), np.nan, np.float32)
            ya, yb, xa, xb = max(y - H, 0), min(y + H + 1, 4088), max(x - H, 0), min(x + H + 1, 4088); c[ya - (y - H):yb - (y - H), xa - (x - H):xb - (x - H)] = im[ya:yb, xa:xb]; cuts.append(c - np.nanmedian(im[::16, ::16]))
        if not cuts: continue
        np.savez_compressed(f'data/hlwas/cut_{r.id}.npz', cuts=np.array(cuts), mjd=d.mjd.values, det=d.det.values, x=d.x_centroid.values, y=d.y_centroid.values, ra=d.ra_centroid.values, dec=d.dec_centroid.values)
        fig, ax = plt.subplots(1, len(cuts), figsize=(3 * len(cuts), 3.2), squeeze=False)
        for a, c, q in zip(ax[0], cuts, d.itertuples()):
            s = 1.4826 * np.nanmedian(abs(c - np.nanmedian(c))); a.imshow(c, origin='lower', cmap='gray_r', vmin=-2 * s, vmax=12 * s, interpolation='nearest'); a.set_title(f'exp {q.exp} det {q.det}  +{(q.mjd - d.mjd.min()) * 1440:.1f} min', fontsize=8); a.set_xticks([]); a.set_yticks([])
        plt.suptitle(f'{r.id}  RA {r.ra:.4f} Dec {r.dec:.4f}  {r.rate:.1f}"/hr  F106 AB {r.mag:.1f}', fontsize=9); plt.tight_layout(); plt.savefig(f'figs/hlwas_fast_{r.id}.png', dpi=110)
