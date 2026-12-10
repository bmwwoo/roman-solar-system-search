"""Raw cutout cubes around arbitrary sky positions. usage: stack_cut2.py name:ra:dec[,name:ra:dec...]  -> data/K/cut/<name>_cube.npz (one detector per target)"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__)); import romanimg, mover
from concurrent.futures import ThreadPoolExecutor
RA0, DEC0 = 303.1226, -19.9260; H = 40; W = np.load('data/K/stack/wcsfit.npz'); E = pd.read_csv('data/K/exptable.csv'); tg = []
for s in sys.argv[1].split(','):
    nm, ra, dec = s.split(':'); xi, eta = mover.tanproj(np.array([float(ra)]), np.array([float(dec)]), RA0, DEC0)
    for d in range(1, 19):
        p = W[f'C_{d}_1_1'] @ np.array([xi[0], eta[0], 1])
        if 0 < p[0] < 4088 and 0 < p[1] < 4088:
            ty, tx = min(int(p[1] // 1022), 3), min(int(p[0] // 1022), 3); p = W[f'C_{d}_{ty}_{tx}'] @ np.array([xi[0], eta[0], 1]); tg.append((nm, d, p[0], p[1])); print('target', nm, 'det', d, 'pixel', p.round(1), flush=True)
for det in sorted(set(t[1] for t in tg)):
    T = [t for t in tg if t[1] == det]; e = E[E.det == det].sort_values('mjd_mid').reset_index(drop=True)
    def one(r):
        d, q = romanimg.read_cal(romanimg.calkey(r.root, int(r.exp), det, r.filt)); d = d.astype(np.float32); d[(q & 3) != 0] = np.nan; d -= np.nanmedian(d[::7, ::7]); out = []
        for nm, _, px, py in T:
            x, y = int(round(px)), int(round(py)); cut = np.full((2 * H + 1, 2 * H + 1), np.nan, np.float32)
            ya, yb, xa, xb = max(y - H, 0), min(y + H + 1, 4088), max(x - H, 0), min(x + H + 1, 4088); cut[ya - (y - H):yb - (y - H), xa - (x - H):xb - (x - H)] = d[ya:yb, xa:xb]; out.append(cut)
        return out
    with ThreadPoolExecutor(4) as ex: res = list(ex.map(one, [r for r in e.itertuples()]))
    for k, (nm, _, px, py) in enumerate(T):
        np.savez_compressed(f'data/K/cut/{nm}_cube.npz', cube=np.stack([r[k] for r in res]), mjd=e.mjd_mid.values, filt=e.filt.values.astype(str), x0=int(round(px)), y0=int(round(py)), x=px, y=py, det=det)
    print('CUTCUBEDONE', det, [t[0] for t in T], flush=True)
