"""Raw-image cutout cubes (all 120 frames) around stack candidates on one detector, for independent verification.
usage: stack_cut.py det id1,id2,...   -> data/K/cut/<id>_cube.npz"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__)); import romanimg
from concurrent.futures import ThreadPoolExecutor
det = int(sys.argv[1]); ids = sys.argv[2].split(','); H = 40
T = pd.read_csv('results/K_stack_candidates.csv'); T = T[T.id.isin(ids) & (T.det == det)]
E = pd.read_csv('data/K/exptable.csv'); e = E[E.det == det].sort_values('mjd_mid').reset_index(drop=True)
def one(r):
    d, q = romanimg.read_cal(romanimg.calkey(r.root, int(r.exp), det, r.filt)); d = d.astype(np.float32); d[(q & 3) != 0] = np.nan; d -= np.nanmedian(d[::7, ::7]); out = []
    for c in T.itertuples():
        x, y = int(round(c.x)), int(round(c.y)); cut = np.full((2 * H + 1, 2 * H + 1), np.nan, np.float32)
        ya, yb, xa, xb = max(y - H, 0), min(y + H + 1, 4088), max(x - H, 0), min(x + H + 1, 4088); cut[ya - (y - H):yb - (y - H), xa - (x - H):xb - (x - H)] = d[ya:yb, xa:xb]; out.append(cut)
    return out
with ThreadPoolExecutor(4) as ex: res = list(ex.map(one, [r for r in e.itertuples()]))
os.makedirs('data/K/cut', exist_ok=True)
for k, c in enumerate(T.itertuples()):
    np.savez_compressed(f'data/K/cut/{c.id}_cube.npz', cube=np.stack([r[k] for r in res]), mjd=e.mjd_mid.values, filt=e.filt.values.astype(str), x0=int(round(c.x)), y0=int(round(c.y)), x=c.x, y=c.y, det=det)
print('CUTCUBEDONE', det, list(T.id))
