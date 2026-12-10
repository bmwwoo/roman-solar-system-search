"""Fetch image cutouts along tracks. usage: cutouts.py trackdets.parquet exptable.csv outdir nepoch tid [tid...]"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__)); import romanimg
from concurrent.futures import ThreadPoolExecutor
D = pd.read_parquet(sys.argv[1]); E = pd.read_csv(sys.argv[2]); out = sys.argv[3]; nep = int(sys.argv[4]); tids = [int(t) for t in sys.argv[5:]]
os.makedirs(out, exist_ok=True)
H = 110
jobs = {}
for tid in tids:
    d = D[D.tid == tid].sort_values('th'); det = int(d.det.mode()[0]); d = d[d.det == det]
    e = E[E.det == det].sort_values('mjd_mid').reset_index(drop=True)
    xc, yc = int(round(d.x_centroid.mean())), int(round(d.y_centroid.mean()))
    # linear model of pixel position vs time for predicted positions
    px = np.polyfit(d.th, d.x_centroid, 1); py = np.polyfit(d.th, d.y_centroid, 1)
    sel = np.unique(np.linspace(0, len(e) - 1, nep).round().astype(int))
    for i in sel:
        r = e.iloc[i]
        jobs.setdefault((r.root, int(r.exp), det, r.filt), []).append((tid, i, xc, yc, px, py, (r.mjd_mid - E.mjd_mid.min()) * 24))
def run(item):
    (root, exp, det, filt), lst = item
    data, dq = romanimg.read_cal(romanimg.calkey(root, exp, det, filt))
    res = []
    for tid, i, xc, yc, px, py, th in lst:
        y0, y1, x0, x1 = yc - H, yc + H + 1, xc - H, xc + H + 1
        cut = np.full((2 * H + 1, 2 * H + 1), np.nan, 'f4'); cq = np.zeros((2 * H + 1, 2 * H + 1), 'u4')
        sy = slice(max(y0, 0), min(y1, 4088)); sx = slice(max(x0, 0), min(x1, 4088))
        cut[sy.start - y0:sy.stop - y0, sx.start - x0:sx.stop - x0] = data[sy, sx]; cq[sy.start - y0:sy.stop - y0, sx.start - x0:sx.stop - x0] = dq[sy, sx]
        res.append((tid, i, cut, cq, np.polyval(px, th) - x0, np.polyval(py, th) - y0, th, filt))
    return res
with ThreadPoolExecutor(6) as ex: allres = [r for rs in ex.map(run, jobs.items()) for r in rs]
for tid in tids:
    rs = sorted([r for r in allres if r[0] == tid], key=lambda r: r[1])
    np.savez_compressed(f'{out}/cut_{tid}.npz', cut=np.array([r[2] for r in rs]), dq=np.array([r[3] for r in rs]), xp=np.array([r[4] for r in rs]),
                        yp=np.array([r[5] for r in rs]), th=np.array([r[6] for r in rs]), filt=np.array([r[7] for r in rs]), iexp=np.array([r[1] for r in rs]))
    print('saved', tid, len(rs))
