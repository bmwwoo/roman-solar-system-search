"""Image cutouts along a vetted candidate track in any field.  usage: cutgen.py group cid [maxn]  -> data/cut/<group>_<cid>.npz"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__)); import romanimg
from concurrent.futures import ThreadPoolExecutor
g, cid = sys.argv[1], int(sys.argv[2]); maxn = int(sys.argv[3]) if len(sys.argv) > 3 else 8; H = 20
SUF = os.environ.get('SUFFIX', ''); OUT = os.environ.get('CUTDIR', 'data/cut'); D = pd.read_parquet(f'data/trawl/{g}_vetdets{SUF}.parquet'); d = D[D.cid == cid].sort_values('th').reset_index(drop=True)
if len(d) > maxn: d = d.iloc[np.round(np.linspace(0, len(d) - 1, maxn)).astype(int)].reset_index(drop=True)
def one(r):
    im, dq = romanimg.read_cal(romanimg.calkey(r.root, int(r.exp), int(r.det), r.filt), want_dq=False)
    x, y = int(round(r.x_centroid)), int(round(r.y_centroid)); c = np.full((2 * H + 1, 2 * H + 1), np.nan, np.float32)
    ya, yb, xa, xb = max(y - H, 0), min(y + H + 1, 4088), max(x - H, 0), min(x + H + 1, 4088)
    c[ya - (y - H):yb - (y - H), xa - (x - H):xb - (x - H)] = im[ya:yb, xa:xb]; return c - np.nanmedian(im[::16, ::16])
with ThreadPoolExecutor(2) as ex: cuts = np.array(list(ex.map(one, [r for r in d.itertuples()])))
os.makedirs(OUT, exist_ok=True)
np.savez_compressed(f'{OUT}/{g}_{cid}.npz', cuts=cuts, th=d.th.values, filt=d.filt.values.astype(str), det=d.det.values, x=d.x_centroid.values, y=d.y_centroid.values, ra=d.ra_centroid.values, dec=d.dec_centroid.values, flux=d.psf_flux.values)
print('CUTDONE', g, cid, len(d))
