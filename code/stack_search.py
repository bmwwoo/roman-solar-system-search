"""Hierarchical shift-and-stack search over a velocity grid on the S/N cube of one detector.
usage: stack_search.py stackdir det [control]     (control=1 searches the mirrored, unphysical velocity grid to measure the false-alarm rate)
needs stackdir/Z_detNN.npy, meta_detNN.npz, vgrid.npz, wcsfit.npz ; writes stackdir/peaks_detNN[_ctl].csv"""
import sys, os, time, numpy as np, pandas as pd
from scipy import ndimage
sd = sys.argv[1]; det = int(sys.argv[2]); ctl = len(sys.argv) > 3 and sys.argv[3] == '1'
THR = 5.5; THR_SAVE = 6.3; NT = 4; NY = NX = 4088; CORE = NY // NT; P = 116; P2 = 10; CSTEP = 1.0
WT = {'f146': 1.0, 'f106': 0.62, 'f158': 0.61}
Z = np.load(f'{sd}/Z_det{det:02d}.npy', mmap_mode='r'); M = np.load(f'{sd}/meta_det{det:02d}.npz', allow_pickle=True)
G = np.load(f'{sd}/vgrid.npz'); W = np.load(f'{sd}/wcsfit.npz')
t = (M['mjd'] - float(G['tm'])) * 24; filt = M['filt']; n = len(t)
a = np.array([WT[f] for f in filt], np.float32); a /= np.sqrt((a**2).sum())
blocks = []
for f in pd.unique(filt):
    ii = np.flatnonzero(filt == f)
    for c in np.array_split(ii, max(1, round(len(ii) / 12))): blocks.append(c)
tb = np.array([t[b].mean() for b in blocks])
sgn = -1.0 if ctl else 1.0
vE, vN, aE, aN = sgn * G['vE'], sgn * G['vN'], sgn * G['aE'], sgn * G['aN']
t2m = np.mean(t**2)
rows = []; stamps = []; offs = []; ar = np.arange(n); T0 = time.time()
for ty in range(NT):
    for tx in range(NT):
        y0, x0 = ty * CORE, tx * CORE; pad = P + P2
        ya, yb, xa, xb = y0 - pad, y0 + CORE + pad, x0 - pad, x0 + CORE + pad
        Zt = np.zeros((n, CORE + 2 * pad, CORE + 2 * pad), np.float32)
        sy = slice(max(ya, 0), min(yb, NY)); sx = slice(max(xa, 0), min(xb, NX))
        Zt[:, sy.start - ya:sy.stop - ya, sx.start - xa:sx.stop - xa] = Z[:, sy, sx]
        np.clip(Zt, -7, 7, out=Zt); Zt *= a[:, None, None]
        J = W[f'J_{det}_{ty}_{tx}']           # 2x2: pixel (x,y) per arcsec (east,north)
        vx = J[0, 0] * vE + J[0, 1] * vN; vy = J[1, 0] * vE + J[1, 1] * vN; ax = J[0, 0] * aE + J[0, 1] * aN; ay = J[1, 0] * aE + J[1, 1] * aN
        ck = np.round(vx / CSTEP).astype(int) * 100000 + np.round(vy / CSTEP).astype(int)
        best = np.full((CORE, CORE), -9.0, np.float32); arg = np.zeros((CORE, CORE), np.int32); S = np.empty((CORE, CORE), np.float32); mask = np.empty((CORE, CORE), bool)
        HB = CORE + 2 * P; B = np.empty((len(blocks), HB, HB), np.float32)
        for key in np.unique(ck):
            mem = np.flatnonzero(ck == key); vcx, vcy = vx[mem].mean(), vy[mem].mean()
            for bi, b in enumerate(blocks):
                B[bi] = 0
                for i in b:
                    dx = int(round(vcx * (t[i] - tb[bi]))); dy = int(round(vcy * (t[i] - tb[bi])))
                    B[bi] += Zt[i, P2 + dy:P2 + dy + HB, P2 + dx:P2 + dx + HB]
            for k in mem:
                S[:] = 0
                for bi in range(len(blocks)):
                    dx = int(round(vx[k] * tb[bi] + 0.5 * ax[k] * (tb[bi]**2 - t2m))); dy = int(round(vy[k] * tb[bi] + 0.5 * ay[k] * (tb[bi]**2 - t2m)))
                    S += B[bi, P + dy:P + dy + CORE, P + dx:P + dx + CORE]
                np.greater(S, best, out=mask); np.copyto(best, S, where=mask); arg[mask] = k
        # peaks
        mx = ndimage.maximum_filter(best, 9); pk = np.argwhere((best == mx) & (best >= THR))
        for py, px in pk:
            k = arg[py, px]; sn0 = best[py, px]; bv = (vx[k], vy[k], py, px); bs = -9
            if sn0 >= THR_SAVE:      # local refinement of velocity (sub-grid) and position
                fs = float(G['step']) * abs(J[0, 0]) * 0.5
                for ddx in np.arange(-3, 4) * fs:
                    for ddy in np.arange(-3, 4) * fs:
                        dxs = np.round((vx[k] + ddx) * t + 0.5 * ax[k] * (t**2 - t2m)).astype(int); dys = np.round((vy[k] + ddy) * t + 0.5 * ay[k] * (t**2 - t2m)).astype(int)
                        for oy in (-1, 0, 1):
                            for ox in (-1, 0, 1):
                                v = Zt[ar, pad + py + oy + dys, pad + px + ox + dxs].sum()
                                if v > bs: bs = v; bv = (vx[k] + ddx, vy[k] + ddy, py + oy, px + ox)
            rvx, rvy, ry, rx = bv
            dxs = np.round(rvx * t + 0.5 * ax[k] * (t**2 - t2m)).astype(int); dys = np.round(rvy * t + 0.5 * ay[k] * (t**2 - t2m)).astype(int)
            z = Zt[ar, pad + ry + dys, pad + rx + dxs]          # weighted per-frame values
            Ji = np.linalg.inv(J); rvE, rvN = Ji @ np.array([rvx, rvy])
            r = dict(det=det, tile=ty * NT + tx, y=y0 + ry, x=x0 + rx, snr=z.sum(), snr0=sn0, k=k, vE=sgn * vE[k], vN=sgn * vN[k], rvE=rvE, rvN=rvN, vx=rvx, vy=rvy, ax=ax[k], ay=ay[k], D=G['D'][k], zmax=(z / a).max(), nz=(z != 0).sum())
            for f in WT:
                m = filt == f; r['sn_' + f] = z[m].sum() / np.sqrt((a[m]**2).sum())
            h = t < np.median(t[z != 0]) if (z != 0).any() else t < 0
            r['sn_h1'] = z[h].sum() / np.sqrt((a[h]**2).sum()); r['sn_h2'] = z[~h].sum() / np.sqrt((a[~h]**2).sum())
            if sn0 >= THR_SAVE and not ctl:
                r['sid'] = len(stamps); H = 4
                stp = np.zeros((n, 2 * H + 1, 2 * H + 1), np.float16)      # unclipped S/N stamps straight from the cube
                for i in range(n):
                    yc_, xc_ = y0 + ry + dys[i], x0 + rx + dxs[i]; ya_, yb_, xa_, xb_ = max(yc_ - H, 0), min(yc_ + H + 1, NY), max(xc_ - H, 0), min(xc_ + H + 1, NX)
                    if ya_ < yb_ and xa_ < xb_: stp[i, ya_ - (yc_ - H):yb_ - (yc_ - H), xa_ - (xc_ - H):xb_ - (xc_ - H)] = Z[i, ya_:yb_, xa_:xb_]
                stamps.append(stp)
                offs.append(np.c_[dxs, dys])
            rows.append(r)
        print(f'det {det} tile {ty},{tx} peaks>{THR}: {len(pk)}  max {best.max():.1f}  best-map std {best.std():.2f} med {np.median(best):.2f}  {time.time() - T0:.0f}s', flush=True)
R = pd.DataFrame(rows); R.to_csv(f'{sd}/peaks_det{det:02d}{"_ctl" if ctl else ""}.csv', index=False)
if stamps: np.savez_compressed(f'{sd}/stamps_det{det:02d}.npz', stamps=np.array(stamps), offs=np.array(offs), t=t, filt=filt, mjd=M['mjd'], a=a, zstd=M['zstd'])
print('SEARCHDONE', det, len(R), flush=True)
