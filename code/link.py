"""Link transient detections into moving-object tracks (seed triplets + iterative growth).
usage: link.py transients.parquet out_prefix"""
import sys, numpy as np, pandas as pd, time
from scipy.spatial import cKDTree
VMAX = 90.0       # arcsec/hr
SEED_TOL = 0.30   # arcsec
GROW_TOL = 0.30
MAXJ = 6
T = pd.read_parquet(sys.argv[1]); pre = sys.argv[2]
RA0, DEC0 = 303.1226, -19.9260
def tan(ra, dec):
    r, d, r0, d0 = map(np.radians, (ra, dec, RA0, DEC0))
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(r - r0)
    return (np.degrees(np.cos(d) * np.sin(r - r0) / c) * 3600,
            np.degrees((np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(r - r0)) / c) * 3600)
x, y = tan(T.ra_centroid.values, T.dec_centroid.values)
T['xc'] = x; T['yc'] = y
t0 = T.mjd.min(); th = (T.mjd.values - t0) * 24.0
ie = T.iexp.values.astype(int); NE = ie.max() + 1
texp = np.array([th[ie == k].mean() if (ie == k).any() else np.nan for k in range(NE)])
idx = [np.flatnonzero(ie == k) for k in range(NE)]
trees = [cKDTree(np.c_[x[i], y[i]]) if len(i) else None for i in idx]
# ---- seeds
seeds = []
tt = time.time()
for k in range(NE):
    for j1 in range(1, MAXJ):
        k1 = k + j1
        if k1 >= NE: break
        dt1 = texp[k1] - texp[k]
        if dt1 > 1.0: break
        pairs = trees[k].query_ball_tree(trees[k1], VMAX * dt1)
        a = np.repeat(np.arange(len(pairs)), [len(p) for p in pairs]); b = np.fromiter((q for p in pairs for q in p), int)
        if not len(a): continue
        A, B = idx[k][a], idx[k1][b]
        vx = (x[B] - x[A]) / dt1; vy = (y[B] - y[A]) / dt1
        for j2 in range(j1 + 1, MAXJ + 1):
            k2 = k + j2
            if k2 >= NE: break
            dt2 = texp[k2] - texp[k]
            if dt2 > 1.5: break
            d, c = trees[k2].query(np.c_[x[A] + vx * dt2, y[A] + vy * dt2], distance_upper_bound=SEED_TOL * (1 + 0.5 * (dt2 / dt1 - 1)))
            ok = np.isfinite(d)
            if ok.any(): seeds.append(np.c_[A[ok], B[ok], idx[k2][c[ok]]])
seeds = np.unique(np.vstack(seeds), axis=0)
print('seeds', len(seeds), 'sec', round(time.time() - tt), flush=True)
# ---- growth
def fit(ti, xi, yi, deg):
    px = np.polyfit(ti, xi, deg); py = np.polyfit(ti, yi, deg); return px, py
tracks = {}; used_seed = set()
member_of = {}   # detection -> track ids (to skip seeds already fully inside a track)
tt = time.time()
for s in seeds:
    key = tuple(s)
    # skip if all three already in one existing track
    common = member_of.get(s[0], set()) & member_of.get(s[1], set()) & member_of.get(s[2], set())
    if common: continue
    mem = set(int(v) for v in s)
    for it in range(40):
        m = np.array(sorted(mem)); ti = th[m]
        span = ti.max() - ti.min()
        deg = 2 if (len(m) >= 8 and span > 3.0) else 1
        px, py = fit(ti - ti.mean(), x[m], y[m], deg)
        # extension window grows with current span
        reach = max(0.6, 1.0 * span) if len(m) < 6 else max(1.0, 2.5 * span)
        lo, hi = ti.min() - reach, ti.max() + reach
        new = set()
        for k in np.flatnonzero((texp >= lo) & (texp <= hi)):
            if trees[k] is None: continue
            tk = texp[k] - ti.mean()
            d, c = trees[k].query([np.polyval(px, tk), np.polyval(py, tk)], distance_upper_bound=GROW_TOL)
            if np.isfinite(d): new.add(int(idx[k][c]))
        if new <= mem and (lo <= texp[0] and hi >= texp[-1] or it > 2 and new == mem): mem = new if len(new) >= 3 else mem; break
        if new == mem: break
        mem = new if len(new) >= 3 else mem
        if len(new) < 3: break
    if len(mem) >= 5:
        fk = frozenset(mem)
        if fk not in tracks:
            tid = len(tracks); tracks[fk] = tid
            for v in mem: member_of.setdefault(v, set()).add(tid)
print('raw tracks', len(tracks), 'sec', round(time.time() - tt), flush=True)
# ---- dedupe: keep largest, drop tracks sharing >50% with a kept one
tl = sorted(tracks.keys(), key=len, reverse=True); kept = []; owner = {}
for fk in tl:
    sh = sum(1 for v in fk if v in owner)
    if sh > 0.5 * len(fk): continue
    kept.append(fk)
    for v in fk: owner.setdefault(v, len(kept) - 1)
rows = []; det_rows = []
for tid, fk in enumerate(kept):
    m = np.array(sorted(fk)); ti = th[m]; tm = ti.mean()
    deg = 2 if (len(m) >= 8 and np.ptp(ti) > 3) else 1
    px, py = fit(ti - tm, x[m], y[m], deg)
    rx = x[m] - np.polyval(px, ti - tm); ry = y[m] - np.polyval(py, ti - tm)
    d = T.iloc[m]
    sn = (d.aper04_flux / d.aper04_flux_err).values
    rows.append(dict(tid=tid, n=len(m), nexp=len(set(ie[m])), t_first=ti.min(), t_last=ti.max(), span=np.ptp(ti),
                     vx=px[-2], vy=py[-2], rate=np.hypot(px[-2], py[-2]), pa=np.degrees(np.arctan2(px[-2], py[-2])) % 360,
                     x0=px[-1], y0=py[-1], tmid=tm, rms=np.sqrt(np.mean(rx**2 + ry**2)), med_sn=np.median(sn),
                     med_mag=np.nanmedian(d.kron_abmag), med_ell=np.median(d.ellipticity), med_semimaj=np.median(d.semimajor),
                     ndet=d.det.nunique(), filts=''.join(sorted(set(f[-3:] + ' ' for f in d.filt))),
                     ra=d.ra_centroid.iloc[len(m)//2], dec=d.dec_centroid.iloc[len(m)//2]))
    dd = d.copy(); dd['tid'] = tid; dd['th'] = ti; dd['rx'] = rx; dd['ry'] = ry; det_rows.append(dd)
R = pd.DataFrame(rows); R.to_csv(pre + '_tracks.csv', index=False)
pd.concat(det_rows, ignore_index=True).to_parquet(pre + '_trackdets.parquet', index=False)
print('kept tracks', len(R))
pd.set_option('display.width', 250); pd.set_option('display.max_rows', 500)
print(R.sort_values('n', ascending=False).head(60).round(3).to_string())
print(R.n.describe()); print(np.histogram(R.rate, bins=[0, 0.3, 1, 2, 4, 8, 15, 25, 40, 60, 90])[0])
