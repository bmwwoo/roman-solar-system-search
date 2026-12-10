"""Moving-object search on per-exposure catalogs: static flagging, track linking, slow-bright-mover test."""
import numpy as np, pandas as pd, time
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

def tanproj(ra, dec, ra0, dec0):
    r, d, r0, d0 = map(np.radians, (ra, dec, ra0, dec0))
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(r - r0)
    return (np.degrees(np.cos(d) * np.sin(r - r0) / c) * 3600,
            np.degrees((np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(r - r0)) / c) * 3600)

def static_span(x, y, mjd, cell=0.15):
    """time span (days) of detections in the 3x3 cell neighbourhood of each detection"""
    ix = np.floor(x / cell).astype(np.int64); iy = np.floor(y / cell).astype(np.int64)
    key = (ix + 2**24) * 2**26 + (iy + 2**24)
    u, inv = np.unique(key, return_inverse=True)
    tmin = np.full(len(u), np.inf); tmax = np.full(len(u), -np.inf)
    np.minimum.at(tmin, inv, mjd); np.maximum.at(tmax, inv, mjd)
    nmin = np.full(len(x), np.inf); nmax = np.full(len(x), -np.inf)
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            k2 = key + dx * 2**26 + dy; j = np.searchsorted(u, k2); j[j >= len(u)] = 0; ok = u[j] == k2
            nmin[ok] = np.minimum(nmin[ok], tmin[j[ok]]); nmax[ok] = np.maximum(nmax[ok], tmax[j[ok]])
    return nmax - nmin

def link_tracks(x, y, th, eid, vmax=90.0, rmax=25.0, seed_tol=0.30, grow_tol=0.30, maxj=6, dt_pair_max=3.5, min_n=5, verbose=True, max_seeds=3_000_000):
    """x,y arcsec; th hours; eid integer exposure id (any labels). returns list of index arrays"""
    ue, ie = np.unique(eid, return_inverse=True)
    texp = np.array([th[ie == k].mean() for k in range(len(ue))]); order = np.argsort(texp)
    rank = np.empty(len(ue), int); rank[order] = np.arange(len(ue)); ie = rank[ie]; texp = texp[order]; NE = len(ue)
    idx = [np.flatnonzero(ie == k) for k in range(NE)]
    trees = [cKDTree(np.c_[x[i], y[i]]) for i in idx]
    seeds = []; tt = time.time(); ns = 0
    for k in range(NE):
        for k1 in range(k + 1, min(NE, k + maxj)):
            dt1 = texp[k1] - texp[k]
            if dt1 > dt_pair_max: break
            if dt1 < 1e-4: continue
            pr = trees[k].query_ball_tree(trees[k1], min(vmax * dt1, rmax))
            a = np.repeat(np.arange(len(pr)), [len(p) for p in pr])
            if not len(a): continue
            b = np.fromiter((q for p in pr for q in p), int, count=len(a))
            A, B = idx[k][a], idx[k1][b]
            vx = (x[B] - x[A]) / dt1; vy = (y[B] - y[A]) / dt1
            for k2 in range(k1 + 1, min(NE, k + maxj + 1)):
                dt2 = texp[k2] - texp[k]
                if dt2 - dt1 < 1e-4: continue
                tol = min(seed_tol * (1 + 0.5 * (dt2 / dt1 - 1)), 1.2)
                d, c = trees[k2].query(np.c_[x[A] + vx * dt2, y[A] + vy * dt2], distance_upper_bound=tol)
                ok = np.isfinite(d)
                if ok.any(): seeds.append(np.c_[A[ok], B[ok], idx[k2][c[ok]]]); ns += ok.sum()
        if ns > max_seeds: break
    if not seeds: return []
    seeds = np.unique(np.vstack(seeds), axis=0)
    if verbose: print('  seeds', len(seeds), 'sec', round(time.time() - tt), flush=True)
    tracks = {}; member_of = {}; tt = time.time()
    for s in seeds:
        if member_of.get(s[0], set()) & member_of.get(s[1], set()) & member_of.get(s[2], set()): continue
        mem = set(int(v) for v in s)
        for it in range(40):
            m = np.array(sorted(mem)); ti = th[m]; span = np.ptp(ti); tm = ti.mean()
            deg = 2 if (len(m) >= 8 and span > 3.0) else 1
            px = np.polyfit(ti - tm, x[m], deg); py = np.polyfit(ti - tm, y[m], deg)
            reach = max(0.6, 1.0 * span) if len(m) < 6 else max(1.0, 2.5 * span)
            lo, hi = ti.min() - reach, ti.max() + reach; new = set()
            for k in np.flatnonzero((texp >= lo) & (texp <= hi)):
                tk = texp[k] - tm
                d, c = trees[k].query([np.polyval(px, tk), np.polyval(py, tk)], distance_upper_bound=grow_tol)
                if np.isfinite(d): new.add(int(idx[k][c]))
            if len(new) < 3: break
            if new == mem: break
            mem = new
        if len(mem) >= min_n:
            fk = frozenset(mem)
            if fk not in tracks:
                tid = len(tracks); tracks[fk] = tid
                for v in mem: member_of.setdefault(v, set()).add(tid)
    if verbose: print('  raw tracks', len(tracks), 'sec', round(time.time() - tt), flush=True)
    tl = sorted(tracks.keys(), key=len, reverse=True); kept = []; owner = set()
    for fk in tl:
        if sum(1 for v in fk if v in owner) > 0.5 * len(fk): continue
        kept.append(np.array(sorted(fk))); owner.update(fk)
    return kept

def track_table(T, tracks, th):
    """T: DataFrame of detections (with xc,yc, columns); returns summary DataFrame"""
    rows = []
    x, y = T.xc.values, T.yc.values
    for tid, m in enumerate(tracks):
        ti = th[m]; tm = ti.mean(); deg = 2 if (len(m) >= 8 and np.ptp(ti) > 3) else 1
        px = np.polyfit(ti - tm, x[m], deg); py = np.polyfit(ti - tm, y[m], deg)
        rx = x[m] - np.polyval(px, ti - tm); ry = y[m] - np.polyval(py, ti - tm); d = T.iloc[m]
        sn = (d.aper04_flux / d.aper04_flux_err).values
        fl = d.psf_flux.values; fl = fl[np.isfinite(fl) & (fl > 0)]
        rows.append(dict(tid=tid, n=len(m), nexp=d.eid.nunique(), nvis=d.root.nunique(), span=np.ptp(ti), vx=px[-2], vy=py[-2], rate=np.hypot(px[-2], py[-2]),
                         pa=np.degrees(np.arctan2(px[-2], py[-2])) % 360, x0=px[-1], y0=py[-1], tmid=tm, rms=np.sqrt(np.mean(rx**2 + ry**2)),
                         med_sn=np.median(sn), mag_psf=31.4 - 2.5 * np.log10(np.median(fl)) if len(fl) else np.nan, mag_kron=np.nanmedian(d.kron_abmag) if d.kron_abmag.notna().any() else np.nan,
                         ell=np.median(d.ellipticity), ndet=d.det.nunique(), filts=','.join(sorted(set(d.filt))),
                         ra=np.median(d.ra_centroid), dec=np.median(d.dec_centroid), pixspan=max(np.ptp(d.x_centroid), np.ptp(d.y_centroid)) if d.det.nunique() == 1 else 9999.0,
                         flagfrac=np.mean(d.image_flags.values != 0)))
    return pd.DataFrame(rows)

def slow_bright(T, th, link=0.20, min_n=6, min_sn=12.0, min_span=0.75):
    """Linear-motion test on clusters of bright detections (vectorised). returns DataFrame of clusters with motion stats"""
    x, y = T.xc.values, T.yc.values
    with np.errstate(all='ignore'):
        sn = np.fmax(T.aper04_flux.values / T.aper04_flux_err.values, T.psf_flux.values / T.psf_flux_err.values)
    sel = np.flatnonzero((sn > 6) & np.isfinite(x) & np.isfinite(y))
    tree = cKDTree(np.c_[x[sel], y[sel]]); pr = tree.query_pairs(link, output_type='ndarray')
    n = len(sel); g = coo_matrix((np.ones(len(pr), np.int8), (pr[:, 0], pr[:, 1])), shape=(n, n))
    nc, lab = connected_components(g, directed=False)
    xs, ys, ts, ss = x[sel], y[sel], th[sel], sn[sel]
    w2 = 1.0 / np.maximum(0.015, 0.12 / ss)**2
    bc = lambda v: np.bincount(lab, weights=v, minlength=nc)
    N = np.bincount(lab, minlength=nc)
    tmin = np.full(nc, np.inf); tmax = np.full(nc, -np.inf); np.minimum.at(tmin, lab, ts); np.maximum.at(tmax, lab, ts)
    S = bc(w2); tm = bc(w2 * ts) / S; dt = ts - tm[lab]
    xm = bc(w2 * xs) / S; ym = bc(w2 * ys) / S; dx = xs - xm[lab]; dy = ys - ym[lab]
    Stt = bc(w2 * dt * dt); 
    with np.errstate(all='ignore'):
        vx = bc(w2 * dt * dx) / Stt; vy = bc(w2 * dt * dy) / Stt
        chi0 = bc(w2 * (dx * dx + dy * dy)); rx = dx - vx[lab] * dt; ry = dy - vy[lab] * dt
        chi1 = bc(w2 * (rx * rx + ry * ry)); rms = np.sqrt(bc(rx * rx + ry * ry) / N)
        sv = 1 / np.sqrt(Stt)
    D = pd.DataFrame(dict(lab=lab, sn=ss, ell=T.ellipticity.values[sel], ext=T.is_extended.values[sel].astype(float), psf=T.psf_flux.values[sel],
                          flag=(T.image_flags.values[sel] != 0).astype(float), ra=T.ra_centroid.values[sel], dec=T.dec_centroid.values[sel]))
    gb = D.groupby('lab'); med = gb[['sn', 'ell', 'psf', 'ra', 'dec']].median(); mean = gb[['ext', 'flag']].mean()
    D2 = pd.DataFrame(dict(lab=lab, root=T.root.values[sel], det=T.det.values[sel], filt=T.filt.values[sel])); nu = D2.groupby('lab').nunique()
    px_, py_ = T.x_centroid.values[sel], T.y_centroid.values[sel]
    pmin = np.full((2, nc), np.inf); pmax = np.full((2, nc), -np.inf)
    for k, v in enumerate((px_, py_)): np.minimum.at(pmin[k], lab, v); np.maximum.at(pmax[k], lab, v)
    pxspan = np.where(nu.det.values == 1, (pmax - pmin).max(axis=0)[nu.index.values], 9999.0)
    rate = np.hypot(vx, vy)
    R = pd.DataFrame(dict(n=N, span=tmax - tmin, vx=vx, vy=vy, rate=rate, pa=np.degrees(np.arctan2(vx, vy)) % 360, sig=rate / sv, disp=rate * (tmax - tmin),
                          chi0=chi0, chi1=chi1, dof=2 * N - 4, rms=rms, x0=xm, y0=ym, tmid=tm, med_sn=med.sn.values, mag_psf=31.4 - 2.5 * np.log10(np.clip(med.psf.values, 1e-3, None)),
                          ell=med.ell.values, ext=mean.ext.values, nvis=nu.root.values, ndet=nu.det.values, nfilt=nu.filt.values, pxspan=pxspan, ra=med.ra.values, dec=med.dec.values, flagfrac=mean.flag.values))
    R = R[(R.n >= min_n) & (R.span >= min_span) & (R.med_sn >= min_sn)].reset_index(drop=True)
    nexp = T.eid.nunique(); full = R[R.n >= 0.6 * nexp]
    R['dithered'] = bool(len(full) > 20 and np.median(full.pxspan) > 5)   # dithered data: a fixed-pixel cluster is a detector artifact
    return R

def selfcal(T, link=0.25, min_sn=15.0, niter=2, verbose=True):
    """Relative astrometric self-calibration: per (exposure, detector) affine correction of xc,yc onto the mean positions of bright static sources.
    Modifies T.xc, T.yc in place; returns per-chip rms of the applied shifts (arcsec)."""
    x = T.xc.values.copy(); y = T.yc.values.copy()
    with np.errstate(all='ignore'):
        sn = np.fmax(T.aper04_flux.values / T.aper04_flux_err.values, T.psf_flux.values / T.psf_flux_err.values)
    good = (sn > min_sn) & np.isfinite(x) & (T.ellipticity.values < 0.3)
    chip = (T.eid.values.astype(np.int64) * 32 + T.det.values.astype(np.int64)); uc, ci = np.unique(chip, return_inverse=True)
    nexp = T.eid.nunique(); shifts = []
    for it in range(niter):
        sel = np.flatnonzero(good)
        tree = cKDTree(np.c_[x[sel], y[sel]]); pr = tree.query_pairs(link, output_type='ndarray')
        g = coo_matrix((np.ones(len(pr), np.int8), (pr[:, 0], pr[:, 1])), shape=(len(sel), len(sel))); nc, lab = connected_components(g, directed=False)
        N = np.bincount(lab, minlength=nc); mx = np.bincount(lab, weights=x[sel], minlength=nc) / N; my = np.bincount(lab, weights=y[sel], minlength=nc) / N
        ok = N[lab] >= min(max(4, 0.3 * nexp), nexp)
        s2 = sel[ok]; dx = x[s2] - mx[lab[ok]]; dy = y[s2] - my[lab[ok]]
        order = np.argsort(ci[s2]); s2 = s2[order]; dx = dx[order]; dy = dy[order]; cc = ci[s2]
        b = np.r_[0, np.flatnonzero(np.diff(cc)) + 1, len(cc)]
        tot = 0
        for i in range(len(b) - 1):
            j = slice(b[i], b[i + 1]); c = cc[b[i]]; m = s2[j]
            allm = np.flatnonzero(ci == c) if False else None
            if b[i + 1] - b[i] < 30:
                ox, oy = (np.median(dx[j]), np.median(dy[j])) if b[i + 1] - b[i] >= 5 else (0.0, 0.0)
                A = None
            else:
                xm, ym = x[m].mean(), y[m].mean(); G = np.c_[np.ones(len(m)), (x[m] - xm) / 200.0, (y[m] - ym) / 200.0]
                keep = (abs(dx[j] - np.median(dx[j])) < 0.15) & (abs(dy[j] - np.median(dy[j])) < 0.15)
                cx, *_ = np.linalg.lstsq(G[keep], dx[j][keep], rcond=None); cy, *_ = np.linalg.lstsq(G[keep], dy[j][keep], rcond=None); A = (xm, ym, cx, cy)
            mem = np.flatnonzero(ci == c)
            if A is None: x[mem] -= ox; y[mem] -= oy; shifts.append(np.hypot(ox, oy))
            else:
                G2 = np.c_[np.ones(len(mem)), (x[mem] - A[0]) / 200.0, (y[mem] - A[1]) / 200.0]; sx = G2 @ A[2]; sy = G2 @ A[3]
                x[mem] -= sx; y[mem] -= sy; shifts.append(np.hypot(np.median(sx), np.median(sy)))
        if verbose: print(f'  selfcal iter {it}: chips {len(b) - 1} median |shift| {np.median(shifts[-(len(b) - 1):]) * 1000:.1f} mas, 95% {np.percentile(shifts[-(len(b) - 1):], 95) * 1000:.1f} mas', flush=True)
    T['xc'] = x; T['yc'] = y
    return shifts
