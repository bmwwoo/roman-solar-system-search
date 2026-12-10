"""Vet trawl candidates of one group: known-object match (JPL SB_IDENT from Roman's position), astrometry re-extraction, circular-orbit fit.
usage: vet.py groupname [trawldir]"""
import sys, os, re, json, time, urllib.request, urllib.parse, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__)); import catfetch, mover, orbfit
from scipy.spatial import cKDTree
from concurrent.futures import ThreadPoolExecutor
from astropy.time import Time
from astropy.coordinates import get_body_barycentric_posvel, Angle
import astropy.units as u
name = sys.argv[1]; td = sys.argv[2] if len(sys.argv) > 2 else 'data/trawl'
AU = 1.495978707e8
MAGLIM = float(os.environ.get('MAGLIM', 24.8)); RATEMAX = float(os.environ.get('RATEMAX', 8.0)); SUF = os.environ.get('SUFFIX', '')
M = pd.read_csv(f'{td}/{name}_exp.csv')
# ---------- detections
cache = f'{td}/{name}_dets.parquet'
if os.path.exists(cache): T = pd.read_parquet(cache)
else: T, _ = catfetch.fetch_group(list(M.key), 16)
T = T[np.isfinite(T.ra_centroid) & np.isfinite(T.dec_centroid)].reset_index(drop=True)
ra0, dec0 = np.nanmedian(M.tra), np.nanmedian(M.tdec); t0 = M.mjd_start.min()
T['xc'], T['yc'] = mover.tanproj(T.ra_centroid.values, T.dec_centroid.values, ra0, dec0); th = (T.mjd.values - t0) * 24
T['eid'] = pd.factorize(T.root + '_' + T.exp.astype(str))[0]
mover.selfcal(T)
# ---------- candidates
cands = []
f = f'{td}/{name}_tracks.csv'
if os.path.exists(f):
    R = pd.read_csv(f); q = R[(R.rate * R.span > 0.8) & (R.rms < 0.05) & (R.nexp >= 6) & (R.ell < 0.35) & (R.pixspan > 3) & (R.mag_psf < MAGLIM) & (R.rate < RATEMAX)]
    cands += [dict(src='A', x0=r.x0, y0=r.y0, vx=r.vx, vy=r.vy, tmid=r.tmid, n0=r.n) for r in q.itertuples()]
SB = mover.slow_bright(T, th); SB.to_csv(f'{td}/{name}_slowbright_sc.csv', index=False)   # recomputed after self-calibration
if len(SB):
    q = SB[(SB.disp > 0.10) & (SB.sig > 8) & (SB.ell < 0.3) & (SB.ext < 0.5) & (SB.chi1 < 6 * SB.dof + 40) & (SB.chi0 - SB.chi1 > 60) & ((SB.pxspan > 3) | ~SB.dithered) & (SB.mag_psf < MAGLIM)]
    if len(q) > 400: print('  WARNING many slow-bright cands', len(q), '-> keeping 400 most significant'); q = q.sort_values('sig', ascending=False).head(400)
    cands += [dict(src='B', x0=r.x0, y0=r.y0, vx=r.vx, vy=r.vy, tmid=r.tmid, n0=r.n) for r in q.itertuples()]
C = pd.DataFrame(cands)
if not len(C): print(name, 'no candidates'); pd.DataFrame().to_csv(f'{td}/{name}_vet{SUF}.csv'); print('VETDONE', name); sys.exit()
tq = (th.min() + th.max()) / 2
C['xq'] = C.x0 + C.vx * (tq - C.tmid); C['yq'] = C.y0 + C.vy * (tq - C.tmid)
C = C.sort_values('n0', ascending=False).reset_index(drop=True); keep = np.ones(len(C), bool)
for i in range(len(C)):
    if not keep[i]: continue
    d = np.hypot(C.xq - C.xq[i], C.yq - C.yq[i]); dv = np.hypot(C.vx - C.vx[i], C.vy - C.vy[i])
    keep[(d < 1.5) & (dv < 0.4) & (np.arange(len(C)) > i)] = False
C = C[keep].reset_index(drop=True)
# ---------- Roman ephemeris from wcs headers
exps = M.drop_duplicates(['root', 'exp'])
def eph_one(r):
    key = f"roman/public/{int(r.root[1:6])}/L2/{r.root}_{int(r.exp):04d}_wfi{int(r.det):02d}_{r.filt}_wcs.asdf"
    for a in range(5):
        try:
            req = urllib.request.Request('https://stpubdata.s3.amazonaws.com/' + key, headers={'Range': 'bytes=0-30000'})
            y = urllib.request.urlopen(req, timeout=60).read().decode('latin1')
            g = lambda k: float(re.search(k + r': ([-\d.eE+]+)', y).group(1))
            return dict(mjd=g('time'), ox=g('spatial_x'), oy=g('spatial_y'), oz=g('spatial_z'), ovx=g('velocity_x'), ovy=g('velocity_y'), ovz=g('velocity_z'))
        except Exception as e: err = e; time.sleep(1 + 2 * a)
    print('eph fail', key, err); return None
with ThreadPoolExecutor(12) as ex: eph = pd.DataFrame([e for e in ex.map(eph_one, [r for r in exps.itertuples()]) if e])
eph.to_csv(f'{td}/{name}_eph.csv', index=False)
# ---------- known objects
mjd_q = t0 + tq / 24; e = eph.iloc[np.argmin(abs(eph.mjd - mjd_q))]
tt = Time(e.mjd, format='mjd', scale='utc'); sp, sv = get_body_barycentric_posvel('sun', tt)
p = np.array([e.ox, e.oy, e.oz]) / AU - sp.xyz.to_value(u.au); v = np.array([e.ovx, e.ovy, e.ovz]) * 86400 / AU - sv.xyz.to_value(u.au / u.d)
def fmt(a, h):
    s = Angle(a, u.deg).to_string(unit=u.hourangle if h else u.deg, sep='-', precision=2, pad=True); return s.replace('-', 'M', 1) if s.startswith('-') else s
ext = max(np.ptp(T.xc), np.ptp(T.yc)) / 3600 / 2 + 0.05
K = pd.DataFrame()
for kind in ('a', 'c'):
    qd = {'xobs-hel': ','.join(f'{x:.12f}' for x in list(p) + list(v)), 'obs-time': f'{tt.utc.jd:.6f}', 'fov-ra-center': fmt(ra0, True), 'fov-dec-center': fmt(dec0, False),
          'fov-ra-hwidth': round(ext / np.cos(np.radians(dec0)), 3), 'fov-dec-hwidth': round(ext, 3), 'two-pass': 'true', 'mag-required': 'false', 'sb-kind': kind}
    for a in range(4):
        try: js = json.load(urllib.request.urlopen('https://ssd-api.jpl.nasa.gov/sb_ident.api?' + urllib.parse.urlencode(qd), timeout=900)); break
        except Exception as ex_: js = {}; time.sleep(5)
    rows = js.get('data_second_pass') or []
    if rows:
        k = pd.DataFrame(rows, columns=['name', 'ra', 'dec', 'dra', 'ddec', 'dnorm', 'V', 'rra', 'rdec'])
        k['ra_deg'] = Angle(list(k.ra), u.hourangle).deg; k['dec_deg'] = Angle([s.replace("'", 'm').replace('"', 's').replace(' ', 'd', 1) for s in k.dec], u.deg).deg
        for c in ('V', 'rra', 'rdec'): k[c] = pd.to_numeric(k[c], errors='coerce')
        K = pd.concat([K, k[['name', 'ra_deg', 'dec_deg', 'V', 'rra', 'rdec']]])
if len(K):
    K['x'], K['y'] = mover.tanproj(K.ra_deg.values, K.dec_deg.values, ra0, dec0); K.to_csv(f'{td}/{name}_known.csv', index=False)
    tk = (e.mjd - t0) * 24
    C['known'] = ''; C['known_sep'] = np.nan; C['known_V'] = np.nan
    for i, c in C.iterrows():
        d = np.hypot(c.x0 + c.vx * (tk - c.tmid) - K.x.values, c.y0 + c.vy * (tk - c.tmid) - K.y.values); dv = np.hypot(c.vx - K.rra.values, c.vy - K.rdec.values)
        ok = np.flatnonzero((d < 20) & (dv < 0.6 + 0.05 * np.hypot(c.vx, c.vy)))
        if len(ok): j = ok[np.argmin(d[ok])]; C.loc[i, ['known', 'known_sep', 'known_V']] = [K.name.values[j], d[j], K.V.values[j]]
else: C['known'] = ''; C['known_sep'] = np.nan; C['known_V'] = np.nan
print(name, 'candidates', len(C), 'known objs in field', len(K), 'matched', (C.known != '').sum(), flush=True)
# ---------- astrometry re-extraction + orbit fit
ue = np.unique(T.eid.values); texp = np.array([th[T.eid.values == k].mean() for k in ue]); idx = [np.flatnonzero(T.eid.values == k) for k in ue]
trees = [cKDTree(np.c_[T.xc.values[i], T.yc.values[i]]) for i in idx]
span_all = mover.static_span(T.xc.values, T.yc.values, T.mjd.values)
rows = []; alld = []
# ---- artifact tests: detector-fixed sources (hot pixels) and persistence of bright stars from the preceding exposure
eorder = np.argsort(texp); prev_eid = {ue[eorder[i]]: ue[eorder[i - 1]] for i in range(1, len(ue))}
gidx = T.groupby(['eid', 'det']).indices; Xp, Yp, DETv, EIDv = T.x_centroid.values, T.y_centroid.values, T.det.values, T.eid.values
with np.errstate(all='ignore'): FL = np.fmax(T.psf_flux.values, T.aper04_flux.values)
def artifact(m, px, py, tm):
    m = np.asarray(m); n = len(m); pers = 0; fix = 0
    for i in m:
        pe = prev_eid.get(EIDv[i]); j = gidx.get((pe, DETv[i])) if pe is not None else None
        if j is not None and len(j):
            dd = np.hypot(Xp[j] - Xp[i], Yp[j] - Yp[i]); k = dd < 2.5
            if k.any() and np.nanmax(FL[j][k]) > 20 * max(FL[i], 1e-3): pers += 1
        o = m[(DETv[m] == DETv[i]) & (abs(th[m] - th[i]) > 0.2)]
        if len(o):
            sky = np.hypot(np.polyval(px, th[o] - tm) - np.polyval(px, th[i] - tm), np.polyval(py, th[o] - tm) - np.polyval(py, th[i] - tm)) / 0.11
            if ((np.hypot(Xp[o] - Xp[i], Yp[o] - Yp[i]) < 0.5) & (sky > 1.0)).any(): fix += 1
    return pers / n, fix / n
for ci, c in C.iterrows():
    px, py = np.array([c.vx, c.x0]), np.array([c.vy, c.y0]); tm = c.tmid; mem = []
    for it in range(4):
        mem = []
        for k in range(len(ue)):
            d, j = trees[k].query([np.polyval(px, texp[k] - tm), np.polyval(py, texp[k] - tm)], distance_upper_bound=0.30 if it else 0.40)
            if np.isfinite(d): mem.append(idx[k][j])
        if len(mem) < 4: break
        m = np.array(mem); deg = 2 if (len(m) >= 8 and np.ptp(th[m]) > 3) else 1
        tm = th[m].mean(); px = np.polyfit(th[m] - tm, T.xc.values[m], deg); py = np.polyfit(th[m] - tm, T.yc.values[m], deg)
    if len(mem) < 5: continue
    m = np.array(mem); d = T.iloc[m]
    with np.errstate(all='ignore'): sn = np.fmax(np.fmax(d.aper04_flux / d.aper04_flux_err, d.psf_flux / d.psf_flux_err).fillna(3), 3).values
    sig = np.maximum(0.015, 0.15 / sn)
    rx = T.xc.values[m] - np.polyval(px, th[m] - tm); ry = T.yc.values[m] - np.polyval(py, th[m] - tm)
    out = dict(group=name, cid=ci, src=c.src, known=c.known, known_sep=c.known_sep, known_V=c.known_V, n=len(m), nvis=d.root.nunique(), nfilt=d.filt.nunique(), span_h=np.ptp(th[m]),
               mjd=t0 + tm / 24, ra=np.polyval(np.polyfit(th[m] - tm, d.ra_centroid, 1), 0), dec=np.polyval(np.polyfit(th[m] - tm, d.dec_centroid, 1), 0),
               vx=px[-2], vy=py[-2], rate=np.hypot(px[-2], py[-2]), pa=np.degrees(np.arctan2(px[-2], py[-2])) % 360, rms=np.sqrt(np.mean(rx**2 + ry**2)),
               med_sn=np.median(sn), mag_psf=31.4 - 2.5 * np.log10(max(np.nanmedian(d.psf_flux), 1e-3)), mag_kron=np.nanmedian(d.kron_abmag), ell=np.median(d.ellipticity),
               static_frac=np.mean(span_all[m] > 1.0 / 24), flagfrac=np.mean(d.image_flags.values != 0), dets=d.det.nunique())
    out['persfrac'], out['fixfrac'] = artifact(m, px, py, tm)
    if max(out['persfrac'], out['fixfrac']) > 0.5: rows.append(out); continue
    for fl, g in d.groupby('filt'):
        ff = g.psf_flux.values; ff = ff[np.isfinite(ff) & (ff > 0)]
        if len(ff): out['m_' + fl] = 31.4 - 2.5 * np.log10(np.median(ff))
    try:
        f = orbfit.circfit(d.mjd.values, d.ra_centroid.values, d.dec_centroid.values, sig, eph)
        out.update(chi2_lin=f['chi2_lin'], chi2_quad=f['chi2_quad'], nsol=len(f['sols']))
        for tag in ('best', 'near', 'far_pro', 'far'):
            s = f[tag]
            if s: out.update({f'{tag}_r': s['r'], f'{tag}_inc': s['inc'], f'{tag}_chi2': s['chi2'], f'{tag}_delta': s['delta']})
    except Exception as ex_: out['fiterr'] = str(ex_)[:80]
    rows.append(out); alld.append(d.assign(cid=ci, th=th[m]))
    if len(rows) % 25 == 0: print('   fitted', len(rows), flush=True)
V = pd.DataFrame(rows); V.to_csv(f'{td}/{name}_vet{SUF}.csv', index=False)
if alld: pd.concat(alld, ignore_index=True).to_parquet(f'{td}/{name}_vetdets{SUF}.parquet', index=False)
pd.set_option('display.width', 260); pd.set_option('display.max_rows', 300)
cols = [c for c in ['cid', 'src', 'known', 'persfrac', 'fixfrac', 'n', 'nfilt', 'span_h', 'ra', 'dec', 'rate', 'pa', 'rms', 'med_sn', 'mag_psf', 'ell', 'static_frac', 'chi2_lin', 'chi2_quad', 'best_r', 'best_inc', 'best_chi2', 'near_r', 'near_chi2', 'far_pro_r', 'far_pro_inc', 'far_pro_chi2'] if c in V]
if len(V): print(V.sort_values('best_r', ascending=False)[cols].round(2).to_string() if 'best_r' in V else V[cols].round(2).to_string())
print('VETDONE', name)
