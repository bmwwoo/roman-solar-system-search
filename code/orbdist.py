"""Circular-orbit distance / inclination / H estimates for short-arc tracks.
usage: orbdist.py clean.csv trackdets.parquet exptable.csv out.csv"""
import sys, numpy as np, pandas as pd
from scipy.optimize import brentq
C = pd.read_csv(sys.argv[1]); D = pd.read_parquet(sys.argv[2]); E = pd.read_csv(sys.argv[3])
AU = 1.495978707e8; GM = 1.32712440018e11  # km^3/s^2
eps = np.radians(23.4392911)
ecl_pole = np.array([0, -np.sin(eps), np.cos(eps)])
e1 = E[E.det == 1].sort_values('mjd_mid').reset_index(drop=True); t0 = E.mjd_mid.min()
def circ(ra, dec, mura, mudec, O, Odot):
    """ra,dec deg; mura (cos dec applied), mudec in arcsec/hr; O km, Odot km/s (barycentric). returns list of (r_AU, delta_AU, inc_deg)"""
    a, d = np.radians(ra), np.radians(dec)
    s = np.array([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)])
    ea = np.array([-np.sin(a), np.cos(a), 0]); ed = np.array([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)])
    sdot = (mura * ea + mudec * ed) * (np.pi / 180 / 3600) / 3600.0   # rad/s
    def state(r):
        b = O @ s; c = O @ O - (r * AU) ** 2; Dl = -b + np.sqrt(b * b - c)
        P = O + Dl * s
        # V = Odot + Dl*sdot + Dldot*s ; require V.P = 0
        Dld = -((Odot + Dl * sdot) @ P) / (s @ P)
        V = Odot + Dl * sdot + Dld * s
        return P, V, Dl
    f = lambda r: np.linalg.norm(state(r)[1]) - np.sqrt(GM / (r * AU))
    rs = np.geomspace(1.2, 2000, 400); fv = np.array([f(r) for r in rs]); sols = []
    for i in np.flatnonzero(np.sign(fv[:-1]) != np.sign(fv[1:])):
        r = brentq(f, rs[i], rs[i + 1]); P, V, Dl = state(r); h = np.cross(P, V)
        sols.append((r, Dl / AU, np.degrees(np.arccos(h @ ecl_pole / np.linalg.norm(h)))))
    return sols
rows = []
for _, c in C.iterrows():
    d = D[D.tid == c.tid].sort_values('th'); tm = d.th.mean()
    deg = 2 if (len(d) >= 12 and np.ptp(d.th) > 6) else 1
    cd = np.cos(np.radians(d.dec_centroid.mean()))
    pra = np.polyfit(d.th - tm, d.ra_centroid, deg); pdec = np.polyfit(d.th - tm, d.dec_centroid, deg)
    ra, dec = pra[-1], pdec[-1]; mura = pra[-2] * 3600 * cd; mudec = pdec[-2] * 3600
    res = np.hypot((d.ra_centroid - np.polyval(pra, d.th - tm)) * 3600 * cd, (d.dec_centroid - np.polyval(pdec, d.th - tm)) * 3600)
    j = np.argmin(abs((e1.mjd_mid - t0) * 24 - tm)); ee = e1.iloc[j]
    O = np.array([ee.ox, ee.oy, ee.oz]); Od = np.array([ee.ovx, ee.ovy, ee.ovz])
    sols = circ(ra, dec, mura, mudec, O, Od)
    out = dict(tid=c.tid, cls=c.cls, known=c.known, n=len(d), span_h=np.ptp(d.th), mjd_ref=t0 + tm / 24, ra=ra, dec=dec, mura=mura, mudec=mudec,
               rate=np.hypot(mura, mudec), pa=np.degrees(np.arctan2(mura, mudec)) % 360, rms_mas=1000 * np.sqrt(np.mean(res**2)), det=int(d.det.mode()[0]))
    pt = (d.ellipticity.median() < 0.3)
    for f in ('f146', 'f106', 'f158'):
        g = d[d.filt == f]
        fl = (g.psf_flux if pt else 31.4 * 0 + 10 ** ((31.4 - g.kron_abmag) / 2.5)).values
        fl = fl[np.isfinite(fl) & (fl > 0)]
        out['m_' + f] = 31.4 - 2.5 * np.log10(np.median(fl)) if len(fl) >= 3 else np.nan; out['n_' + f] = len(g)
    best = None
    if sols:
        # prefer prograde low-inclination solution with largest distance consistent
        sols = sorted(sols, key=lambda s: (s[2] > 90, -s[0])); best = sols[0]
        out.update(r_circ=best[0], delta=best[1], inc_circ=best[2], nsol=len(sols), allsol=';'.join(f'{s[0]:.2f}/{s[2]:.0f}' for s in sols))
    rows.append(out)
R = pd.DataFrame(rows)
mAB = R[['m_f146', 'm_f106', 'm_f158']].mean(axis=1)
R['V_est'] = mAB + np.where(R.r_circ > 15, 0.95, 0.40)    # assumed V - m_AB(NIR) colour: TNO ~0.95, asteroid ~0.4
ph = np.degrees(np.arccos(np.clip((R.r_circ**2 + R.delta**2 - 1.008**2) / (2 * R.r_circ * R.delta), -1, 1)))
R['phase'] = ph
R['H_est'] = R.V_est - 5 * np.log10(R.r_circ * R.delta) - np.where(R.r_circ > 15, 0.15 * ph, 0.035 * ph)
R.to_csv(sys.argv[4], index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_rows', 500)
print(R.sort_values(['cls', 'H_est'])[['tid', 'cls', 'known', 'n', 'ra', 'dec', 'rate', 'pa', 'rms_mas', 'm_f146', 'm_f106', 'm_f158', 'r_circ', 'inc_circ', 'nsol', 'V_est', 'H_est']].round(3).to_string())
