"""Short-arc circular-orbit fitting with curvature (acceleration) information.
circfit(mjd, ra, dec, sig, ephem) -> dict with chi2(r) profile and best solution.
ephem: DataFrame with columns mjd, ox,oy,oz (km, barycentric ICRS), ovx,ovy,ovz (km/s)."""
import numpy as np
from scipy.optimize import least_squares
from astropy.time import Time
from astropy.coordinates import get_body_barycentric_posvel, solar_system_ephemeris
import astropy.units as u
solar_system_ephemeris.set('de440s')
AU = 1.495978707e8; GM = 1.32712440018e11; CKM = 299792.458
EPS = np.radians(23.4392911); ZECL = np.array([0, -np.sin(EPS), np.cos(EPS)])

class Observer:
    def __init__(self, eph, mjd_ref):
        e = eph.sort_values('mjd').drop_duplicates('mjd'); self.t0 = mjd_ref
        tau = (e.mjd.values - mjd_ref) * 86400.0
        if len(e) >= 4:
            deg = 3; self.c = [np.polyfit(tau, e[k].values, deg) for k in ('ox', 'oy', 'oz')]
        else:
            # Hermite-ish: least squares on positions and velocities, quadratic
            i = np.argmin(abs(tau)); r = e.iloc[i]
            self.c = [np.array([0.0, r['ov' + k], r['o' + k] - r['ov' + k] * tau[i]]) for k in 'xyz']
        t = Time(mjd_ref, format='mjd', scale='utc')
        sp, sv = get_body_barycentric_posvel('sun', t); self.S0 = sp.xyz.to_value(u.km); self.Sd = sv.xyz.to_value(u.km / u.s)
    def pos(self, tau): return np.stack([np.polyval(c, tau) for c in self.c], axis=-1)
    def vel(self, tau): return np.stack([np.polyval(np.polyder(c), tau) for c in self.c], axis=-1)
    def sun(self, tau): return self.S0 + np.outer(tau, self.Sd)

def _unit(a, d): return np.array([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)])

def model(par, r_au, tau, obs):
    a0, d0, psi = par; r = r_au * AU
    s0 = _unit(a0, d0); O0 = obs.pos(np.array([0.0]))[0]; S0 = obs.S0
    w = O0 - S0; b = w @ s0; c = w @ w - r * r; disc = b * b - c
    if disc < 0: return None
    Dl = -b + np.sqrt(disc)
    Ph0 = w + Dl * s0; uu = Ph0 / r
    e1 = np.cross(ZECL, uu); e1 /= np.linalg.norm(e1); e2 = np.cross(uu, e1)
    vc = np.sqrt(GM / r); V = vc * (np.cos(psi) * e1 + np.sin(psi) * e2)
    tl = tau - Dl / CKM + Dl / CKM   # constant light-time offset absorbed in a0,d0
    mu = GM / r**3
    Ph = Ph0[None, :] + np.outer(tl, V) - 0.5 * mu * np.outer(tl**2, Ph0) - (mu / 6) * np.outer(tl**3, V)
    P = Ph + obs.sun(tau); dvec = P - obs.pos(tau); rho = np.linalg.norm(dvec, axis=1)
    ra = np.arctan2(dvec[:, 1], dvec[:, 0]); dec = np.arcsin(dvec[:, 2] / rho)
    inc = np.degrees(np.arccos(np.clip(np.cross(Ph0, V) @ ZECL / (r * vc), -1, 1)))
    return ra, dec, Dl / AU, inc

def circfit(mjd, ra, dec, sig, eph, rgrid=None):
    """ra, dec deg; sig arcsec. Grid in r then continuous refinement of local minima. returns dict"""
    mjd = np.asarray(mjd, float); t0 = mjd.mean(); tau = (mjd - t0) * 86400.0
    obs = Observer(eph, t0); a = np.unwrap(np.radians(ra)); d = np.radians(dec); cd = np.cos(d.mean()); sg = np.radians(np.asarray(sig) / 3600.0)
    rgrid = np.geomspace(1.6, 1500, 36) if rgrid is None else rgrid
    def resid(par, r):
        m = model(par, r, tau, obs)
        if m is None: return np.full(2 * len(a), 1e6)
        return np.r_[(m[0] - a + np.pi) % (2 * np.pi) - np.pi, m[1] - d] * np.r_[cd / sg, 1 / sg]
    def resid4(par): return resid(par[:3], np.exp(par[3]))
    a0 = np.polyval(np.polyfit(tau, a, 1), 0); d0 = np.polyval(np.polyfit(tau, d, 1), 0)
    sols = []
    for sense, psis in (('pro', np.radians([30, -30])), ('retro', np.radians([150, -150]))):
        prof = []
        for r in rgrid:
            best = None
            for psi0 in psis:
                try: s = least_squares(resid, [a0, d0, psi0], args=(r,), x_scale=[1e-6, 1e-6, 0.1], max_nfev=25)
                except Exception: continue
                if best is None or s.cost < best.cost: best = s
            prof.append((2 * best.cost, best.x))
        c = np.array([p[0] for p in prof])
        mins = [j for j in range(len(c)) if (j == 0 or c[j] <= c[j - 1]) and (j == len(c) - 1 or c[j] <= c[j + 1])]
        for j in sorted(mins, key=lambda j: c[j])[:3]:
            try: s = least_squares(resid4, list(prof[j][1]) + [np.log(rgrid[j])], x_scale=[1e-6, 1e-6, 0.1, 0.05], max_nfev=300, bounds=([-np.inf, -np.inf, -np.inf, np.log(1.3)], [np.inf, np.inf, np.inf, np.log(5000.)]))
            except Exception: continue
            r = float(np.exp(s.x[3])); m = model(s.x[:3], r, tau, obs)
            if m is None: continue
            # 1-sigma on ln r from jacobian
            try: cov = np.linalg.inv(s.jac.T @ s.jac); elr = float(np.sqrt(cov[3, 3]))
            except Exception: elr = np.nan
            sols.append(dict(r=r, chi2=2 * s.cost, delta=m[2], inc=m[3], err_lnr=elr))
    chis = {}
    for deg in (1, 2):
        ra_f = np.polyval(np.polyfit(tau, a, deg, w=1 / sg), tau); de_f = np.polyval(np.polyfit(tau, d, deg, w=1 / sg), tau)
        chis[deg] = float(np.sum(((ra_f - a) * cd / sg)**2 + ((de_f - d) / sg)**2))
    # dedupe solutions
    uniq = []
    for s in sorted(sols, key=lambda s: s['chi2']):
        if not any(abs(np.log(s['r'] / q['r'])) < 0.03 and abs(s['inc'] - q['inc']) < 3 for q in uniq): uniq.append(s)
    best = uniq[0]
    pick = lambda f: min([s for s in uniq if f(s)], key=lambda s: s['chi2'], default=None)
    return dict(n=len(a), chi2_lin=chis[1], chi2_quad=chis[2], best=best, sols=uniq,
                best_pro=pick(lambda s: s['inc'] < 90), near=pick(lambda s: s['r'] < 10), far=pick(lambda s: s['r'] >= 20), far_pro=pick(lambda s: s['r'] >= 20 and s['inc'] < 90))
