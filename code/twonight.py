"""Test whether two short tracks seen on different nights are one object: fit a single heliocentric Keplerian orbit (6 parameters) to all detections.
usage: twonight.py group cidA cidB [suffix]"""
import sys, numpy as np, pandas as pd
from scipy.optimize import least_squares
from scipy.integrate import solve_ivp
from astropy.time import Time
from astropy.coordinates import get_body_barycentric_posvel
import astropy.units as u
g, ca, cb = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); suf = sys.argv[4] if len(sys.argv) > 4 else '_deep'; AU = 1.495978707e8; GM = 2.959122082855911e-4; C = 173.1446327     # AU^3/d^2, AU/d
D = pd.read_parquet(f'data/trawl/{g}_vetdets{suf}.parquet'); D = D[D.cid.isin([ca, cb])].sort_values('mjd').reset_index(drop=True); E = pd.read_csv(f'data/trawl/{g}_eph.csv').sort_values('mjd')
obs = np.c_[[np.interp(D.mjd, E.mjd, E[k]) for k in ('ox', 'oy', 'oz')]].T / AU; t = D.mjd.values; t0 = t.mean()
sun = np.array([get_body_barycentric_posvel('sun', Time(x, format='mjd'))[0].xyz.to_value(u.au) for x in t]); s0 = get_body_barycentric_posvel('sun', Time(t0, format='mjd')); S0 = s0[0].xyz.to_value(u.au); SV0 = s0[1].xyz.to_value(u.au / u.d)
ra, dec = np.radians(D.ra_centroid.values), np.radians(D.dec_centroid.values); sig = 0.03
def prop(state, times):     # heliocentric two-body propagation from t0
    f = lambda tt, y: np.r_[y[3:], -GM * y[:3] / np.linalg.norm(y[:3]) ** 3]; out = np.empty((len(times), 3)); 
    for sgn in (-1, 1):
        m = (times - t0) * sgn > 0
        if m.any():
            o = np.argsort(sgn * times[m]); sol = solve_ivp(f, (0, sgn * abs(times[m] - t0).max()), state, t_eval=(times[m][o] - t0), rtol=1e-11, atol=1e-13); tmp = np.empty((m.sum(), 3)); tmp[o] = sol.y[:3].T; out[m] = tmp
    out[times == t0] = state[:3]; return out
def resid(p):
    r = prop(p, t) + sun; d = r - obs; dist = np.linalg.norm(d, axis=1); r = prop(p, t - dist / C) + sun; d = r - obs      # one light-time iteration (heliocentric frame moving with the Sun: fine over days)
    a = np.arctan2(d[:, 1], d[:, 0]); de = np.arcsin(d[:, 2] / np.linalg.norm(d, axis=1)); return np.r_[(a - ra + np.pi) % (2 * np.pi) - np.pi, de - dec] * 206265 * np.r_[np.cos(dec), np.ones(len(dec))] / sig
los = np.array([np.cos(dec.mean()) * np.cos(ra.mean()), np.cos(dec.mean()) * np.sin(ra.mean()), np.sin(dec.mean())]); best = None
eps = np.radians(23.4393); zec = np.array([0, -np.sin(eps), np.cos(eps)])
for r0 in (30, 40, 55, 78, 110, 160):
    x = obs.mean(0) - S0 + r0 * los; vdir = np.cross(zec, x); vdir /= np.linalg.norm(vdir)
    for f_ in (1.0, 0.8, 1.2):
        s = least_squares(resid, np.r_[x, f_ * np.sqrt(GM / np.linalg.norm(x)) * vdir], x_scale=np.r_[np.ones(3) * 1.0, np.ones(3) * 1e-3], max_nfev=400)
        if best is None or s.cost < best.cost: best = s
chi_free = 2 * best.cost; n = len(t); print(g, 'cids', ca, cb, 'detections', n, 'span %.2f d' % (t.max() - t.min()), '| unconstrained single-orbit fit: chi2 %.1f for %d dof, rms %.3f arcsec' % (chi_free, 2 * n - 6, np.sqrt(np.mean((resid(best.x) * sig) ** 2))))
# the line-of-sight velocity is not constrained by a short arc: scan it over the range allowed for bound orbits and refit the other five parameters
def elems(q):
    r_ = np.linalg.norm(q[:3]); a_ = 1 / (2 / r_ - (q[3:] @ q[3:]) / GM); h_ = np.cross(q[:3], q[3:]); e_ = np.sqrt(max(0, 1 - (h_ @ h_) / (GM * a_))) if a_ > 0 else np.nan; return r_, a_, e_, np.degrees(np.arccos(h_ @ zec / np.linalg.norm(h_))), a_ * (1 - e_) if a_ > 0 else np.nan
rows = []
for r0 in np.arange(30, 200, 4.0):
    x = obs.mean(0) - S0 + r0 * los; xh = x / np.linalg.norm(x); vdir = np.cross(zec, x); vdir /= np.linalg.norm(vdir); vc = np.sqrt(GM / np.linalg.norm(x))
    for fr in (-0.6, -0.3, 0.0, 0.3, 0.6):
        vr = fr * np.sqrt(2) * vc
        def res5(q):     # q: position (3) + two tangential velocity components; radial component fixed
            xx = q[:3]; xh_ = xx / np.linalg.norm(xx); e1 = np.cross(zec, xh_); e1 /= np.linalg.norm(e1); e2 = np.cross(xh_, e1); return resid(np.r_[xx, vr * xh_ + q[3] * e1 + q[4] * e2])
        s5 = least_squares(res5, np.r_[x, vc, 0.0], x_scale=np.r_[np.ones(3), 1e-3, 1e-3], max_nfev=200); xx = s5.x[:3]; xh_ = xx / np.linalg.norm(xx); e1 = np.cross(zec, xh_); e1 /= np.linalg.norm(e1); e2 = np.cross(xh_, e1)
        st = np.r_[xx, vr * xh_ + s5.x[3] * e1 + s5.x[4] * e2]; rows.append((fr, 2 * s5.cost) + elems(st))
R = pd.DataFrame(rows, columns=['vr_frac', 'chi2', 'r', 'a', 'e', 'inc', 'q']).drop_duplicates(subset=['vr_frac', 'chi2']); B = R[(R.a > 0) & (R.e < 0.999)]; cm = B.chi2.min(); ok = B[B.chi2 < cm + 4]
print('bound orbits: best chi2 %.1f (dof %d); solutions within delta-chi2 < 4: %d' % (cm, 2 * n - 5, len(ok)))
print('  heliocentric distance r = %.1f-%.1f AU;  a = %.0f-%.0f AU;  e = %.2f-%.2f;  perihelion q = %.0f-%.0f AU;  inclination = %.1f-%.1f deg' % (ok.r.min(), ok.r.max(), ok.a.min(), ok.a.max(), ok.e.min(), ok.e.max(), ok.q.min(), ok.q.max(), ok.inc.min(), ok.inc.max()))
c0 = ok[ok.vr_frac == 0]
if len(c0): c0 = c0.sort_values('chi2').iloc[0]; print('  with zero radial velocity: r %.1f AU, a %.1f AU, e %.2f, inc %.1f deg' % (c0.r, c0.a, c0.e, c0.inc))
mag = 31.4 - 2.5 * np.log10(np.median(D.psf_flux.clip(lower=1e-3))); rm = ok.r.median(); print('  median AB mag %.2f -> H_V ~ %.1f (range %.1f-%.1f over the allowed distances; V - m_AB = 0.95 assumed)' % (mag, mag + 0.95 - 10 * np.log10(rm), mag + 0.95 - 10 * np.log10(ok.r.max()), mag + 0.95 - 10 * np.log10(ok.r.min())))
R.to_csv(f'data/trawl/{g}_{ca}_{cb}_orbitscan.csv', index=False)
