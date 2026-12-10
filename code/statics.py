"""Flag static detections; write transient detections for all detectors.
usage: statics.py compactdir out.parquet"""
import sys, glob, numpy as np, pandas as pd
RA0, DEC0 = 303.1226, -19.9260
CELL = 0.15      # arcsec
SPAN = 2.0 / 24  # days: same-position detections spanning longer than this are static
def tan(ra, dec):
    r, d, r0, d0 = map(np.radians, (ra, dec, RA0, DEC0))
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(r - r0)
    xi = np.cos(d) * np.sin(r - r0) / c
    eta = (np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(r - r0)) / c
    return np.degrees(xi) * 3600, np.degrees(eta) * 3600
out = []
for f in sorted(glob.glob(sys.argv[1] + '/det*.parquet')):
    d = pd.read_parquet(f)
    det = int(f[-10:-8])
    ra = d.ra_psf.where(d.ra_psf.notna(), d.ra_centroid).values.copy()
    dec = d.dec_psf.where(d.dec_psf.notna(), d.dec_centroid).values.copy()
    # psf position sometimes wanders far from centroid: fall back to centroid if they disagree by > 0.3"
    bad = (np.hypot((ra - d.ra_centroid.values) * np.cos(np.radians(dec)), dec - d.dec_centroid.values) * 3600 > 0.3)
    ra[bad] = d.ra_centroid.values[bad]; dec[bad] = d.dec_centroid.values[bad]
    xi, eta = tan(ra, dec)
    d['xi'] = xi; d['eta'] = eta; d['det'] = np.int8(det); d['ra'] = ra; d['dec'] = dec; d['psfpos_bad'] = bad
    ix = np.floor(xi / CELL).astype(np.int64); iy = np.floor(eta / CELL).astype(np.int64)
    key = (ix + 2**20) * 2**22 + (iy + 2**20)
    u, inv = np.unique(key, return_inverse=True)
    tmin = np.full(len(u), np.inf); tmax = np.full(len(u), -np.inf); cnt = np.zeros(len(u), int)
    np.minimum.at(tmin, inv, d.mjd.values); np.maximum.at(tmax, inv, d.mjd.values); np.add.at(cnt, inv, 1)
    nmin = np.full(len(d), np.inf); nmax = np.full(len(d), -np.inf); ncnt = np.zeros(len(d), int)
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            k2 = key + dx * 2**22 + dy
            j = np.searchsorted(u, k2); j[j >= len(u)] = 0
            ok = u[j] == k2
            nmin[ok] = np.minimum(nmin[ok], tmin[j[ok]]); nmax[ok] = np.maximum(nmax[ok], tmax[j[ok]]); ncnt[ok] += cnt[j[ok]]
    d['nb_span'] = (nmax - nmin).astype(np.float32); d['nb_cnt'] = ncnt.astype(np.int32)
    static = d.nb_span.values > SPAN
    print(det, len(d), 'static', static.sum(), 'transient', (~static).sum(), 'per exp', round((~static).sum() / d.iexp.nunique()), flush=True)
    out.append(d[~static])
o = pd.concat(out, ignore_index=True); o.to_parquet(sys.argv[2], index=False); print('total transient', len(o))
