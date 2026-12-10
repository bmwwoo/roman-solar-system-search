"""Merge the L4 co-add catalogues of field K per filter epoch (dedupe sky-cell overlaps). -> data/K/coadd/<filt>.parquet"""
import glob, numpy as np, pandas as pd
from scipy.spatial import cKDTree
cols = ['ra_centroid', 'dec_centroid', 'ra_psf', 'dec_psf', 'psf_flux', 'psf_flux_err', 'aper02_flux', 'aper02_flux_err', 'aper04_flux', 'aper04_flux_err', 'kron_abmag', 'ellipticity', 'semimajor', 'semiminor', 'fwhm', 'orientation_sky', 'is_extended', 'sharpness', 'warning_flags', 'psf_flags', 'segment_area', 'nn_distance']
for f in ('f146', 'f106', 'f158'):
    A = []
    for fn in sorted(glob.glob(f'data/K/coadd/cat/*_{f}_cat.parquet')):
        t = pd.read_parquet(fn, columns=cols); t['cell'] = fn.split('_')[-3]; A.append(t)
    A = pd.concat(A, ignore_index=True); A = A[np.isfinite(A.ra_centroid) & np.isfinite(A.dec_centroid)].reset_index(drop=True); n0 = len(A)
    cd = np.cos(np.radians(-19.93)); xy = np.c_[A.ra_centroid * cd, A.dec_centroid] * 3600; tr = cKDTree(xy); pr = tr.query_pairs(0.12, output_type='ndarray')
    sn = (A.psf_flux / A.psf_flux_err).fillna(0).values; drop = np.where(sn[pr[:, 0]] >= sn[pr[:, 1]], pr[:, 1], pr[:, 0]); A = A.drop(index=np.unique(drop)).reset_index(drop=True)
    A.to_parquet(f'data/K/coadd/{f}.parquet', index=False); print(f, 'rows', n0, '-> unique', len(A), ' RA %.3f..%.3f Dec %.3f..%.3f' % (A.ra_centroid.min(), A.ra_centroid.max(), A.dec_centroid.min(), A.dec_centroid.max()),
          ' psf S/N>5: %d  median mag at S/N 5-6: %.2f' % ((sn > 5).sum(), np.nanmedian(31.4 - 2.5 * np.log10(A.psf_flux[(A.psf_flux / A.psf_flux_err).between(5, 6)]))))
