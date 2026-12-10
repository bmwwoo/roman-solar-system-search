"""Compact per-exposure catalogs into one parquet per detector. usage: compact.py catdir exptable.csv outdir"""
import sys, os, glob, numpy as np, pandas as pd, pyarrow.parquet as pq
from concurrent.futures import ProcessPoolExecutor
catdir, expcsv, outdir = sys.argv[1:4]
os.makedirs(outdir, exist_ok=True)
E = pd.read_csv(expcsv)
cols = ['x_psf','y_psf','x_centroid','y_centroid','ra_psf','dec_psf','ra_centroid','dec_centroid','ra_psf_err','dec_psf_err',
        'segment_area','fwhm','ellipticity','det_significance','sharpness','roundness1','is_extended',
        'aper02_flux','aper02_flux_err','aper04_flux','aper04_flux_err','psf_flux','psf_flux_err','kron_abmag',
        'warning_flags','image_flags','image_flags2','psf_flags','psf_gof','semimajor','semiminor','orientation_sky']
def do(det):
    e = E[E.det == det].sort_values('mjd_mid').reset_index(drop=True)
    parts = []
    for i, r in e.iterrows():
        f = f"{catdir}/{r.root}_{r.exp:04d}_wfi{det:02d}_{r.filt}_cat.parquet"
        t = pq.read_table(f, columns=cols).to_pandas()
        t['iexp'] = np.int16(i); t['mjd'] = r.mjd_mid; t['filt'] = r.filt
        parts.append(t)
    d = pd.concat(parts, ignore_index=True)
    d.to_parquet(f"{outdir}/det{det:02d}.parquet", index=False)
    return det, len(d)
if __name__ == '__main__':
    with ProcessPoolExecutor(4) as ex:
        for r in ex.map(do, range(1, 19)): print(r, flush=True)
