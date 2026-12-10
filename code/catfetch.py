"""Fetch selected columns of per-exposure L4 catalogs via HTTP range requests.
fetch_group(keys, nthreads) -> DataFrame with detections + exposure metadata columns."""
import time, numpy as np, pandas as pd, fsspec, pyarrow.parquet as pq
from concurrent.futures import ThreadPoolExecutor
from astropy.time import Time
COLS = ['x_centroid', 'y_centroid', 'ra_centroid', 'dec_centroid', 'ra_psf', 'dec_psf', 'psf_flux', 'psf_flux_err', 'aper04_flux', 'aper04_flux_err',
        'kron_abmag', 'ellipticity', 'semimajor', 'fwhm', 'sharpness', 'is_extended', 'image_flags', 'warning_flags', 'psf_flags']
_fs = fsspec.filesystem('http')
def one(key, snmin=0.0):
    for a in range(6):
        try:
            with _fs.open('https://stpubdata.s3.amazonaws.com/' + key, block_size=1 << 19, cache_type='readahead') as fh:
                pf = pq.ParquetFile(fh); md = pf.schema_arrow.metadata
                t = pf.read(columns=COLS).to_pandas()
            g = lambda x: md.get(('roman.meta.' + x).encode(), b'').decode()
            t0, t1 = Time(g('exposure.start_time')).mjd, Time(g('exposure.end_time')).mjd
            if snmin > 0: t = t[(t.aper04_flux > snmin * t.aper04_flux_err) | (t.psf_flux > snmin * t.psf_flux_err)]
            nm = key.split('/')[-1].split('_')
            t['mjd'] = (t0 + t1) / 2; t['root'] = nm[0]; t['exp'] = np.int16(int(nm[1])); t['det'] = np.int8(int(nm[2][3:])); t['filt'] = nm[3]
            meta = dict(key=key, root=nm[0], exp=int(nm[1]), det=int(nm[2][3:]), filt=nm[3], mjd_start=t0, mjd_end=t1, exptime=float(g('exposure.effective_exposure_time') or 0),
                        sregion=g('wcsinfo.s_region'), tra=float(g('pointing.target_ra') or 'nan'), tdec=float(g('pointing.target_dec') or 'nan'), nrows=len(t))
            return t, meta
        except Exception as e:
            err = e; time.sleep(2 + 3 * a)
    print('FAIL', key, repr(err)[:200], flush=True); return None, None
def fetch_group(keys, nthreads=12, snmin=0.0):
    with ThreadPoolExecutor(nthreads) as ex: res = list(ex.map(lambda k: one(k, snmin), keys))
    dfs = [r[0] for r in res if r[0] is not None]; metas = [r[1] for r in res if r[1] is not None]
    return pd.concat(dfs, ignore_index=True), pd.DataFrame(metas)
