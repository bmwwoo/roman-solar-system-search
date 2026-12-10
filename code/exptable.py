"""Build exposure table from *_wcs.asdf files. usage: exptable.py wcsdir out.csv"""
import sys, glob, os, asdf, numpy as np, pandas as pd, warnings
warnings.filterwarnings('ignore')
from astropy.time import Time
rows = []
for f in sorted(glob.glob(os.path.join(sys.argv[1], '*_wcs.asdf'))):
    with asdf.open(f) as af:
        m = af['roman']['meta']
        e, ep, p = m['exposure'], m['ephemeris'], m['pointing']
        t0, t1 = Time(e['start_time']), Time(e['end_time'])
        b = os.path.basename(f).split('_')
        rows.append(dict(root=b[0], exp=int(b[1]), det=int(b[2][3:]), filt=b[3],
            mjd_start=t0.utc.mjd, mjd_end=t1.utc.mjd, mjd_mid=(t0.utc.mjd + t1.utc.mjd) / 2,
            exptime=e['effective_exposure_time'], ma=e['ma_table_name'],
            ox=ep['spatial_x'], oy=ep['spatial_y'], oz=ep['spatial_z'],
            ovx=ep['velocity_x'], ovy=ep['velocity_y'], ovz=ep['velocity_z'], eph_mjd=ep['time'], eph_type=ep['type'],
            ra_ref=m['wcsinfo']['ra_ref'], dec_ref=m['wcsinfo']['dec_ref'], roll=m['wcsinfo']['roll_ref'],
            tra=p['target_ra'], tdec=p['target_dec'], sregion=m['wcsinfo']['s_region'],
            wcs_rmse=m.get('wcs_fit_results', {}).get('rmse', np.nan), wcs_n=m.get('wcs_fit_results', {}).get('nmatches', -1),
            dither=m['visit']['dither']['primary_name'], title=m['program']['title']))
df = pd.DataFrame(rows); df.to_csv(sys.argv[2], index=False); print(len(df))
