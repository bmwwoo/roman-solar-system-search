"""Trawl a group of visits for moving objects. usage: trawl.py groupname outdir root [root ...]   (roots = visit ids; keys looked up in lists/L4)"""
import sys, os, glob, time, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__)); import catfetch, mover
name, outdir, roots = sys.argv[1], sys.argv[2], set(sys.argv[3:])
os.makedirs(outdir, exist_ok=True)
progs = {str(int(r[1:6])) for r in roots}
keys = [l.split('\t')[0] for p in progs for l in open(f'lists/L4/{p}.tsv') if l.split('/')[-1].split('_')[0] in roots]
cache = f'{outdir}/{name}_dets.parquet'
if os.path.exists(cache): T = pd.read_parquet(cache); M = pd.read_csv(f'{outdir}/{name}_exp.csv'); print(name, 'cached rows', len(T), flush=True)
else:
    t = time.time(); T, M = catfetch.fetch_group(keys, 16); print(name, 'cats', len(keys), 'rows', len(T), 'fetch sec', round(time.time() - t), flush=True)
    M.to_csv(f'{outdir}/{name}_exp.csv', index=False)
    if os.environ.get('KEEPDETS'): T.to_parquet(cache, index=False)
ra0, dec0 = np.nanmedian(M.tra), np.nanmedian(M.tdec)
ok = np.isfinite(T.ra_centroid) & np.isfinite(T.dec_centroid); T = T[ok].reset_index(drop=True)
T['xc'], T['yc'] = mover.tanproj(T.ra_centroid.values, T.dec_centroid.values, ra0, dec0)
t0 = M.mjd_start.min(); th = (T.mjd.values - t0) * 24
T['eid'] = pd.factorize(T.root + '_' + T.exp.astype(str))[0]
total = th.max() - th.min(); print('  total span h', round(total, 2), 'nexp', T.eid.nunique(), 'center', round(ra0, 4), round(dec0, 4), flush=True)
mover.selfcal(T)
# ---- mode B: slow bright movers (uses all detections)
SB = mover.slow_bright(T, th)
SB['group'] = name; SB.to_csv(f'{outdir}/{name}_slowbright.csv', index=False)
cand = SB[(SB.disp > 0.10) & (SB.sig > 8) & (SB.ell < 0.3) & (SB.ext < 0.5) & (SB.chi1 < 3 * SB.dof + 20) & (SB.chi0 - SB.chi1 > 60) & ((SB.pxspan > 3) | ~SB.dithered)] if len(SB) else SB
print('  slow-bright clusters', len(SB), 'candidates', len(cand), flush=True)
if len(cand): print(cand.sort_values('mag_psf')[['n', 'span', 'rate', 'pa', 'sig', 'disp', 'rms', 'chi0', 'chi1', 'dof', 'med_sn', 'mag_psf', 'ell', 'nvis', 'nfilt', 'ra', 'dec']].head(25).round(3).to_string(), flush=True)
# ---- mode A: transient linking
span = mover.static_span(T.xc.values, T.yc.values, T.mjd.values)
thr = min(1.0, 0.4 * total) / 24
tr = np.flatnonzero(span <= thr); print('  transients', len(tr), 'of', len(T), flush=True)
Tt = T.iloc[tr].reset_index(drop=True); tht = th[tr]
tracks = mover.link_tracks(Tt.xc.values, Tt.yc.values, tht, Tt.eid.values)
if tracks:
    R = mover.track_table(Tt, tracks, tht); R['group'] = name; R['ra0'] = ra0; R['dec0'] = dec0; R['t0'] = t0
    R.to_csv(f'{outdir}/{name}_tracks.csv', index=False)
    dd = pd.concat([Tt.iloc[m].assign(tid=i, th=tht[m]) for i, m in enumerate(tracks)], ignore_index=True); dd.to_parquet(f'{outdir}/{name}_trackdets.parquet', index=False)
    q = R[(R.rate * R.span > 1.0) & (R.rms < 0.12) & (R.pixspan > 3) & (R.nexp >= 5)]
    print('  tracks', len(R), 'quality', len(q), ' slow(<6"/hr):', (q.rate < 6).sum(), flush=True)
    pd.set_option('display.width', 250)
    if (q.rate < 6).any(): print(q[q.rate < 6].sort_values('mag_psf')[['tid', 'n', 'nexp', 'nvis', 'span', 'rate', 'pa', 'rms', 'med_sn', 'mag_psf', 'ell', 'filts', 'ra', 'dec']].head(40).round(3).to_string(), flush=True)
else: print('  no tracks')
print('DONE', name, flush=True)
