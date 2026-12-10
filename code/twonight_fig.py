"""Picture of an object seen on two nights: sky-aligned cutouts (north up, east left) at four times per night.
usage: twonight_fig.py group cidA cidB label  -> figs/twonight_<label>.png   (cutouts cached in data/cut_deep/twonight_<label>.npz)"""
import sys, os, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.ndimage import map_coordinates
sys.path.insert(0, 'code'); import romanimg, catfetch
g, ca, cb, lab = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]; INK, MUTED, BLUE = '#191919', '#666666', '#257de0'; WIDE, S = 10.0, 0.0275; prog = str(int(g.split('_')[0][1:]))
D = pd.read_parquet(f'data/trawl/{g}_vetdets_deep.parquet'); cache = f'data/cut_deep/twonight_{lab}.npz'
def tan(ra, dec, ra0, dec0):
    a, d, a0, d0 = np.radians(ra), np.radians(dec), np.radians(ra0), np.radians(dec0); c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0)
    return 206264.8 * np.cos(d) * np.sin(a - a0) / c, 206264.8 * (np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / c
N = []
for c in (ca, cb):
    d = D[D.cid == c].sort_values('mjd').reset_index(drop=True); ra0, dec0 = d.ra_centroid.mean(), d.dec_centroid.mean(); x, y = tan(d.ra_centroid.values, d.dec_centroid.values, ra0, dec0); th = (d.mjd.values - d.mjd.min()) * 24
    N.append(dict(d=d, ra0=ra0, dec0=dec0, x=x, y=y, th=th, px=np.polyfit(th, x, 1), py=np.polyfit(th, y, 1), pick=np.unique(np.round(np.linspace(0, len(d) - 1, 4)).astype(int))))
if os.path.exists(cache): Z = dict(np.load(cache, allow_pickle=True))
else:
    Z = {}
    for ni, n in enumerate(N):
        for k, i in enumerate(n['pick']):
            r = n['d'].iloc[i]; data, _ = romanimg.read_cal(romanimg.calkey(r.root, int(r.exp), int(r.det), r.filt), want_dq=False); C, _ = catfetch.one(f'roman/public/{prog}/L4/{r.root}_{int(r.exp):04d}_wfi{int(r.det):02d}_{r.filt}_cat.parquet')
            C = C[(C.psf_flux > 15 * C.psf_flux_err)].dropna(subset=['ra_centroid', 'x_centroid']); sx, sy = tan(C.ra_centroid.values, C.dec_centroid.values, n['ra0'], n['dec0']); near = np.hypot(sx, sy) < 150; M = np.c_[sx, sy, np.ones(len(C))][near]; X, Y = C.x_centroid.values[near], C.y_centroid.values[near]
            for it in range(3):
                ax_, *_ = np.linalg.lstsq(M, X, rcond=None); ay_, *_ = np.linalg.lstsq(M, Y, rcond=None); rr = np.hypot(M @ ax_ - X, M @ ay_ - Y); ok = rr < max(3 * np.median(rr), 0.3); M, X, Y = M[ok], X[ok], Y[ok]
            m = int(round(WIDE / S)); j, i_ = np.meshgrid(np.arange(m), np.arange(m)); gx = -(j - (m - 1) / 2) * S; gy = (i_ - (m - 1) / 2) * S       # east left, north up, centred on the night's mean position
            img = np.nan_to_num(data, nan=np.nanmedian(data)); Z[f'c{ni}{k}'] = map_coordinates(img, [ay_[0] * gx + ay_[1] * gy + ay_[2], ax_[0] * gx + ax_[1] * gy + ax_[2]], order=1).astype('f4'); Z[f'h{ni}{k}'] = n['th'][i]; Z[f'f{ni}{k}'] = r.filt
            print('night', ni, 'frame', k, r.filt, 'h=%.2f' % n['th'][i], 'local fit rms %.2f px, %d stars' % (np.sqrt(np.mean(rr[ok] ** 2)), ok.sum()), flush=True); del data
    np.savez_compressed(cache, **Z)
def stretch(a): m = np.median(a); s = 1.4826 * np.median(abs(a - m)); return np.arcsinh(np.clip((a - m) / s, -3, None) / 4.0)
gap = (N[1]['d'].mjd.mean() - N[0]['d'].mjd.mean()); sep = np.hypot(*tan(np.array([N[1]['ra0']]), np.array([N[1]['dec0']]), N[0]['ra0'], N[0]['dec0']))[0]
plt.rcParams.update({'font.family': 'sans-serif'}); fig = plt.figure(figsize=(16, 9.6)); hw = WIDE / 2
fig.text(0.035, 0.955, 'One object, two nights: a candidate at 76.6 AU, twice as far as Pluto', fontsize=19, color=INK, weight='bold')
fig.text(0.035, 0.915, f'Each row is one {WIDE:.0f}-arcsecond patch of sky at four times on one night. The circled dot drifts along the dashed line; nothing else moves.', fontsize=12, color=MUTED)
for ni, n in enumerate(N):
    y0 = 0.495 - ni * 0.455; date = pd.Timestamp('1858-11-17') + pd.to_timedelta(n['d'].mjd.mean(), 'D')
    fig.text(0.035, y0 + 0.386, ('Night 1' if ni == 0 else f'Night 2, {gap:.1f} days later and {sep:.0f} arcseconds away') + f'   ({date:%d %b %Y})', fontsize=13.5, color=INK, weight='bold')
    for k in range(len(n['pick'])):
        h = float(Z[f'h{ni}{k}']); ox, oy = np.polyval(n['px'], h), np.polyval(n['py'], h); ax = fig.add_axes([0.035 + k * 0.24, y0, 0.225, 0.225 * 16 / 9.6])
        ax.imshow(stretch(Z[f'c{ni}{k}']), origin='lower', cmap='gray_r', vmin=-0.6, vmax=2.6, extent=(hw, -hw, -hw, hw), interpolation='bicubic')
        a_, b_ = n['th'].min(), n['th'].max(); ax.plot([np.polyval(n['px'], a_), np.polyval(n['px'], b_)], [np.polyval(n['py'], a_) - 0.75, np.polyval(n['py'], b_) - 0.75], color=BLUE, lw=1.2, ls=(0, (4, 3)))
        ax.plot(ox, oy, 'o', mfc='none', mec='white', mew=3.4, ms=26); ax.plot(ox, oy, 'o', mfc='none', mec=BLUE, mew=1.9, ms=26)
        ax.text(hw - 0.3, hw - 0.3, ('start' if h < 0.01 else f'+{h:.1f} h') + f'   {str(Z[f"f{ni}{k}"]).upper()}', ha='left', va='top', color=INK, fontsize=11.5, bbox=dict(fc='white', ec='none', alpha=0.85, pad=3)); ax.set_xticks([]); ax.set_yticks([])
        for s in ax.spines.values(): s.set_color('#cccccc')
        if ni == 0 and k == 0: ax.plot([hw - 0.6, hw - 2.6], [-hw + 0.7, -hw + 0.7], color=INK, lw=2, solid_capstyle='butt'); ax.text(hw - 1.6, -hw + 0.95, '2 arcsec', ha='center', va='bottom', color=INK, fontsize=10); ax.text(-hw + 0.3, -hw + 0.4, 'N up, E left', ha='right', va='bottom', color=MUTED, fontsize=9)
fig.text(0.035, 0.012, f'Public Roman Space Telescope data (program {prog}).  Working label {lab}.  Distance from a single-orbit fit to both nights; candidate, not independently verified.', fontsize=9.5, color=MUTED)
fig.savefig(f'figs/twonight_{lab}.png', dpi=170, facecolor='white'); print('wrote', f'figs/twonight_{lab}.png')
