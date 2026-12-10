"""9:16 portrait versions (2160 x 3840) of the multi-epoch view of a field-K object. usage: share_obj916.py KT013 -> figs/tweet_<id>_916_1.png, _916_2.png"""
import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
OID = sys.argv[1]; RA0, DEC0 = 303.1226, -19.9260; INK, MUTED, BLUE = '#191919', '#666666', '#257de0'; WIDE, TIGHT = 24.0, 4.0
def tan(ra, dec):
    a, d, a0, d0 = np.radians(ra), np.radians(dec), np.radians(RA0), np.radians(DEC0); c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0)
    return np.degrees(np.cos(d) * np.sin(a - a0) / c), np.degrees((np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / c)
K = pd.read_csv('results/K_catalog_candidates.csv'); k = K[K.id == OID].iloc[0]; A = pd.read_csv('results/K_catalog_astrometry.csv'); A = A[A.id == OID].sort_values('mjd_utc')
E = pd.read_csv('data/K/exptable.csv'); t0 = E[E.det == int(k.det)].mjd_mid.min(); xi, eta = tan(A.ra_deg.values, A.dec_deg.values); th = (A.mjd_utc.values - t0) * 24
px, py = np.polyfit(th, xi, 1), np.polyfit(th, eta, 1); pos = lambda h: (np.polyval(px, h), np.polyval(py, h)); cx, cy = pos(0.5 * (th.min() + th.max())); rate = np.hypot(px[0], py[0]) * 3600
Z = np.load(f'data/K/cut/zoom_{OID}.npz'); H = [float(Z[f'h{n}']) for n in range(4)]; LAB = ['Start'] + [f'{h:.1f} hours later' for h in H[1:]]
def stretch(img, ref=None):
    ref = img if ref is None else ref; m = np.median(ref); s = 1.4826 * np.median(np.abs(ref - m)); return np.arcsinh(np.clip((img - m) / s, -3, None) / 5.0)
CREDIT = f'Public Roman Space Telescope data (program 1083), 30 Sep - 1 Oct 2026.\nWorking label {OID}.  Candidate, not independently verified.'
plt.rcParams.update({'font.family': 'sans-serif'}); FW, FH = 10.8, 19.2
def page(title, sub):
    fig = plt.figure(figsize=(FW, FH)); fig.text(0.05, 0.945, title, fontsize=33, color=INK, weight='bold', va='center', linespacing=1.25); fig.text(0.05, 0.888, sub, fontsize=18.5, color=MUTED, va='center', linespacing=1.4)
    fig.text(0.05, 0.022, CREDIT, fontsize=12.5, color=MUTED, va='center', linespacing=1.4); return fig
# ---- image 1: four landscape strips stacked in time order
fig = page('A possible new Kuiper belt object,\ncrossing the star field in one night', f'The circled dot moves {rate * (th.max() - th.min()):.0f} arcseconds in {th.max() - th.min():.1f} hours.\nThe stars and galaxies behind it stay put.')
hw = WIDE / 2; W = 0.90; ASP = 2.65; Hh = W * FW / FH / ASP; hv = hw / ASP; top = 0.845; gap = 0.008
for n in range(4):
    ox, oy = pos(H[n]); dx, dy = (ox - cx) * 3600, (oy - cy) * 3600; ax = fig.add_axes([0.05, top - (n + 1) * Hh - n * gap, W, Hh])
    ax.imshow(stretch(Z[f'w{n}']), origin='lower', cmap='gray_r', vmin=-0.5, vmax=3.4, extent=(hw, -hw, -hw, hw), interpolation='nearest'); ax.set_xlim(hw, -hw); ax.set_ylim(-hv - 0.6, hv - 0.6)
    a, b = pos(th.min()), pos(th.max()); ax.plot([(a[0] - cx) * 3600, (b[0] - cx) * 3600], [(a[1] - cy) * 3600 - 1.6, (b[1] - cy) * 3600 - 1.6], color=BLUE, lw=1.8, ls=(0, (4, 3)))
    ax.plot(dx, dy, 'o', mfc='none', mec='white', mew=5.5, ms=40); ax.plot(dx, dy, 'o', mfc='none', mec=BLUE, mew=3, ms=40)
    ax.text(hw - 0.6, hv - 1.2, LAB[n], ha='left', va='top', color=INK, fontsize=22, weight='bold', bbox=dict(fc='white', ec='none', alpha=0.88, pad=6)); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_color('#bbbbbb')
    if n == 3: ax.plot([hw - 1.2, hw - 6.2], [-hv + 0.3, -hv + 0.3], color=INK, lw=3.5, solid_capstyle='butt'); ax.text(hw - 3.7, -hv + 0.75, '5 arcseconds', ha='center', va='bottom', color=INK, fontsize=15, bbox=dict(fc='white', ec='none', alpha=0.8, pad=3))
fig.savefig(f'figs/tweet_{OID}_916_1.png', dpi=200, facecolor='white'); plt.close(fig)
# ---- image 2: close-ups 2x2
fig = page('Close-up: the same object\nin each of the four frames', 'A point of light in every frame. The fainter smudges\nbeside it in the lower two are background sources.')
W2 = 0.44; H2 = W2 * FW / FH; y1 = 0.845 - H2; BOX = [(0.05, y1), (0.51, y1), (0.05, y1 - H2 - 0.012), (0.51, y1 - H2 - 0.012)]
for n in range(4):
    ax = fig.add_axes([BOX[n][0], BOX[n][1], W2, H2]); ax.imshow(stretch(Z[f't{n}'], Z[f'w{n}']), origin='lower', cmap='gray_r', vmin=-0.5, vmax=3.4, extent=(TIGHT / 2, -TIGHT / 2, -TIGHT / 2, TIGHT / 2), interpolation='bicubic')
    ax.text(TIGHT / 2 - 0.15, TIGHT / 2 - 0.15, LAB[n], ha='left', va='top', color=INK, fontsize=20, weight='bold', bbox=dict(fc='white', ec='none', alpha=0.88, pad=5)); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_color(BLUE); s.set_linewidth(2.5)
    if n == 0: ax.plot([TIGHT / 2 - 0.3, TIGHT / 2 - 1.3], [-TIGHT / 2 + 0.3, -TIGHT / 2 + 0.3], color=INK, lw=3.5, solid_capstyle='butt'); ax.text(TIGHT / 2 - 0.8, -TIGHT / 2 + 0.42, '1 arcsecond', ha='center', va='bottom', color=INK, fontsize=15)
yb = BOX[2][1]
fig.text(0.05, yb - 0.05, 'What it probably is', fontsize=24, weight='bold', color=INK, va='center')
fig.text(0.05, yb - 0.145, 'An icy body about 90 km across, orbiting roughly\n44 times farther from the Sun than Earth,\na little beyond Pluto.\n\nBoth numbers are estimates from one night of\ntracking: size assumes a typical reflectivity,\ndistance assumes a circular orbit.', fontsize=18.5, color=MUTED, va='center', linespacing=1.45)
fig.savefig(f'figs/tweet_{OID}_916_2.png', dpi=200, facecolor='white'); plt.close(fig); print('wrote 916 images')
