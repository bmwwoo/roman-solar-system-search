"""Portrait (4:5) versions of the multi-epoch view of a field-K object, sized for phones / social posts. Uses the cutouts cached by zoom_obj.py.
usage: share_obj.py KT013  -> figs/tweet_<id>_1.png (four wide frames, 2x2) and figs/tweet_<id>_2.png (four close-ups, 2x2)"""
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
CREDIT = f'Public Roman Space Telescope data (program 1083), 30 Sep - 1 Oct 2026.  Working label {OID}.  Candidate, not independently verified.'
plt.rcParams.update({'font.family': 'sans-serif'})
def page(title, sub):
    fig = plt.figure(figsize=(10.8, 13.5)); fig.text(0.04, 0.935, title, fontsize=29, color=INK, weight='bold', va='center', linespacing=1.25); fig.text(0.04, 0.858, sub, fontsize=16.5, color=MUTED, va='center', linespacing=1.4)
    fig.text(0.04, 0.014, CREDIT, fontsize=10.5, color=MUTED); return fig
BOX = [(0.04, 0.418), (0.51, 0.418), (0.04, 0.035), (0.51, 0.035)]; W = 0.45; Hh = W * 10.8 / 13.5
# ---- image 1: the object against the star field at four times
fig = page('A possible new Kuiper belt object,\ncrossing the star field in one night', f'The circled dot moves {rate * (th.max() - th.min()):.0f} arcseconds in {th.max() - th.min():.1f} hours.\nThe stars and galaxies behind it stay put.'); hw = WIDE / 2
for n in range(4):
    ox, oy = pos(H[n]); dx, dy = (ox - cx) * 3600, (oy - cy) * 3600; ax = fig.add_axes([BOX[n][0], BOX[n][1], W, Hh])
    ax.imshow(stretch(Z[f'w{n}']), origin='lower', cmap='gray_r', vmin=-0.5, vmax=3.4, extent=(hw, -hw, -hw, hw), interpolation='nearest')
    a, b = pos(th.min()), pos(th.max()); ax.plot([(a[0] - cx) * 3600, (b[0] - cx) * 3600], [(a[1] - cy) * 3600 - 1.6, (b[1] - cy) * 3600 - 1.6], color=BLUE, lw=1.6, ls=(0, (4, 3)))
    ax.plot(dx, dy, 'o', mfc='none', mec='white', mew=5, ms=34); ax.plot(dx, dy, 'o', mfc='none', mec=BLUE, mew=2.8, ms=34)
    ax.text(hw - 0.9, hw - 0.9, LAB[n], ha='left', va='top', color=INK, fontsize=19, weight='bold', bbox=dict(fc='white', ec='none', alpha=0.85, pad=5)); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_color('#bbbbbb')
    if n == 0: ax.plot([hw - 1.5, hw - 6.5], [-hw + 1.5, -hw + 1.5], color=INK, lw=3, solid_capstyle='butt'); ax.text(hw - 4, -hw + 2.1, '5 arcseconds', ha='center', va='bottom', color=INK, fontsize=13)
fig.savefig(f'figs/tweet_{OID}_1.png', dpi=200, facecolor='white'); plt.close(fig)
# ---- image 2: close-ups
fig = page('Close-up: the same object\nin each of the four frames', 'A point of light in every frame. The fainter smudges beside it in the lower\ntwo are background sources it drifted past. Each box is 4 arcseconds across.')
for n in range(4):
    ax = fig.add_axes([BOX[n][0], BOX[n][1], W, Hh]); ax.imshow(stretch(Z[f't{n}'], Z[f'w{n}']), origin='lower', cmap='gray_r', vmin=-0.5, vmax=3.4, extent=(TIGHT / 2, -TIGHT / 2, -TIGHT / 2, TIGHT / 2), interpolation='bicubic')
    ax.text(TIGHT / 2 - 0.15, TIGHT / 2 - 0.15, LAB[n], ha='left', va='top', color=INK, fontsize=19, weight='bold', bbox=dict(fc='white', ec='none', alpha=0.85, pad=5)); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_color(BLUE); s.set_linewidth(2.5)
    if n == 0: ax.plot([TIGHT / 2 - 0.3, TIGHT / 2 - 1.3], [-TIGHT / 2 + 0.3, -TIGHT / 2 + 0.3], color=INK, lw=3, solid_capstyle='butt'); ax.text(TIGHT / 2 - 0.8, -TIGHT / 2 + 0.42, '1 arcsecond', ha='center', va='bottom', color=INK, fontsize=13)
fig.savefig(f'figs/tweet_{OID}_2.png', dpi=200, facecolor='white'); plt.close(fig); print('wrote figs/tweet_%s_1.png and _2.png (2160 x 2700 px)' % OID)
# ---- 9:16 portrait versions (2160 x 3840): a vertical "film strip", time running downwards
FW, FH = 10.8, 19.2; XL, WS = 0.04, 0.92; wi = WS * FW
def page916(title, sub):
    fig = plt.figure(figsize=(FW, FH)); fig.text(XL, 1 - 0.78 / FH, title, fontsize=29, color=INK, weight='bold', va='center', linespacing=1.25); fig.text(XL, 1 - 1.68 / FH, sub, fontsize=15.5, color=MUTED, va='center')
    fig.text(XL, 0.42 / FH, CREDIT, fontsize=10.5, color=MUTED); return fig
dys = [(pos(h)[1] - cy) * 3600 for h in H]; ylo = min(dys) - 2.9; SH = 9.6; hs = wi * SH / WIDE; top = 2.05; gap = 0.12
fig = page916('A possible new Kuiper belt object,\ncrossing the star field in one night', f'The circled dot moves {rate * (th.max() - th.min()):.0f} arcseconds in {th.max() - th.min():.1f} hours. The stars and galaxies stay put.')
for n in range(4):
    ox, oy = pos(H[n]); dx, dy = (ox - cx) * 3600, (oy - cy) * 3600; ax = fig.add_axes([XL, 1 - (top + (n + 1) * hs + n * gap) / FH, WS, hs / FH])
    ax.imshow(stretch(Z[f'w{n}']), origin='lower', cmap='gray_r', vmin=-0.5, vmax=3.4, extent=(hw, -hw, -hw, hw), interpolation='nearest'); ax.set_ylim(ylo, ylo + SH); ax.set_xlim(hw, -hw)
    a, b = pos(th.min()), pos(th.max()); ax.plot([(a[0] - cx) * 3600, (b[0] - cx) * 3600], [(a[1] - cy) * 3600 - 1.6, (b[1] - cy) * 3600 - 1.6], color=BLUE, lw=1.8, ls=(0, (4, 3)))
    ax.plot(dx, dy, 'o', mfc='none', mec='white', mew=6, ms=50); ax.plot(dx, dy, 'o', mfc='none', mec=BLUE, mew=3.2, ms=50)
    ax.text(hw - 0.5, ylo + SH - 0.45, LAB[n], ha='left', va='top', color=INK, fontsize=21, weight='bold', bbox=dict(fc='white', ec='none', alpha=0.88, pad=5)); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_color('#bbbbbb')
    if n == 3: ax.plot([-hw + 1.2, -hw + 6.2], [ylo + 0.7, ylo + 0.7], color=INK, lw=3, solid_capstyle='butt'); ax.text(-hw + 3.7, ylo + 1.0, '5 arcseconds', ha='center', va='bottom', color=INK, fontsize=13)
fig.savefig(f'figs/tweet_{OID}_9x16_1.png', dpi=200, facecolor='white'); plt.close(fig)
NOTE = ['Each box is 4 arcseconds across.', '', 'The fainter dot to its left is a\nbackground source it drifted past.', 'The smudge beside it is another\nbackground source.']
fig = page916('Close-up: the same object\nat each of the four times', 'A point of light in every frame, too small and far away for any telescope to show its shape.')
for n in range(4):
    ax = fig.add_axes([XL, 1 - (top + (n + 1) * hs + n * gap) / FH, hs / FW, hs / FH]); ax.imshow(stretch(Z[f't{n}'], Z[f'w{n}']), origin='lower', cmap='gray_r', vmin=-0.5, vmax=3.4, extent=(TIGHT / 2, -TIGHT / 2, -TIGHT / 2, TIGHT / 2), interpolation='bicubic'); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_color(BLUE); s.set_linewidth(2.5)
    yc = 1 - (top + (n + 0.5) * hs + n * gap) / FH; fig.text(XL + hs / FW + 0.045, yc + 0.022, LAB[n], fontsize=27, weight='bold', color=INK, va='center'); fig.text(XL + hs / FW + 0.045, yc - 0.016, NOTE[n], fontsize=15.5, color=MUTED, va='center', linespacing=1.4)
fig.savefig(f'figs/tweet_{OID}_9x16_2.png', dpi=200, facecolor='white'); plt.close(fig); print('wrote figs/tweet_%s_9x16_1.png and _2.png (2160 x 3840 px)' % OID)
