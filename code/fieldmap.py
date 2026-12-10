"""Mosaic of field K (one F146 exposure, 18 detectors) with every detected moving object marked.
Outputs figs/fieldmap_K.png (whole field) and figs/fieldmap_K_zoom.png (busiest detector)."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.transforms import Affine2D
from matplotlib.lines import Line2D

RA0, DEC0 = 303.1226, -19.9260
INK, MUTED = '#191919', '#666666'
STY = {  # key: (label, colour, marker, size)
    'tno1': ('New Kuiper belt candidate, visible in single frames', '#257de0', 'o', 11),
    'tnoS': ('New Kuiper belt candidate, found only by stacking', '#f47230', 'o', 11),
    'slow': ('New object at about 4–6 AU', '#8a4fd6', 's', 10),
    'mba': ('New main-belt asteroid candidate', '#0f9d8a', '^', 10),
    'known': ('Already catalogued', '#666666', 'D', 8),
}


def tan(ra, dec):
    a, d, a0, d0 = np.radians(ra), np.radians(dec), np.radians(RA0), np.radians(DEC0)
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0)
    return (np.degrees(np.cos(d) * np.sin(a - a0) / c),
            np.degrees((np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / c))


K = pd.read_csv('results/K_catalog_candidates.csv'); K['catalogued'] = K.catalogued.fillna('')
S = pd.read_csv('results/K_stack_candidates.csv'); S['cat'] = S.cat.fillna('')
S = S[(S.cat == '') & S.grade.isin(['A', 'B'])]   # X (slow, unverified) and C (single-filter, doubtful) are not counted
P = []
for _, r in K.iterrows():
    k = 'known' if r.catalogued else {'TNO': 'tno1', 'slow': 'slow', 'MBA': 'mba'}[r.cls]
    P.append((k, r.id, r.ra, r.dec, r.det))
for _, r in S.iterrows():
    P.append(('tnoS', r.id, r.ra, r.dec, r.det))
P = pd.DataFrame(P, columns=['k', 'id', 'ra', 'dec', 'det'])
P['xi'], P['eta'] = tan(P.ra.values, P.dec.values)
print(P.k.value_counts().to_dict())

Z = np.load('data/K/cut/fieldmap_f146.npz')


def stretch(img):
    m = np.median(img); s = 1.4826 * np.median(np.abs(img - m))
    return np.arcsinh(np.clip((img - m) / s, -3, None) / 6.0)


def draw(ax, dets, lw):
    for det in dets:
        img, A = Z[f'img_{det:02d}'], Z[f'aff_{det:02d}']
        T = Affine2D(np.array([A[0], A[1], [0, 0, 1]]))
        ax.imshow(stretch(img), origin='lower', cmap='gray_r', vmin=-0.4, vmax=3.2, extent=(-0.5, 4087.5, -0.5, 4087.5),
                  transform=T + ax.transData, interpolation='bilinear', zorder=1)
    for k in ['known', 'mba', 'slow', 'tnoS', 'tno1']:
        lab, col, mk, ms = STY[k]
        q = P[(P.k == k) & (P.det.isin(dets) if len(dets) < 18 else True)]
        ax.plot(q.xi, q.eta, mk, mfc='none', mec='white', mew=lw + 1.6, ms=ms, zorder=3, ls='none')
        ax.plot(q.xi, q.eta, mk, mfc='none', mec=col, mew=lw, ms=ms, zorder=4, ls='none')


def corners(dets):
    c = np.array([[-0.5, -0.5, 1], [4087.5, -0.5, 1], [4087.5, 4087.5, 1], [-0.5, 4087.5, 1]])
    return np.vstack([np.c_[c @ Z[f'aff_{d:02d}'][0], c @ Z[f'aff_{d:02d}'][1]] for d in dets])


def finish(ax, cc, pad, bar_arcmin):
    x0, x1, y0, y1 = cc[:, 0].min() - pad, cc[:, 0].max() + pad, cc[:, 1].min() - pad, cc[:, 1].max() + pad
    ax.set_xlim(x1, x0); ax.set_ylim(y0, y1); ax.set_aspect('equal')
    cd = np.cos(np.radians(DEC0))
    step = 0.1 if (x1 - x0) > 0.4 else 0.05
    ras = np.arange(np.ceil((RA0 + x0 / cd) / step) * step, RA0 + x1 / cd, step)
    decs = np.arange(np.ceil((DEC0 + y0) / step) * step, DEC0 + y1, step)
    ax.set_xticks((ras - RA0) * cd); ax.set_xticklabels([f'{v:.2f}°' for v in ras])
    ax.set_yticks(decs - DEC0); ax.set_yticklabels([f'{v:.2f}°' for v in decs])
    ax.set_xlabel('Right ascension', color=INK); ax.set_ylabel('Declination', color=INK)
    ax.tick_params(colors=MUTED, length=3)
    for s in ax.spines.values(): s.set_visible(False)
    bx, by = x0 + 0.04 * (x1 - x0), y0 + 0.05 * (y1 - y0)
    ax.plot([bx, bx + bar_arcmin / 60], [by, by], color=INK, lw=2, zorder=6, solid_capstyle='butt')
    ax.text(bx + bar_arcmin / 120, by + 0.012 * (y1 - y0), f'{bar_arcmin} arcmin', ha='center', va='bottom', color=INK, fontsize=10, zorder=6)
    ax.text(x1 - 0.01 * (x1 - x0), y1 - 0.02 * (y1 - y0), 'N up, E left', ha='left', va='top', color=MUTED, fontsize=10)


def legend(fig, ks):
    h = [Line2D([], [], marker=STY[k][2], mfc='none', mec=STY[k][1], mew=1.8, ms=10, ls='none',
                label=f'{STY[k][0]} ({(P.k == k).sum() if ks is None else ks[k]})') for k in ['tno1', 'tnoS', 'slow', 'mba', 'known'] if ks is None or ks[k]]
    fig.legend(handles=h, loc='lower center', ncol=3, frameon=False, fontsize=11, labelcolor=INK)


plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 10})
# whole field
dets = list(range(1, 19)); cc = corners(dets)
fig = plt.figure(figsize=(20, 12.6)); ax = fig.add_axes([0.05, 0.13, 0.93, 0.79])
draw(ax, dets, 1.5); finish(ax, cc, 0.01, 5)
fig.text(0.05, 0.965, 'Where the moving objects are in the Roman deep field', fontsize=19, color=INK, weight='bold')
fig.text(0.05, 0.937, 'One 294-second F146 exposure from all 18 detectors (1 Oct 2026). Each marker is one object; stars and galaxies are the black dots. '
         'Objects found only by stacking are invisible in this single frame.', fontsize=11.5, color=MUTED)
legend(fig, None)
fig.savefig('figs/fieldmap_K.png', dpi=200, facecolor='white'); plt.close(fig)

# busiest detector
cnt = P[P.k.isin(['tno1', 'tnoS'])].det.value_counts(); d = int(cnt.index[0]); print('zoom det', d, cnt.iloc[0])
fig = plt.figure(figsize=(13, 14.3)); ax = fig.add_axes([0.08, 0.11, 0.9, 0.8])
draw(ax, [d], 1.6); finish(ax, corners([d]), 0.002, 1)
q = P[P.det == d]
for _, r in q.iterrows():
    ax.annotate(r.id, (r.xi, r.eta), xytext=(7, 6), textcoords='offset points', fontsize=7.5, color=STY[r.k][1], zorder=5,
                bbox=dict(fc='white', ec='none', alpha=0.7, pad=0.6))
fig.text(0.08, 0.968, f'Close-up of one detector (number {d}), 7.5 arcmin across', fontsize=18, color=INK, weight='bold')
fig.text(0.08, 0.943, 'Labels are the object IDs used in the result tables.', fontsize=11.5, color=MUTED)
legend(fig, {k: int((q.k == k).sum()) for k in STY})
fig.savefig('figs/fieldmap_K_zoom.png', dpi=170, facecolor='white'); plt.close(fig)
