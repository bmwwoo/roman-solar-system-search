"""Summary figures for the shift-and-stack search of field K -> figs/stack_velocity_plane.png, figs/stack_snr_control.png"""
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
BLUE, ORANGE, INK, MUTED = '#257de0', '#f47230', '#191919', '#666666'
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': '#bbbbbb', 'axes.labelcolor': INK, 'xtick.color': MUTED, 'ytick.color': MUTED, 'axes.spines.top': False, 'axes.spines.right': False})
sd = 'data/K/stack'; T = pd.read_csv('results/K_stack_candidates.csv'); G = np.load(f'{sd}/vgrid.npz'); ctl = pd.read_csv(f'{sd}/sel_ctl.csv'); sea = pd.read_csv(f'{sd}/sel_search_ctldets.csv')
T['cat'] = T.cat.fillna(''); T = T[T.grade.isin(['A', 'B'])]
# --- velocity plane
fig, ax = plt.subplots(figsize=(7.2, 5.6))
from scipy.spatial import ConvexHull
P = np.c_[G['vE'], G['vN']]; h = ConvexHull(P); hp = np.r_[h.vertices, h.vertices[0]]
ax.plot(P[hp, 0], P[hp, 1], color='#bbbbbb', lw=1, zorder=1); ax.text(-0.62, 0.30, 'outline: searched velocity range\n(bound orbits, 28-3000 AU)', color=MUTED, fontsize=8, va='top')
c7 = ctl[ctl.snr >= 6.5]; ax.scatter(-c7.rvE, -c7.rvN, s=22, facecolors='none', edgecolors=ORANGE, lw=1.2, zorder=2, label=f'control peaks, S/N >= 6.5 (mirrored search, 4 detectors; n={len(c7)})')
new = T[T.cat == '']; old = T[T.cat != '']
ax.scatter(new.vE, new.vN, s=10 + 1.6 * np.clip(new.snr, 7, 40), color=BLUE, edgecolors='white', lw=0.8, zorder=4, label=f'stack detections, new (n={len(new)})')
ax.scatter(old.vE, old.vN, s=22, color=INK, edgecolors='white', lw=0.8, zorder=3, marker='D', label=f'stack detections also in the single-frame search (n={len(old)})')
ax.set_xlabel('eastward motion (arcsec / hour)'); ax.set_ylabel('northward motion (arcsec / hour)'); ax.grid(color='#eeeeee', lw=0.6, zorder=0); ax.set_axisbelow(True)
ax.legend(frameon=False, fontsize=8, loc='upper left', bbox_to_anchor=(0.0, -0.14), ncol=1); ax.set_title('Field K shift-and-stack: detections cluster on the trans-Neptunian locus; control peaks do not', fontsize=9.5, color=INK, loc='left')
plt.tight_layout(); plt.savefig('figs/stack_velocity_plane.png', dpi=140); plt.close()
# --- S/N distribution, search vs mirrored control on the same detectors
fig, ax = plt.subplots(figsize=(6.4, 3.8)); x = np.arange(6.0, 12.01, 0.05)
ns = [(sea.snr >= v).sum() for v in x]; nc = [(ctl.snr >= v).sum() for v in x]
ax.step(x, ns, where='post', color=BLUE, lw=2); ax.step(x, nc, where='post', color=ORANGE, lw=2); ax.set_yscale('log'); ax.set_ylim(0.7, max(ns) * 1.5)
ax.text(9.2, max(ns[64], 1) * 1.25, 'search (TNO-direction velocities)', color=INK, fontsize=8.5); ax.text(6.55, 1.2, 'control (mirrored velocities)', color=INK, fontsize=8.5)
ax.axvline(7.0, color='#999999', lw=1, ls=(0, (3, 3))); ax.text(7.04, max(ns) * 0.9, 'adopted threshold', color=MUTED, fontsize=8, va='top')
ax.set_xlabel('stack signal-to-noise threshold'); ax.set_ylabel('peaks at or above threshold (4 detectors)'); ax.grid(color='#eeeeee', lw=0.6); ax.set_axisbelow(True)
ax.set_title('False-alarm check: real velocities vs mirrored velocities', fontsize=9.5, color=INK, loc='left'); plt.tight_layout(); plt.savefig('figs/stack_snr_control.png', dpi=140); plt.close()
print('saved figs; search>=7 on control dets', (sea.snr >= 7).sum(), 'control>=7', (ctl.snr >= 7).sum())
