"""Colour composite of a field-K object from the cached cutouts of zoom_obj.py: three infrared filters taken hours apart, shown as blue/green/red.
Fixed stars and galaxies line up in all three; the moving object shows as three separate coloured dots.   usage: color_obj.py KT013  -> figs/color_<id>.png"""
import sys, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from astropy.visualization import make_lupton_rgb
OID = sys.argv[1]; Z = np.load(f'data/K/cut/zoom_{OID}.npz'); INK, MUTED = '#191919', '#666666'
# red = F158 (1.58 um, 9.7 h), green = F146 (wide band, 0.0 h), blue = F106 (1.06 um, 4.9 h)
ch = {'r': ('w2', 'h2', 'F158'), 'g': ('w0', 'h0', 'F146'), 'b': ('w1', 'h1', 'F106')}; img = {}
for c, (k, _, _) in ch.items():
    a = Z[k].astype(float); a = a - np.median(a); img[c] = a
# balance the channels on the bright static sources so that stars come out near white
bright = (img['g'] > np.percentile(img['g'], 99.3))
for c in 'rb': img[c] *= np.median(img['g'][bright]) / np.median(img[c][bright])
sig = 1.4826 * np.median(abs(img['g'])); rgb = make_lupton_rgb(img['r'], img['g'], img['b'], minimum=-1.0 * sig, stretch=12 * sig, Q=6)
n = rgb.shape[0]; S = 24.0 / n     # arcsec per pixel (24" across), east left, north up
fig = plt.figure(figsize=(9.6, 10.6)); ax = fig.add_axes([0.04, 0.03, 0.92, 0.83]); ax.imshow(rgb, origin='lower', interpolation='nearest'); ax.set_xticks([]); ax.set_yticks([])
for s in ax.spines.values(): s.set_color('#444444')
fig.text(0.04, 0.955, 'The same object in colour: three filters, three positions', fontsize=17, weight='bold', color=INK)
fig.text(0.04, 0.905, 'Three infrared exposures taken hours apart, shown as green (first), blue (4.9 hours later) and red (9.7 hours).\n'
         'Stars and galaxies stay put, so their colours overlap. The moving object appears three times, once in each colour.', fontsize=10.5, color=MUTED, va='center', linespacing=1.5)
ax.plot([0.06 * n, 0.06 * n + 5 / S], [0.05 * n] * 2, color='white', lw=2); ax.text(0.06 * n + 2.5 / S, 0.065 * n, '5 arcsec', color='white', ha='center', fontsize=10)
ax.text(0.03 * n, 0.955 * n, 'N up, E left', color='#cccccc', fontsize=9)
ax.text(0.97 * n, 0.03 * n, f'Public Roman Space Telescope data (program 1083), 30 Sep - 1 Oct 2026. Working label {OID}; candidate, not independently verified.', color='#bbbbbb', fontsize=7.5, ha='right')
fig.savefig(f'figs/color_{OID}.png', dpi=170, facecolor='white'); print('wrote', f'figs/color_{OID}.png', rgb.shape)
