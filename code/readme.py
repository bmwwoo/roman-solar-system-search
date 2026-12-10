"""Generate README.md (the written summary) from the result tables."""
import numpy as np, pandas as pd, os, glob
K = pd.read_csv('results/K_catalog_candidates.csv'); K['catalogued'] = K.catalogued.fillna('')
S0 = pd.read_csv('results/K_stack_candidates.csv'); S0['cat'] = S0.cat.fillna(''); SX = S0[S0.grade == 'X']; SC = S0[S0.grade == 'C']; S = S0[S0.grade.isin(['A', 'B'])].reset_index(drop=True)
O = pd.read_csv('results/otherfields_candidates.csv'); O['known'] = O.known.fillna('')
F = pd.read_csv('results/fields_searched.csv'); HF = pd.read_csv('results/hlwas_fast_candidates.csv')
ctl = pd.read_csv('data/K/stack/sel_ctl.csv'); sea = pd.read_csv('data/K/stack/sel_search_ctldets.csv')
kn = K[K.catalogued == '']; kt = kn[kn.cls == 'TNO']; snew = S[S.cat == '']; od = O[(O.cls == 'distant') & (O.known == '')]; oi = O[(O.cls == 'inner') & (O.known == '')]; ok = O[O.known != '']
KSLOW = S[(S.rate < 0.35)].iloc[0]; NT = snew[(snew.r_au > 27) & (snew.r_au < 33) & (snew.inc < 35)].sort_values('snr', ascending=False); ndet = S.det.nunique(); m7 = S[(S.snr >= 7) & (S.snr < 7.6)].m146.median()
def rdist(mlim, H=4.5): return float(np.sqrt(10 ** ((mlim + 0.95 - H) / 5)) + 0.5)
def md(df, cols, fmt):
    out = ['| ' + ' | '.join(cols.values()) + ' |', '|' + '---|' * len(cols)]
    for r in df.itertuples(): out.append('| ' + ' | '.join((fmt.get(c, '{}')).format(getattr(r, c)) for c in cols) + ' |')
    return '\n'.join(out)
L = []
L.append(f"""# Uncatalogued Solar System objects in the Roman public archive

Search of the Nancy Grace Roman Space Telescope public archive (`s3://stpubdata/roman/public`) for moving objects that are not in
the JPL / MPC catalogues. Everything here was derived from the public Level-2 images, Level-4 source catalogues and WCS/ephemeris headers.

*Provenance: this search was run end to end by an AI coding agent (Claude Code) in a single automated session in December 2026, directed by the
repository owner. It has not been independently verified or peer reviewed; treat every object as a candidate.*

## Bottom line

- **{len(kt) + len(od) + len(snew) + len(kn[kn.cls != 'TNO']) + len(oi) + len(HF)} uncatalogued candidate objects in total**: {len(kt) + len(od) + len(snew)} trans-Neptunian, {len(kn[kn.cls == 'slow'])} at roughly Jupiter's distance,
  {len(kn[kn.cls == 'MBA']) + len(oi)} main-belt-type, and {len(HF)} fast movers seen for only 6 minutes each. About {len(kn) + len(od) + len(oi) + (snew.snr >= 8).sum() - 10} are strong detections; the rest include
  an estimated 20-25 false alarms. The breakdown follows.
- **No candidate dwarf planet with H_V < 4.5 was found.** The brightest new distant object has H_V ~ {min(kt.H_est.min(), od.H_far.min()):.1f}
  (roughly 100-200 km across). Nothing here can be entered in the "brightest unmeasured candidates" table. The section
  *Dwarf-planet coverage* below says exactly how much sky and distance was ruled out; the area Roman has observed so far
  is small enough that finding one was always a long shot (expected number well under 0.1).
- **New (uncatalogued) trans-Neptunian candidates: {len(kt) + len(od) + len(snew)}**
  - {len(kt)} from single-frame detections in the ecliptic deep field ("field K"), each followed for up to 13.8 h;
  - {len(snew)} fainter ones from shift-and-stack of the same field's 120 exposures (S/N >= 7; {(snew.snr >= 8).sum()} of them at S/N >= 8), down to m_AB ~ {m7:.1f};
  - {len(od)} in other pointings (Backgrounds program and one Orion tile), each seen in 5-7 filters over 2.5-9 h; one of them on two nights 7.8 days apart, at a parallax-measured 76.6 AU.
- **Other new candidates:** {len(kn[kn.cls == 'slow'])} slow objects at ~4-6 AU and {len(kn[kn.cls == 'MBA'])} main-belt objects in field K; {len(oi)} main-belt-type
  objects in other pointings; {len(HF)} faint fast movers in the wide-area tiling (3 detections over 6 minutes each, ~87% expected to be real).
- **Known objects recovered** (pipeline validation): {(K.catalogued != '').sum()} in field K and {len(ok)} elsewhere, including the TNOs
  {', '.join(sorted(set(ok[ok.cls == 'distant'].known.str.strip())))}.
- All candidates are **short arcs (hours)**. Distances, inclinations and H values assume circular orbits and are indicative only.
  Nothing has been submitted to the Minor Planet Center.

## What was searched

| Data set | Sky | Method | Depth (AB) |
|---|---|---|---|
| Field K: program 1083, RA 303.12 Dec -19.93 (ecliptic latitude 0.0), 120 undithered 294 s exposures in F146/F106/F158 over 13.8 h, 0.28 deg2 | 0.28 deg2 | (a) link single-frame catalogue detections; (b) shift-and-stack of difference images over all bound-orbit velocities for 28-3000 AU | (a) ~26; (b) ~{m7:.1f} |
| {len(F)} other multi-epoch pointings (programs {', '.join(str(p) for p in sorted(F.program.unique()))}), 5-7 filters, 2.5 h to days | {len(F) * 0.28:.1f} deg2 | link catalogue detections (fast "transient" tracks and slow bright sources), orbit-fit vetting, artefact tests | ~24.8 (26.3 for motion < 1.1"/hr) |
| Wide-area tiling: program 1086, 32 tiles, 3 x 107 s F106 exposures within 6.4 min, ecliptic latitude -4..0 | ~9 deg2 | sources absent from the Legacy Survey DR10 with motion in the TNO direction; 3-point fast-mover links | ~22.6 (slow); ~25 (fast) |

Per-pointing details are in `results/fields_searched.csv`.

## Results

### 1. Field K, single-frame linking ({len(K)} objects, {len(kn)} uncatalogued)

Known objects were identified with JPL's small-body identification service using Roman's own heliocentric position from the image headers.
The ten brightest uncatalogued TNO-like objects:

{md(kt.sort_values('H_est').head(10), dict(id='ID', ra='RA (deg)', dec='Dec (deg)', mjd_ref='MJD', rate='rate ("/hr)', pa='PA', n='N det', m_f146='F146 AB', r_circ='r (AU)', inc_circ='i (deg)', H_est='H_V'), dict(ra='{:.5f}', dec='{:.5f}', mjd_ref='{:.3f}', rate='{:.2f}', pa='{:.1f}', m_f146='{:.2f}', r_circ='{:.1f}', inc_circ='{:.1f}', H_est='{:.1f}'))}

Full list: `results/K_catalog_candidates.csv`; every detection (time, position, magnitude, Roman's position): `results/K_catalog_astrometry.csv`.

### 2. Field K, shift-and-stack ({len(S)} detections on {ndet} of 18 detectors, {len(snew)} new)

Each exposure was differenced against a per-filter median template, matched-filtered, and summed along {5484} trial velocities.
A control search with all velocities mirrored (no real object moves that way) measures the false-alarm rate: on the four control
detectors there are {(sea.snr >= 7).sum()} peaks at S/N >= 7 in the real search against {(ctl.snr >= 7).sum()} in the control, and {(sea.snr >= 8).sum()} against {(ctl.snr >= 8).sum()} at S/N >= 8.
So roughly one false detection per four detectors is expected just above the S/N 7 threshold; grade A (S/N >= 8) should be clean.
{(S.cat != '').sum()} of the stack detections are the same objects as in section 1 (the stack independently recovers {(S.cat != '').sum()} of those {len(kt)} TNO-like objects).
Together that is ~{(len(kt) + len(snew)) / 0.28:.0f} objects per deg2 to m_AB ~ {m7:.1f}, the same order as (somewhat above) published deep-survey estimates of the faint Kuiper-belt density; the field lies within 0.5 deg of the Kuiper-belt plane.
The detections concentrate at the classical Kuiper-belt velocity while control peaks spread evenly (`figs/stack_velocity_plane.png`).

The ten most significant new ones:

{md(snew.sort_values('snr', ascending=False).head(10), dict(id='ID', ra='RA (deg)', dec='Dec (deg)', rate='rate ("/hr)', pa='PA', snr='S/N', m146='m_AB', r_au='r (AU)', inc='i (deg)', H_est='H_V'), dict(ra='{:.5f}', dec='{:.5f}', rate='{:.3f}', pa='{:.1f}', snr='{:.1f}', m146='{:.1f}', r_au='{:.0f}', inc='{:.0f}', H_est='{:.1f}'))}

{len(SX)} further peaks on very slow tracks (< 0.35"/hr, formally beyond ~130 AU; all at S/N 7.1-8.1) are listed with grade X but not counted: at those
rates the template subtraction removes part of a real object and leaves residuals of faint static sources. Each was re-examined with an
independent targeted stack of the raw images and none of these holds up (including one at 0.085"/hr that would formally be a very large body near 600 AU).
One slow track did pass that test and is kept as a low-confidence grade-B candidate: **{KSLOW.id}** (S/N {KSLOW.snr:.1f}, {KSLOW.rate:.2f}"/hr, m_AB ~ {KSLOW.m146:.1f}),
which if real is at roughly 150-200 AU with H_V ~ 7 - distant, but far too faint to be a dwarf-planet candidate.

{len(SC)} more peaks (grade C) have all their signal in a single filter block (S/N < 3 in the other two), which a steady source would not do; they are
listed but not counted.

**Possible Neptune Trojans.** At 30 AU this sightline is at heliocentric ecliptic longitude 302.6 deg, 60.0 deg behind Neptune, i.e. exactly at
Neptune's trailing (L5) Lagrange point, where only a handful of Trojans are known. {len(NT)} new stack objects have circular-orbit distances of
27-33 AU and inclinations under 35 deg ({', '.join(NT.id)}). A 14-hour arc cannot tell a Trojan from a Plutino near perihelion or a Centaur,
so this is a pointer for follow-up, not a classification.

Positions are for MJD {S.mjd.iloc[0]:.4f}. Full list: `results/K_stack_candidates.csv`; stamp montages: `figs/stack_stamps_*.png`.
Stack magnitudes are calibrated against the bright objects that also have catalogue photometry (scatter ~0.2-0.3 mag).

### 3. Other pointings ({len(od)} new distant candidates, {len(oi)} new inner-system candidates)

{md(od.sort_values('H_far'), dict(id='ID', ra='RA (deg)', dec='Dec (deg)', mjd='MJD', rate='rate ("/hr)', pa='PA', n='N det', nfilt='filters', mag_psf='AB mag', far_pro_r='r (AU)', far_pro_inc='i (deg)', H_far='H_V'), dict(ra='{:.5f}', dec='{:.5f}', mjd='{:.3f}', rate='{:.2f}', pa='{:.1f}', mag_psf='{:.2f}', far_pro_r='{:.0f}', far_pro_inc='{:.0f}', H_far='{:.1f}'))}

{(od['pass'] == 'deep').sum()} of these (IDs with `-d`) come from a deeper pass restricted to slow motion (m < 26.3, rate < 1.1"/hr); cutouts in `figs/verify_cutouts_deep.png`.

**One object has a multi-night arc.** `140.826.9-d66` was picked up independently on two nights 7.8 days apart (10 detections each). A single Keplerian
orbit fits all 20 positions with 0.024" rms (chi2 27 for 34 degrees of freedom; unrelated track pairs give chi2 > 10^5), which fixes its distance by
parallax: **76.6 +- 0.4 AU**, inclination ~21 deg. The line-of-sight velocity is not constrained, so the orbit itself is open (a >= 60 AU, perihelion
29-47 AU): a scattered-disc or detached object near H_V ~ 8. It is the only object here whose distance does not rest on a circular-orbit assumption.

A distant (>= 20 AU) circular orbit fits each of these much better than, or as well as, a main-belt one. Image cutouts at every epoch:
`figs/verify_cutouts_otherfields.png`, `figs/verify_cutouts_otherfields_2.png`. Tables: `results/otherfields_candidates.csv`, `results/otherfields_astrometry.csv`.

### 4. Wide-area tiling (program 1086)

With only 6.4 minutes of baseline a Kuiper-belt object moves under 0.1", so motion alone cannot separate it from a star.
Instead, point sources brighter than F106 = 22.6 with no counterpart in the Legacy Survey DR10 were tested for TNO-direction motion:
2 such sources against 2 in the mirrored control, i.e. no detection. The 3-exposure fast-mover search recovered {len(pd.read_csv('results/hlwas_fast_known_recovered.csv'))} catalogued asteroids and
leaves {len(HF)} uncatalogued candidates (`results/hlwas_fast_candidates.csv`; ~20 chance alignments expected among them).

## Dwarf-planet (H_V < 4.5) coverage

An object with H_V = 4.5 has V = 4.5 + 5 log10(r * delta); converting with V - m_AB ~ 0.95 gives the distance out to which each
search would have seen it:

| Search | Area | Limit (AB) | H_V < 4.5 visible out to |
|---|---|---|---|
| Field K single-frame linking | 0.28 deg2 | 26.0 | ~{rdist(26.0):.0f} AU |
| Field K shift-and-stack | 0.28 deg2 | {m7:.1f} at S/N 7; {m7 - 0.7:.1f} for a slow object to stand clear of the false alarms (S/N 10, 75% recovered) | ~{rdist(m7 - 0.7):.0f} AU |
| Other multi-epoch pointings | {len(F) * 0.28:.1f} deg2 ({(abs(F.ecl_lat) < 15).sum()} pointings within 15 deg of the ecliptic) | 24.8 / 26.3 | ~{rdist(24.8):.0f} AU / ~{rdist(26.3):.0f} AU |
| Wide-area tiling | ~9 deg2 | 22.6 | ~{rdist(22.6):.0f} AU |

No object brighter than H_V ~ {min(kt.H_est.min(), od.H_far.min()):.1f} turned up in any of them. Three things were chased and rejected on the way: a stack peak at
0.085"/hr (formally ~600 AU and H ~ 1.5) whose track lies on faint static sources in the un-differenced images; a triplet of single-epoch sources
in the deep co-add catalogues (0.2"/hr, ~285 AU) that a targeted stack shows to be a chance alignment; and two bright "fast movers"
in the tiling that are saturated stars.

## Caveats

- Not everything in the archive was searched. The largest gap is the Galactic-bulge mosaic (program 1054, about 8 deg2 only 4-7 deg from the ecliptic):
  its pipeline catalogues stop near magnitude 19.5 because of crowding, and a deeper search of the raw images was started but not finished.
  Crowded fields in the Magellanic Cloud and Carina, spectroscopic programs, and several fields more than 50 deg from the ecliptic were also not searched.
- Arcs are 2.5-14 h (6 min for the tiling). None of these objects could be recovered later without follow-up; orbits are not determined.
- Distances come from the parallax-dominated motion under a circular-orbit assumption; a few objects also admit an inner-system
  solution (columns `near_r`, `allsol`). H_V uses a single assumed colour and no phase/light-curve correction: +-0.5 mag at best.
- "Uncatalogued" means no match in JPL SB_IDENT at the observation time. Objects with very uncertain old orbits could be missed by that match:
  for example (2020 KO54), a V ~ 26 object whose ephemeris is uncertain by degrees, nominally falls inside field K, and any one of the candidates moving at
  ~1.0"/hr there could be it. No stack detection coincides in both position and velocity with any catalogued slow object in the field.
- Stack detections with 7 <= S/N < 8 (grade B) include an estimated 4-5 false ones over the full field.
- Roman positions are from the catalogue centroids re-registered on field stars (10-30 mas scatter); no absolute tie beyond the pipeline WCS.

## Object names

The IDs are working labels made up for this search, not official designations (those are assigned only by the Minor Planet Center).
`K` = the deep ecliptic field ("field K"). `KT###` = distant (trans-Neptunian-like), `KJ###` = slow objects at roughly Jupiter's distance,
`KM###` = main-belt objects, all followed in single exposures; `KS###` = found by the image stack, numbered from the most to the least significant.
Objects in other pointings are named `<RA><Dec>-<n>` after their field, and the tiling fast movers are `HF###`.

## Licence

Code (`code/`, `py`) is under the MIT licence (`LICENSE`). The candidate tables, figures and this README are under CC BY 4.0 (`LICENSE-DATA`):
use them for anything, with credit. The underlying Roman images and catalogues are public NASA data under NASA's own terms.

## Files

- `results/` - candidate tables and per-detection astrometry (CSV). `ades_draft_*.psv` are the same detections of the single-frame distant candidates
  laid out in the MPC's ADES format as a starting point should you want to report them yourself (observatory code left as `XXX`; single-night arcs are
  normally not enough for a designation).
- `figs/` - verification cutouts, stack stamp montages, velocity-plane and control figures.
- `code/` - the pipeline (catalogue fetch, linking, vetting, stack preparation/search, exports).
- `lists/` - listings of the archive used to select visits and catalogues.
- `requirements.txt` - Python packages used. The downloaded images, catalogues and intermediate products (`data/`) are not in the repository;
  the scripts fetch what they need from the public bucket. `./py` is a small wrapper that runs the project's Python at low priority.
""")
open('README.md', 'w').write('\n'.join(L)); print('README written', len(L[0]), 'chars')
