# Uncatalogued Solar System objects in the Roman public archive

Search of the Nancy Grace Roman Space Telescope public archive (`s3://stpubdata/roman/public`) for moving objects that are not in
the JPL / MPC catalogues. Everything here was derived from the public Level-2 images, Level-4 source catalogues and WCS/ephemeris headers.

*Provenance: this search was run end to end by an AI coding agent (Claude Code) in a single automated session in December 2026, directed by the
repository owner. It has not been independently verified or peer reviewed; treat every object as a candidate.*

## Bottom line

- **461 uncatalogued candidate objects in total**: 231 trans-Neptunian, 10 at roughly Jupiter's distance,
  68 main-belt-type, and 152 fast movers seen for only 6 minutes each. About 258 are strong detections; the rest include
  an estimated 20-25 false alarms. The breakdown follows.
- **No candidate dwarf planet with H_V < 4.5 was found.** The brightest new distant object has H_V ~ 7.6
  (roughly 100-200 km across). Nothing here can be entered in the "brightest unmeasured candidates" table. The section
  *Dwarf-planet coverage* below says exactly how much sky and distance was ruled out; the area Roman has observed so far
  is small enough that finding one was always a long shot (expected number well under 0.1).
- **New (uncatalogued) trans-Neptunian candidates: 231**
  - 34 from single-frame detections in the ecliptic deep field ("field K"), each followed for up to 13.8 h;
  - 166 fainter ones from shift-and-stack of the same field's 120 exposures (S/N >= 7; 125 of them at S/N >= 8), down to m_AB ~ 28.4;
  - 31 in other pointings (Backgrounds program and one Orion tile), each seen in 5-7 filters over 2.5-9 h; one of them on two nights 7.8 days apart, at a parallax-measured 76.6 AU.
- **Other new candidates:** 10 slow objects at ~4-6 AU and 37 main-belt objects in field K; 31 main-belt-type
  objects in other pointings; 152 faint fast movers in the wide-area tiling (3 detections over 6 minutes each, ~87% expected to be real).
- **Known objects recovered** (pipeline validation): 31 in field K and 18 elsewhere, including the TNOs
  (2001 ON108), (2025 NP548), 131696 (2001 XT254), 523730 (2014 OH394).
- All candidates are **short arcs (hours)**. Distances, inclinations and H values assume circular orbits and are indicative only.
  Nothing has been submitted to the Minor Planet Center.

## What was searched

| Data set | Sky | Method | Depth (AB) |
|---|---|---|---|
| Field K: program 1083, RA 303.12 Dec -19.93 (ecliptic latitude 0.0), 120 undithered 294 s exposures in F146/F106/F158 over 13.8 h, 0.28 deg2 | 0.28 deg2 | (a) link single-frame catalogue detections; (b) shift-and-stack of difference images over all bound-orbit velocities for 28-3000 AU | (a) ~26; (b) ~28.4 |
| 31 other multi-epoch pointings (programs 1020, 1049, 1083, 1089, 1093), 5-7 filters, 2.5 h to days | 8.7 deg2 | link catalogue detections (fast "transient" tracks and slow bright sources), orbit-fit vetting, artefact tests | ~24.8 (26.3 for motion < 1.1"/hr) |
| Wide-area tiling: program 1086, 32 tiles, 3 x 107 s F106 exposures within 6.4 min, ecliptic latitude -4..0 | ~9 deg2 | sources absent from the Legacy Survey DR10 with motion in the TNO direction; 3-point fast-mover links | ~22.6 (slow); ~25 (fast) |

Per-pointing details are in `results/fields_searched.csv`.

## Results

### 1. Field K, single-frame linking (112 objects, 81 uncatalogued)

Known objects were identified with JPL's small-body identification service using Roman's own heliocentric position from the image headers.
The ten brightest uncatalogued TNO-like objects:

| ID | RA (deg) | Dec (deg) | MJD | rate ("/hr) | PA | N det | F146 AB | r (AU) | i (deg) | H_V |
|---|---|---|---|---|---|---|---|---|---|---|
| KT013 | 303.43131 | -19.99376 | 61313.964 | 0.83 | 256.6 | 111 | 23.74 | 43.9 | 1.6 | 8.0 |
| KT018 | 302.93708 | -19.83263 | 61314.016 | 0.58 | 257.0 | 108 | 25.83 | 67.9 | 0.5 | 8.3 |
| KT002 | 302.92993 | -19.81181 | 61313.985 | 0.82 | 255.7 | 120 | 23.87 | 42.6 | 1.3 | 8.4 |
| KT011 | 303.50558 | -20.10871 | 61313.989 | 0.83 | 255.3 | 112 | 24.26 | 43.8 | 4.3 | 8.7 |
| KT273 | 303.41345 | -19.97651 | 61313.724 | 0.84 | 253.3 | 24 | 24.49 | 44.2 | 6.9 | 8.8 |
| KT029 | 303.44364 | -20.15660 | 61314.026 | 0.83 | 257.3 | 103 | 24.50 | 43.2 | 1.4 | 8.9 |
| KT091 | 303.13390 | -19.95718 | 61314.016 | 0.80 | 258.1 | 75 | 24.74 | 44.8 | 1.4 | 9.0 |
| KT004 | 302.75189 | -19.82951 | 61313.985 | 0.79 | 257.7 | 120 | 24.70 | 43.7 | 1.7 | 9.0 |
| KT051 | 303.18050 | -19.66559 | 61313.976 | 0.82 | 254.9 | 96 | 24.90 | 43.4 | 2.1 | 9.3 |
| KT001 | 303.47988 | -19.79296 | 61313.985 | 0.85 | 256.3 | 120 | 25.20 | 42.6 | 0.8 | 9.4 |

Full list: `results/K_catalog_candidates.csv`; every detection (time, position, magnitude, Roman's position): `results/K_catalog_astrometry.csv`.

### 2. Field K, shift-and-stack (199 detections on 18 of 18 detectors, 166 new)

Each exposure was differenced against a per-filter median template, matched-filtered, and summed along 5484 trial velocities.
A control search with all velocities mirrored (no real object moves that way) measures the false-alarm rate: on the four control
detectors there are 48 peaks at S/N >= 7 in the real search against 1 in the control, and 35 against 0 at S/N >= 8.
So roughly one false detection per four detectors is expected just above the S/N 7 threshold; grade A (S/N >= 8) should be clean.
33 of the stack detections are the same objects as in section 1 (the stack independently recovers 33 of those 34 TNO-like objects).
Together that is ~714 objects per deg2 to m_AB ~ 28.4, the same order as (somewhat above) published deep-survey estimates of the faint Kuiper-belt density; the field lies within 0.5 deg of the Kuiper-belt plane.
The detections concentrate at the classical Kuiper-belt velocity while control peaks spread evenly (`figs/stack_velocity_plane.png`).

The ten most significant new ones:

| ID | RA (deg) | Dec (deg) | rate ("/hr) | PA | S/N | m_AB | r (AU) | i (deg) | H_V |
|---|---|---|---|---|---|---|---|---|---|
| KS034 | 303.21953 | -19.97978 | 0.768 | 260.1 | 35.9 | 26.9 | 48 | 5 | 10.9 |
| KS035 | 303.20464 | -20.02025 | 0.809 | 253.8 | 34.8 | 27.1 | 45 | 6 | 11.4 |
| KS036 | 303.29687 | -19.82441 | 0.884 | 242.6 | 33.8 | 26.8 | 45 | 26 | 11.0 |
| KS037 | 303.52456 | -20.06432 | 0.620 | 253.1 | 33.6 | 26.9 | 66 | 10 | 9.5 |
| KS038 | 303.05023 | -19.62043 | 0.991 | 272.2 | 33.2 | 26.7 | 38 | 25 | 11.7 |
| KS039 | 302.73797 | -19.71234 | 0.798 | 255.2 | 31.9 | 26.6 | 44 | 1 | 11.0 |
| KS040 | 303.40733 | -19.82838 | 0.981 | 249.1 | 31.3 | 26.8 | 35 | 11 | 12.1 |
| KS041 | 302.98251 | -19.94513 | 0.821 | 254.8 | 30.1 | 27.1 | 43 | 4 | 11.6 |
| KS042 | 303.07469 | -19.83553 | 0.935 | 255.6 | 29.6 | 27.0 | 35 | 2 | 12.2 |
| KS043 | 303.25559 | -19.65031 | 1.046 | 239.1 | 28.6 | 27.0 | 37 | 28 | 12.1 |

3 further peaks on very slow tracks (< 0.35"/hr, formally beyond ~130 AU; all at S/N 7.1-8.1) are listed with grade X but not counted: at those
rates the template subtraction removes part of a real object and leaves residuals of faint static sources. Each was re-examined with an
independent targeted stack of the raw images and none of these holds up (including one at 0.085"/hr that would formally be a very large body near 600 AU).
One slow track did pass that test and is kept as a low-confidence grade-B candidate: **KS185** (S/N 7.2, 0.31"/hr, m_AB ~ 28.5),
which if real is at roughly 150-200 AU with H_V ~ 7 - distant, but far too faint to be a dwarf-planet candidate.

3 more peaks (grade C) have all their signal in a single filter block (S/N < 3 in the other two), which a steady source would not do; they are
listed but not counted.

**Possible Neptune Trojans.** At 30 AU this sightline is at heliocentric ecliptic longitude 302.6 deg, 60.0 deg behind Neptune, i.e. exactly at
Neptune's trailing (L5) Lagrange point, where only a handful of Trojans are known. 8 new stack objects have circular-orbit distances of
27-33 AU and inclinations under 35 deg (KS095, KS113, KS141, KS167, KS168, KS186, KS202, KS205). A 14-hour arc cannot tell a Trojan from a Plutino near perihelion or a Centaur,
so this is a pointer for follow-up, not a classification.

Positions are for MJD 61313.9694. Full list: `results/K_stack_candidates.csv`; stamp montages: `figs/stack_stamps_*.png`.
Stack magnitudes are calibrated against the bright objects that also have catalogue photometry (scatter ~0.2-0.3 mag).

### 3. Other pointings (31 new distant candidates, 31 new inner-system candidates)

| ID | RA (deg) | Dec (deg) | MJD | rate ("/hr) | PA | N det | filters | AB mag | r (AU) | i (deg) | H_V |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 337.0-8.5-d19 | 336.60978 | -8.45257 | 61338.207 | 0.82 | 243.1 | 9 | 5 | 25.82 | 82 | 11 | 7.6 |
| 322.3-25.1-149 | 322.66831 | -25.20229 | 61373.752 | 1.73 | 52.5 | 7 | 7 | 23.75 | 46 | 11 | 7.9 |
| 140.826.9-d66 | 140.92954 | 26.48327 | 61337.782 | 0.76 | 74.7 | 20 | 5 | 25.87 | 77 | 21 | 8.0 |
| 327.5-43.4-27 | 327.04704 | -43.16951 | 61373.758 | 2.22 | 25.7 | 6 | 6 | 24.20 | 49 | 34 | 8.1 |
| 156.510.0-0 | 156.24052 | 10.03791 | 61337.540 | 2.42 | 110.9 | 28 | 7 | 24.07 | 42 | 3 | 8.5 |
| 319.5-16.1-3 | 319.69661 | -16.06222 | 61373.747 | 1.81 | 71.6 | 6 | 6 | 24.13 | 42 | 1 | 8.7 |
| 322.3-25.1-30 | 322.02901 | -24.87224 | 61373.752 | 1.85 | 58.1 | 12 | 6 | 24.21 | 42 | 16 | 8.7 |
| 322.3-25.1-31 | 322.32839 | -25.04775 | 61373.731 | 1.80 | 54.4 | 10 | 6 | 24.38 | 44 | 10 | 8.7 |
| 324.9-34.2-5 | 324.61509 | -34.04625 | 61373.756 | 2.10 | 40.6 | 12 | 6 | 24.35 | 43 | 19 | 8.8 |
| 326.2-38.8-18 | 326.07364 | -38.51696 | 61373.756 | 2.02 | 35.4 | 6 | 6 | 24.73 | 47 | 25 | 8.8 |
| 320.9-20.6-180 | 321.01840 | -20.34224 | 61373.749 | 1.66 | 60.2 | 6 | 6 | 24.63 | 46 | 11 | 8.8 |
| 156.510.0-1 | 156.80939 | 9.74845 | 61337.540 | 2.51 | 109.4 | 28 | 7 | 24.25 | 41 | 10 | 8.8 |
| 337.0-8.5-14 | 337.03279 | -8.45424 | 61338.199 | 1.60 | 234.2 | 28 | 7 | 24.40 | 42 | 38 | 8.9 |
| 323.6-29.7-64 | 323.91734 | -29.72447 | 61373.755 | 2.20 | 41.5 | 6 | 6 | 24.25 | 40 | 24 | 9.0 |
| 84.5-5.1-14 | 84.85773 | -5.16020 | 61321.558 | 1.73 | 203.7 | 13 | 5 | 24.52 | 42 | 28 | 9.1 |
| 304.6-29.9-2 | 304.35239 | -29.89923 | 61338.078 | 1.01 | 29.6 | 25 | 7 | 24.49 | 41 | 16 | 9.1 |
| 337.0-8.5-d3 | 337.28830 | -8.48929 | 61338.208 | 1.42 | 245.5 | 24 | 6 | 24.86 | 44 | 2 | 9.3 |
| 326.2-38.8-17 | 326.14414 | -38.61657 | 61373.758 | 2.27 | 38.3 | 6 | 6 | 24.61 | 41 | 32 | 9.3 |
| 319.5-16.1-1 | 319.73538 | -16.19477 | 61373.766 | 1.82 | 71.2 | 10 | 5 | 24.77 | 42 | 1 | 9.3 |
| 304.6-29.9-d7 | 304.91769 | -29.94288 | 61338.070 | 0.72 | 29.6 | 18 | 5 | 25.82 | 52 | 11 | 9.5 |
| 140.826.9-d1 | 140.70521 | 26.96975 | 61337.788 | 0.99 | 94.0 | 21 | 6 | 25.83 | 50 | 48 | 9.7 |
| 318.0-11.6-6 | 317.89142 | -11.70073 | 61373.747 | 2.19 | 75.8 | 12 | 6 | 24.46 | 35 | 16 | 9.7 |
| 304.6-29.9-9 | 304.52152 | -29.75567 | 61338.072 | 1.31 | 27.2 | 13 | 7 | 24.37 | 34 | 23 | 9.8 |
| 337.0-8.5-39 | 337.43048 | -8.52472 | 61338.203 | 1.67 | 243.2 | 13 | 7 | 24.67 | 36 | 7 | 9.9 |
| 324.9-34.2-20 | 325.21787 | -34.29619 | 61373.757 | 2.88 | 38.1 | 6 | 6 | 24.47 | 33 | 22 | 10.0 |
| 140.826.9-d0 | 140.89795 | 26.73409 | 61345.492 | 1.27 | 74.9 | 25 | 7 | 25.03 | 37 | 12 | 10.1 |
| 319.5-16.1-2 | 319.53327 | -16.18732 | 61373.747 | 2.60 | 76.3 | 6 | 6 | 24.46 | 30 | 14 | 10.3 |
| 304.6-29.9-3 | 304.45041 | -29.79675 | 61338.074 | 1.17 | 42.5 | 27 | 7 | 24.80 | 32 | 13 | 10.4 |
| 304.6-29.9-d4 | 304.49796 | -29.73099 | 61338.079 | 1.05 | 31.8 | 22 | 6 | 25.74 | 39 | 13 | 10.6 |
| 337.0-8.5-43 | 336.67697 | -8.28650 | 61338.204 | 2.45 | 237.6 | 12 | 6 | 23.42 | 22 | 12 | 10.7 |
| 140.826.9-d144 | 140.95007 | 26.93715 | 61345.507 | 0.85 | 85.6 | 7 | 4 | 26.02 | 41 | 41 | 10.7 |

8 of these (IDs with `-d`) come from a deeper pass restricted to slow motion (m < 26.3, rate < 1.1"/hr); cutouts in `figs/verify_cutouts_deep.png`.

**One object has a multi-night arc.** `140.826.9-d66` was picked up independently on two nights 7.8 days apart (10 detections each). A single Keplerian
orbit fits all 20 positions with 0.024" rms (chi2 27 for 34 degrees of freedom; unrelated track pairs give chi2 > 10^5), which fixes its distance by
parallax: **76.6 +- 0.4 AU**, inclination ~21 deg. The line-of-sight velocity is not constrained, so the orbit itself is open (a >= 60 AU, perihelion
29-47 AU): a scattered-disc or detached object near H_V ~ 8. It is the only object here whose distance does not rest on a circular-orbit assumption.

A distant (>= 20 AU) circular orbit fits each of these much better than, or as well as, a main-belt one. Image cutouts at every epoch:
`figs/verify_cutouts_otherfields.png`, `figs/verify_cutouts_otherfields_2.png`. Tables: `results/otherfields_candidates.csv`, `results/otherfields_astrometry.csv`.

### 4. Wide-area tiling (program 1086)

With only 6.4 minutes of baseline a Kuiper-belt object moves under 0.1", so motion alone cannot separate it from a star.
Instead, point sources brighter than F106 = 22.6 with no counterpart in the Legacy Survey DR10 were tested for TNO-direction motion:
2 such sources against 2 in the mirrored control, i.e. no detection. The 3-exposure fast-mover search recovered 89 catalogued asteroids and
leaves 152 uncatalogued candidates (`results/hlwas_fast_candidates.csv`; ~20 chance alignments expected among them).

## Dwarf-planet (H_V < 4.5) coverage

An object with H_V = 4.5 has V = 4.5 + 5 log10(r * delta); converting with V - m_AB ~ 0.95 gives the distance out to which each
search would have seen it:

| Search | Area | Limit (AB) | H_V < 4.5 visible out to |
|---|---|---|---|
| Field K single-frame linking | 0.28 deg2 | 26.0 | ~176 AU |
| Field K shift-and-stack | 0.28 deg2 | 28.4 at S/N 7; 27.7 for a slow object to stand clear of the false alarms (S/N 10, 75% recovered) | ~263 AU |
| Other multi-epoch pointings | 8.7 deg2 (15 pointings within 15 deg of the ecliptic) | 24.8 / 26.3 | ~134 AU / ~189 AU |
| Wide-area tiling | ~9 deg2 | 22.6 | ~81 AU |

No object brighter than H_V ~ 7.6 turned up in any of them. Three things were chased and rejected on the way: a stack peak at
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
