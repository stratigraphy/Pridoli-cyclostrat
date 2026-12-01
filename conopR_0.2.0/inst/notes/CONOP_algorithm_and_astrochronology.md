# How CONOP9 works, and how astrochronology can be integrated

Michiel Arts, conopR notes, 25 October 2026. The CONOP part is a summary of the CONOP9 manual and reference (Sadler 2002/2011, version 8.11), Kemple et al. (1995), and GTS2020 chapter 14 (Agterberg et al.). The astrochronology part describes what conopR implements and why.

## 1. The problem CONOP solves

CONOP splits stratigraphic correlation into three tasks:

1. **Sequencing**: put all events in one global order in time. Events are first and last appearances (FAD/LAD) of every taxon, marker beds, dated beds, chemostratigraphic events, and so on.
2. **Locating**: find, in every section *j*, the horizon that corresponds to every event *i*. The result is the multidimensional line of correlation (LOC), a matrix of events × sections ("placed levels", `plcd.dat`).
3. **Spacing**: put the events on a common scale. In CONOP this is a composite section (`cmpst.dat`), not time. Time comes from a separate calibration, which is what GTS2020 did with a smoothing spline (section 3).

Sequencing and locating use only the local observations. Spacing needs an assumption about how thickness relates to time.

## 2. The algorithm

### 2.1 Objective function ("economy of fit")

For taxon *i* in section *j*, the observed range runs from the lowest find *a_ij* to the highest find *b_ij*. The unknowns are the placed horizons *α_ij* (true FAD) and *β_ij* (true LAD). The INTERVAL penalty is the weighted sum of the range extensions:

    P = Σ_i Σ_j [ w1_ij·(a_ij − α_ij) + w2_ij·(β_ij − b_ij) ]          (Kemple et al. 1995, eq. 2)

The penalty is subject to α_ij ≤ a_ij and β_ij ≥ b_ij: ranges may only be extended (`LETCONTRACT = 'OFF'`). The weights *w1* and *w2* are fields 7 and 8 of the load file. Several variants measure the extensions differently:

| PENALTY | Measures | Character |
|---|---|---|
| INTERVAL | thickness of the extensions (m) | extremal solution: the earliest FAD and latest LAD (true ranges); used for time scales |
| LEVEL | number of sampled levels crossed | reduces the dominance of thick sections |
| EVENTUAL | number of other events crossed | ordinal–interval hybrid |
| ORDINAL / SPATIAL / RASCAL | pairwise order contradictions (count, thickness-weighted, frequency-weighted) | modal solution (RASC-like): the most likely order in the next section |

Other options:
- **Secondary penalties:** SMOOTHER, SQUEEZER, SHRINKER, TEASER/STACKER. These penalise dog-legged lines of correlation, long ranges, or overlap of sections, and are used for seriation.
- **Extension measured in gap lengths:** the extension can be divided by the mean gap between finds, (n_ij − 1)/(b_ij − a_ij) (eq. 3; Strauss & Sadler 1989). A range found densely is then expensive to extend.
- **Truncated ends:** FADs and LADs at the base or top of a section are treated as truncations and are not penalised.

### 2.2 Constraints (hard: infeasible sequences are never accepted)

- FAD before LAD for each taxon (`FORCEFb4L`).
- **Coexistence:** two taxa found together anywhere must overlap in the global sequence (`FORCECOEX = 'SS'` strict overlap, `'SL'` sharing one level is enough).
- **No range contraction:** FADs move only down, LADs only up (moves code 1/2). MID events (type 3) move within their range, and BOB events (−3) move either way.
- **Marker beds** (type 4, ASH) do not move and must be the same horizon in every section.
- **Dated beds** (type 5, AGE) do not move. Their young/old age limits (fields 7/8) impose a **partial order**: a bed that is certainly older (no overlap of the age ranges) must come first in the sequence. This is the only way radioisotopic ages enter CONOP. **They constrain order, not spacing.**

### 2.3 Two nested optimisations

- **Outer loop (sequencing):** a global permutation of the 2·TAXA + EVENTS events, searched by simulated annealing (`SOLVER = 'ANNEAL'`).
  - Each trial perturbs the current sequence:
    - `HOODSIZE = 'BIG'` moves one random event to a random new position (the default and the most efficient).
    - `'SMALL'` swaps two adjacent events.
    - `'DOUBLE'` swaps two random events.
  - Permutations that break a hard constraint are rejected.
- **Inner loop (locating):** for the trial sequence, each section is solved on its own.
  - The events are placed at the section's own levels, in the order of the trial sequence (monotone: the line of correlation never goes down).
  - FADs are only extended down and LADs only up.
  - The placement minimises that section's weighted penalty.
  - The section penalties are summed. For the BIG neighbourhood CONOP re-optimises only the part of each section the move affects ("partial reoptimisation"). Ordinal penalties skip this step.
- **Acceptance (Metropolis):**
  - A move that lowers the penalty is always accepted.
  - A move that raises it by Δ is accepted with probability exp(−Δ/T).
  - T starts at STARTEMP and is multiplied by RATIO (for example 0.98) after every TRIALS moves, for STEPS steps.
  - `PAUSES = 'AUT'` instead holds each temperature while it still finds improvements.
  - The best sequence found is kept. Solutions are not unique: repeated runs, or the "relaxed-fit curves" (CURVFILE), show how far each event can move for a given extra penalty.

### 2.4 Spacing (composite section)

The best LOC is compressed into one composite (`COMPOSTYPE`).

- **ZST** ("zero standard", recommended for time scales):
  - Each section's placed levels are rescaled so that the section's thickness equals the number of events it spans.
  - The composite spacing between consecutive events is the mean of these rescaled spacings over all sections, zero spacings included.
  - Sections with `use = 0` in the section file are left out.
- **Other options:** ORD gives equal spacing; MAX, AVG, MIN and MST use other statistics.

The composite is still a thickness-based proxy for time, not time.

### 2.5 From composite to Ma (GTS practice)

**What GTS2020 did** (ch. 14A.5.3; ch. 20.4):
- The O–S graptolite composite was scaled from 1 to 100 units.
- A smoothing spline (R `smooth.spline`, cross-validation, weights 1/σ²) was fitted to the composite levels of 51 dated beds.
- Stage and zone bases, placed in the composite by expert judgement, were read off the spline.
- Their uncertainty combines the spline confidence band with the dating error.
- No duration information enters this calibration.

## 3. Ways to bring astrochronology in

### 3.1 Inside CONOP9

1. **Anchored astrochronological ages as dated beds (type 5).** Easy, but inefficient: CONOP uses dates only for ordering. The precise spacing information is thrown away.
2. **An astrochronology as a time-scaled pseudo-section.**
   - Enter the tuned record as a section whose "levels" are its floating ages (−kyr, so they increase up-section).
   - The tie horizons are the events observed in it: zone bases as FAD/LAD pairs or markers, CIE onsets as ASH-type markers, bentonites as ASH or AGE.
   - With PENALTY = INTERVAL, CONOP then extends ranges in kyr in that section. The weights decide how much the time section steers the sequence.
   - For spacing, set `use = 1` only for time sections and `use = 0` for the rock sections. Then use AVG or MAX rather than ZST, because ZST rescales every section to its event count and would destroy the time scale.
   - Limitations:
     - CONOP has no free offset per section, so two floating records with different zero points cannot both act as clocks.
     - Gaps between the records' coverage keep the rock-based spacing.
     - Hiatuses in a record become zero-time intervals.
   - This is the "age-scaled section" idea of GTS2020 ch. 14B.
3. **Durations as hard constraints** do not exist in CONOP9.

### 3.2 After CONOP: what conopR implements

`calibrate_composite()` fits age as a monotone piecewise-linear function of composite position, with a smoothness penalty on changes of accumulation rate. It takes three kinds of constraint:

| Constraint | Information | Example |
|---|---|---|
| **date** | absolute age at a composite position (± a position range drawn uniformly) | U–Pb bentonites |
| **duration** | age(x_to) − age(x_from) = D ± σ | published stage or zone durations; the Polish GR, Kosov, Milaičiai-103 and Balticor intervals |
| **floating tie set** | ages of several horizons from one record, up to a **free offset per set** | Sommerodde-1 zone bases, Altajme datums, Cellon stage bases |

A floating set constrains all its horizons jointly. The relative ages within one record are correlated, and the Monte Carlo keeps that correlation:
- a common stretch factor for the whole set (`scale_sd`, for example the uncertainty of the 405-kyr period or of tracking);
- a random-walk error on each increment (`sd_inc`, cycle counting);
- an independent error per horizon (`sd_tie`, for example the depth bracket between the top of one zone and the lowest find of the next).

The free offset means an anchor date used to make a record "absolute" is never counted twice. Only the cycle counting enters.

**Rules for avoiding double counting** (applied in `inst/extdata`):

1. **Use each record's cycle count once.** For example, the Cellon Přídolí paper's 4.24 Myr already contains Spiridonov et al. (2020) Milaičiai-103, so Cellon and Milaičiai-103 enter separately (CEL set and MIL1) and the combined value is switched off.
2. **Never use anchored ages from a record anchored to another record or date.** Kosov is anchored to Cellon, Cellon to C6, and Přídolí Milaičiai-103 to Cellon. Only their durations are used.
3. **Account for derived records.** Records whose expected durations come from another record (Balticor in the Telychian, the Polish H1k4 tie to Sommerodde) are used only for the intervals the other record does not cover.

The remaining uncertainty is the composite spacing. Every Monte Carlo draw warps the composite axis with a random monotone function (`spacing_sd`). Every draw also takes its own smoothing weight from the range that cross-validation cannot reject.

## 4. Constraints extracted from the PhD folders (25 Oct 2026)

| Record | File (final version) | Used as | Interval information |
|---|---|---|---|
| Sommerodde-1 (Telychian) | `Sommerodde data/Palaeo3_submission/Manuscript…_v3`, Table 1/S13 | floating set **SOM**, 7 zone bases | guerichi 546, turriculatus 683, crispus 239, griestoniensis 194, crenulata 108, spiralis 1256 kyr; ±33% (2σ) as a stretch error |
| Polish Gambacorta core (GR, H1k4) | `Silurian_poland/waverider_reinterp`; Sommerodde supplement S9–S12 | duration **POL1** | upper lapworthi (Sommerodde top) to base Wenlock = 1.95 ± 0.45 Myr. Full Telychian in this frame 6.57 Myr, but it depends on Sommerodde |
| Altajme (Sheinwoodian–Homerian) | `Altajme/GPC_submission` (astroMCBchron v2) | floating set **ALT**: L–W boundary, Mulde Datum 1 (base parvus–nassa), Grötlingbo and Djupvik beds | 3.69 Myr from L–W to base parvus–nassa (joint astro + U–Pb model) |
| Balticor MR405 (149 GR logs) | `literature/MR405_…_v2.pdf`; v2z in the Polish README | duration **BAL1** | Base Mulde to Base Lau = 3.456 Myr (v2n; v2z 3.48). This is the only constraint on the Gorstian–lower Ludfordian |
| Cellon | `Cellon/Arts_et_al_Frontiers_format_v4.docx`; Přídolí NoS v22 Table S15 | floating set **CEL** | Ludfordian 2.89 ± 0.35 Myr (contains a hiatus sized with bentonites); Přídolí 4.311 Myr (admissible 4.197–4.560) |
| Milaičiai-103 | `pridoli/pre-submission/Pridoli_NoS_MAIN_v22` | duration **MIL1** | Přídolí 4.228 Myr (admissible 3.685–4.376) |
| Kosov | `kosov/Kosov_MIA_post_review_v4.docx` | duration **KOS1** | MLCIE onset to L–P boundary = 1.24 ± 0.28 Myr |
| Klonk | Přídolí NoS v22 | off | 4.434 Myr, but no significant astronomical signal |

## 5. Conodont–graptolite correlation (added 26 Oct 2026)

The astrochronologically dated conodont zones of Cellon and Kosov are placed on the graptolite composite through `inst/extdata/silurian_conodont_graptolite_correlation.csv`. Each conodont boundary gets a position range within a graptolite zone (fraction from base 0 to top 1), with evidence, references and confidence. Main sources:

- Corradini & Serpagli (1999)
- Cramer et al. (2011, Lethaia)
- Slavík et al. (2010) and Slavík (2014)
- Manda et al. (2012, 2023)
- Frýda & Manda (2013)
- Corradini et al. (2015)
- Štorch (2023)
- Jaeger (1975), for the Cellon graptolites
- GTS2020 Fig. 21.2

Direct graptolite finds at Cellon are used as ties of their own:
- first *N. parultimus* at bed 32 + 10 cm (36.25 m) = base of the Přídolí;
- upper *bouceki* level (*Sl. beatus* with *M. transgrediens*) at bed 35 + 15–25 cm (~40.3 m).

At Kosov the graptolite zones are dated directly: the base of *N. kozlowskii* at −5.25 m, its top (= last *P. siluricus* = LBE onset) at −0.4 m, and the first *parultimus* at 22 m.

Changes this caused:
1. **Cellon is now two floating sets, split at the 28.46 m hiatus.** CEL1 holds the *crassa*, *variabilis*, *ploeckensis* and *siluricus* bases. CEL2 holds *crispa*, the first *parultimus*, the *beatus* level, Lower *detortus*, Lower/Upper *detortus* and base *hesperius*. The hiatus size, which was estimated with bentonites, no longer enters.
2. **Kosov is a floating set (KOS)** instead of a single duration (KOS1 off).
3. **M12 (424.08 Ma) moves to the upper *kozlowskii* Zone, and the base of Lau (Balticor) to the uppermost *kozlowskii*.** In the Prague Basin the last *siluricus* and the onset of the Lau/MLCIE excursion coincide with the top of the *kozlowskii* Zone. GTS2020 Fig. 21.2 places the end of *siluricus* in the *Bohemograptus* Zone.
4. **The model now resolves single zones.** The knot spacing is 0.12 GTS2020-Myr (250 knots). The smoothing weight is chosen by the discrepancy principle: the smoothest model with χ² ≤ number of constraints. With many mutually consistent ties, leave-one-out CV picked an over-smoothed model (χ² ≈ 200 for 47 constraints). The discrepancy choice fits all 47 constraints with χ² = 20.

**Finding:** within the Ludlow and Přídolí, the dated ties need very different zone lengths from the GTS2020 composite spacing:

| Zone | GTS2020 (Myr) | Recalibrated (Myr) |
|---|---|---|
| *F. formosus* (incl. the Bohemian *postfrequens*–*fragmentalis* interval) | 0.41 | 1.07 |
| *parultimus* + *branikensis* + *bouceki* | 1.78 | 0.64 |
| *M. perneri*–*I. transgrediens* | 1.95 | 3.30 |

- **What drives this:** the Cellon *beatus* level lies only ~0.55 Myr above the base of the Přídolí, and Lower *detortus* begins at the base of *bouceki* (Hvížďalka).
- **Status:** the result is robust within these constraints, but it rests on the identification of the bed 35 graptolites and on Bohemian–global zone equivalences.

## 6. Result (scenario A_all; Ordovician–Pragian composite)

Stage-base ages are Monte Carlo medians ± 2σ (half the 95% interval); the values below are from the 600-draw check run (the script default is 2000). "Published only" means dates plus literature durations, without the floating sets and the own durations.

| Base of | Age (Ma) ± kyr | Published only: age ± kyr | GTS2020 | Duration (Myr) ± kyr |
|---|---|---|---|---|
| Tremadocian | 487.16 ± 5175 | 487.32 ± 5090 | 486.85 ± 1530 | 9.45 ± 5253 |
| Floian | 477.71 ± 885 | 477.70 ± 856 | 477.08 ± 1200 | 6.74 ± 696 |
| Dapingian | 470.99 ± 790 | 471.02 ± 728 | 471.26 ± 1000 | 1.75 ± 1033 |
| Darriwilian | 469.26 ± 854 | 469.37 ± 779 | 469.42 ± 900 | 9.09 ± 743 |
| Sandbian | 460.15 ± 982 | 460.14 ± 907 | 458.18 ± 700 | 7.23 ± 1197 |
| Katian | 452.95 ± 762 | 453.00 ± 762 | 452.75 ± 700 | 9.89 ± 879 |
| Hirnantian | 443.09 ± 397 | 443.09 ± 334 | 445.21 ± 860 | 0.85 ± 418 |
| Rhuddanian | 442.26 ± 403 | 442.21 ± 398 | 443.07 ± 910 | 2.60 ± 522 |
| Aeronian | 439.65 ± 603 | 439.49 ± 550 | 440.49 ± 990 | 2.12 ± 664 |
| Telychian | 437.51 ± 874 | 437.21 ± 752 | 438.59 ± 1050 | 6.03 ± 896 |
| Sheinwoodian | 431.50 ± 439 | 431.72 ± 805 | 432.93 ± 1240 | 2.69 ± 190 |
| Homerian | 428.82 ± 430 | 428.78 ± 927 | 430.62 ± 1320 | 2.04 ± 458 |
| Gorstian | 426.75 ± 556 | 427.05 ± 567 | 426.74 ± 1470 | 0.78 ± 221 |
| Ludfordian | 425.97 ± 606 | 425.96 ± 856 | 425.01 ± 1530 | 2.93 ± 752 |
| Přídolí | 423.02 ± 537 | 423.08 ± 631 | 422.73 ± 1620 | 4.19 ± 511 |
| Lochkovian | 418.82 ± 600 | 418.63 ± 760 | 419.00 ± 1770 | 6.73 ± 1831 |
| Pragian | 412.12 ± 1702 | 412.22 ± 1699 | 412.40 ± 1100 | 1.67 ± 1285 |
| Emsian | 410.43 ± 1916 | 410.53 ± 1983 | 410.50 ± 1200 | – |

All 107 constraints (67 dates, 15 durations, 25 floating ties) fit at χ² = 74.2. Misfits beyond 2σ: O10 (Knock, "latest Dapingian", z = −2.8), O23 (East River Mountain, z = +2.4), O22 (z = +2.2) and the two tightest Cellon ties (|z| ≈ 2.9). The Silurian stage bases from the Aeronian upwards moved by less than 0.4 Myr compared with the previous (Katian–Pragian) run; the Hirnantian and Rhuddanian bases moved 0.64 and 0.48 Myr younger (§11).

Leaving out WNH15 (scenario B) shifts the bases of the Gorstian and Ludfordian 0.5 Myr younger; all other stage bases move by less than 0.1 Myr.

## 7. Open points

- **Homerian base:** solved by correlation through the Balticor basin model (§8); remaining weakness: one Latvian graptolite section (Ventspils D-3), and the Polish S/H depths are partly read from correlation charts.
- **Balticor v2n and v2z** differ for Ireviken to Mulde (4.06 vs 3.82 Myr). Only Mulde to Lau, where they agree, is used.
- **Polish H1k4** does not pass all age-model tests, and its GR polarity is unproven. POL1 carries ±0.45 Myr.
- **Zone placement of events:**
  - The MLCIE and Lau onset, and the Mulde base, are placed in the GTS2020 graptolite composite with position ranges. These ranges are judgement calls (`note` columns).
  - The Altajme datums carry zone positions by correlation only.
- **True composite positions:** with Sadler's O–S data set, or your own range charts, the same constraints can be used on real CONOP composite levels (`conop_run()` → `calibrate_composite(..., ties = )`) instead of the GTS2020 spline coordinate.

## 8. The Sheinwoodian/Homerian boundary (added 26 Oct 2026, revised)

**Problem.** In the Altajme record the base of the *C. lundgreni* Zone had no reliable level (bed A08, 176.7 m, low confidence). The ALT set dates the L–W boundary (431.43) and Mulde Datum 1 (= lundgreni extinction, 427.739) 3.69 Myr apart, and the base of the Homerian floated between them with ±1.5 Myr.

**Solution: three independent routes** (`inst/scripts/04_sheinwoodian_homerian_tie.R`), all expressed on the Altajme scale.

| Route | Data | Base *lundgreni* (Ma, 1σ) |
|---|---|---|
| 3. Gotland event stratigraphy | Jeppsson (1998) / Calner (2008, Fig. 3): the **Valleviken Event** sits at the top of the *rigidus–perneri* Zone = base of the *lundgreni* Zone, above the **Boge Event** (*K. walliseri* LAD) and the Lansa/Allekvia episodes. In Altajme (GPC supplement, Table S9.1, via Slite bentonites Y, L, B1 of Batchelor & Jeppsson 1999): Valleviken onset 186.60 m, Boge 197.38 m, Allekvia bentonite suite 186.8–194.3 m | 428.740 ± 0.08 |
| 1. Ventspils D-3 graptolites | Gailite et al. (1987) in Kiipli et al. (2014, Fig. 5): *C. radians* 725.9 m, first *C. lundgreni* 718.0 m; through the Balticor MR405 v2z floating time axis → Altajme 194.0–177.8 m | 428.744 ± 0.108 |
| 2. 30 Polish wells | biostratigraphic S/H depth between the Base Ireviken and Base Mulde picks; 0.667 ± 0.070 of the interval in time | 428.968 ± 0.257 |
| **Combined** | inverse-variance | **428.755 ± 0.062**, Altajme ~187 m (181–192 m, 2σ) |

**Cross-checks through the basin model**
- The Altajme Valleviken onset maps to Ventspils 720.6 m, between the first *lundgreni* (718.0) and *C. radians* (725.9); the Boge Event maps to 728.7 m, below *radians*. The Gotland event sequence and the Latvian graptolites therefore agree level by level.
- Ventspils base *parvus–nassa* (689.5 m) maps to Altajme 143.6 m = Mulde Datum 1 (144.31 m).
- U–Pb: Altajme bed L (194.28 m, Allekvia suite) is dated 428.94 ± 0.47 Ma (AJ4, Cramer et al. 2026); it is now switched on as an uppermost-Sheinwoodian date.

**Conflicting placement (not used).** In the East Baltic chitinozoan scheme (Nestor 2012) the base of *lundgreni* is drawn near the base of the *E. spongiosa* Biozone, and at Kolka a *lundgreni* fragment occurs in the upper *C. cingulata* Biozone (Loydell et al. 2010). Applied to Ventspils (spongiosa 736.4–737.1 m, cingulata 738.6–755.9 m; Kiipli et al. 2010 Table 1) this would put the boundary at 737–746 m = Altajme 210–221 m = 429.6–430.0 Ma, 0.8–1.2 Myr older than routes 1–3. It rests on one fragment and on "?"-marked chitinozoan–graptolite correlations, and contradicts both the Ventspils graptolites and the Gotland event order; Lithuanian bentonites (Šiupyliai Bentonite at the base of *lundgreni*; Kurtuvėnai 906–909 m correlated to Ventspils 714–715 m) also support the younger placement.

**Other Balticor wells.** Pavilosta-51 also has *C. radians* below the first *lundgreni* and *C. perneri* in the middle–upper *C. cingulata* Biozone (Ulst in Gailite et al. 1987, cited by Nestor 2012), but the depths are only in Gailite et al. (1987), which is not in the folders. Aizpute-41 (Loydell et al. 2003) and the Ventspils study of Loydell et al. (2005) end in the lower Sheinwoodian. The Priekule wells in Balticor (R-10…R-25) are not the Priekule core of Kaljo et al. (1997). Kolka-54 is not in Balticor.

**Consequence:** L–W → base *lundgreni* 2.68 Myr; *lundgreni* Zone 1.02 Myr (GTS2020: 2.31 and 1.58 Myr).

The tie is the ALT row "base C. lundgreni (S/H): Valleviken Event + Ventspils D-3 + Polish wells" in `silurian_astro_ties.csv`.

## 9. Extension into the Lochkovian and Pragian (added 27 Oct 2026)

**Why.** The GTS2020 graptolite composite ends at the base of the Lochkovian, so the Silurian–Devonian boundary was constrained only from below and had the widest uncertainty at the end of the model.

**What was added**
- **Composite levels** (`gts2020_silurian_boundaries.csv`): the Lochkovian and Pragian conodont-zone bases of GTS2020 (Becker et al. 2020, Fig. 22.11, read from the age scale to ±0.03 Myr), from *C. hesperius* (419.0) through *C. postwoschmidti*, *L. omoalpha*, *A. carlsi*, *A. eoeleanorae*, *A. transitans*, *A. eleanorae*, *A. trigonicus*, *A. kutscheri*, *M. pandora* β and *P. gilberti* to the base of the Pragian (*G. irregularis*, 412.4), *G. profunda*, *P. serratus* and the current base of the Emsian (*E. kitabicus*, 410.5). The x values above 419.0 are GTS2020 Devonian spline ages, which join the Ordovician–Silurian spline at the boundary.
- **Dates** (GTS2020 Table 22.2):
  - D1–D7, New York/West Virginia Helderberg Group, CA-ID-TIMS (Husson et al. 2016; McAdams et al. 2017). **Re-analysed (27 Oct 2026, see below):** placed in the *C. hesperius* Zone by their height above the Punch Kill Unconformity, not in the *C. postwoschmidti*–*L. omoalpha* interval of GTS2020.
  - D9 (Bodorkos et al. 2017; 415.6 ± 0.8; upper lower to middle Lochkovian), D10 (Parry et al. 2011; 411.5 ± 1.3; most of the Pragian), D11 (411.7 ± 1.2; lower/middle Pragian): on.
  - D8 (415.6 ± 0.8 in the lower Lochkovian): off; it conflicts with the seven New York dates by more than 2σ (GTS2020 had to inflate its error).
- **Durations** (Da Silva et al. 2016, EPSL 455:125–139; Prague Synform MS and gamma-ray): Lochkovian 7.7 ± 2.8 Myr; Pragian (to the current Emsian GSSP level) 1.7 ± 0.7 Myr, both taken as 2σ.

**Result (scenario A_all)**

| Base of | This study (Ma ± kyr) | Before the extension | GTS2020 |
|---|---|---|---|
| Lochkovian | 418.82 ± 653 (ashes re-placed, §9.1) | 418.93 ± 849 | 419.00 ± 1770 |
| Pragian | 412.09 ± 1757 | – | 412.40 ± 1100 |
| Emsian (current GSSP) | 410.39 ± 1823 | – | 410.50 ± 1200 |

- The base of the Devonian is now bracketed from both sides; it hardly moves (+30 kyr) and its uncertainty falls by ~15 %. The Přídolí remains 4.13 Myr ± 508 kyr.
- Lochkovian 6.86 Myr ± 1.85 Myr, Pragian 1.70 Myr ± 1.22 Myr.
- The lower Lochkovian is pinned by the New York dates (*C. postwoschmidti* base 417.88 ± 637 kyr); the middle and upper Lochkovian and the Pragian are constrained only by D9–D11 and the Da Silva durations, hence ±1.8–2.0 Myr. The new base Pragian is less certain than GTS2020 states (±1.1 Myr), because GTS2020 used a stiff spline through few dates.

**What would tighten it.** A floating Lochkovian astrochronology tied to the boundary (the Pod Barrandovem, Požáry and Branžovy records of Da Silva et al. 2016, or Klonk/Kosov above the boundary) entered as a tie set instead of one stage duration; and the 405-kyr ambiguity of the Pod Barrandovem record (2.5 vs 7.5 Myr in the WaverideR check of 11 Oct) has to be decided first.

### 9.1 The Helderberg ash beds and the Silurian–Devonian boundary (27 Oct 2026)

**What Husson et al. (2016) did.**
- Six ash beds dated by CA-ID-TIMS in measured sections H1–H5 (NY and WV): H2-1 418.42, H2-2 417.85, H2-3 417.73, H2-4 417.56 (Kalkberg Fm, section H2 at 9.0, 12.5, 15.1, 18.4 m), H1-1 417.68 (Kalkberg, H1 44.1 m; δ13C-correlated with H2-4), H5-1 417.22 (Corriganville Ls, WV).
- No biostratigraphy on the dated samples. The S–D boundary was put at the Klonk δ13C maximum near the **Manlius/Coeymans contact** (NY; Kleffner et al. 2009 horizon "B") and in the uppermost Keyser Ls (WV). Sections were stretched against H4 on δ13C, and a constant rate (10.7–15.3 m/Myr) was extrapolated from H2-1→H5-1 down to that level: **S–D = 421.3 ± 1.2 Ma**, i.e. ~2.9 Myr between the boundary and the oldest ash.
- The paper states that H2 "begins in the Coeymans Fm., 9 meters below the Coeymans–Kalkberg contact", so **H2-1 (9.0 m) lies at the Coeymans–Kalkberg contact**, and it describes the Coeymans as fining upward into the Kalkberg — it does not recognise the **Punch Kill Unconformity** at that contact, nor treat the H2-1/H2-2 break as a hiatus in the extrapolation.

**What McAdams et al. (2017) did.**
- Re-dated the "Kalkberg" K-bentonite (= Judds Falls Bentonite, New Scotland Fm at Cherry Valley) at 417.61 ± 0.12/0.23/0.50 Ma (Husson et al.: 417.68 from the same bed).
- Their Fig. 2 puts the best-supported S–D boundary at the **Punch Kill Unconformity** (Kleffner et al. 2009), with the Green Vedder Member of the Manlius as the lowest alternative.
- But they placed the bentonite in the "latest early to middle Lochkovian" on one Pb element assigned to *Ancyrodelloides* (identification rejected by Valenzuela-Ríos; GTS2020), which again opens ~1.5–2 Myr between boundary and ash.

**The problem.** Both placements put far too much time between the S–D boundary and the ashes:
- Husson et al. by correlating the boundary down to the Manlius/Coeymans δ13C maximum and extrapolating a constant rate across the Punch Kill Unconformity;
- McAdams et al. by the middle-Lochkovian *Ancyrodelloides* argument, although the Judds Falls bed has the same age (417.61/417.68) as H2-4 and H1-1, which sit only ~9 m above the Coeymans–Kalkberg contact (Cherry Valley has only a few metres of Kalkberg above the unconformity).

**Placement used here** (positions in the *C. hesperius* Zone, from the height above the contact at the H2 rate of ~11 m/Myr between H2-1 and H2-4):

| Date | Bed | Position |
|---|---|---|
| D1 418.42 ± 0.53 | H2-1, at the Coeymans–Kalkberg contact (Punch Kill Unconformity) | base–0.25 of *C. hesperius* (allows for time missing at the unconformity) |
| D2 417.85 ± 0.54 | H2-2, +3.5 m | 0.10–0.50 |
| D3 417.73 ± 0.53 | H2-3, +6.1 m | 0.20–0.65 |
| D4 417.56 ± 0.51 | H2-4, +9.4 m | 0.30–0.85 |
| D5 417.68 ± 0.52 | H1-1 (= H2-4 level) | 0.30–0.85 |
| D6 417.61 ± 0.50 | Judds Falls Bentonite (New Scotland Fm) | 0.30–1.0 |
| D7 417.22 ± 0.50 | H5-1, Corriganville Ls (WV), above the uppermost-Keyser boundary | 0.40 of *hesperius* – 0.50 of *postwoschmidti* |

With these positions all seven dates fit (|z| < 0.3) together with the Cellon, Kosov and Milaičiai-103 Přídolí astrochronologies, and the base of the Devonian is **418.8–419.0 Ma** (see §6), not 421.3 Ma. The ash beds directly date the lowermost Lochkovian: the oldest ash (418.42 ± 0.53) lies within ~0.4 Myr of the boundary.

## 10. Graptoloid turnover and Milankovitch grand cycles on the new time scale (27 Oct 2026)

`inst/scripts/05_graptolite_grand_cycles.R` repeats the analysis of Crampton et al. (2018, PNAS 115:5686–5691) on the recalibrated scale.

- **Data:** Dataset S1 of Crampton et al. (0.05-Myr pseudolevels, 481–419 Ma; species counts, speciations, extinctions, HMM speciation/extinction state probabilities). Their ages are the regression calibration of the Sadler et al. (2009) CONOP composite = the "Polynomial Age" columns of GTS2012 Tables 20.1/21.1 (the speciation spike at 445.33 Ma = base *A. ascensus*, the extinction spikes at 446.0–446.3 Ma = *extraordinarius*–*persculptus*).
- **Mapping:** Crampton age → composite level (GTS2012 tables) → GTS2020 zone coordinate (38 shared zone bases, `gts2012_os_composite_levels.csv`) → recalibrated age (scenario A_all, median model and 200 Monte Carlo models). Events are re-binned on an even 0.05-Myr grid; species counts and HMM state probabilities are resampled.
- **Window:** since §11, base *A. victoriae* (late Tremadocian, 481.7 Ma on the Crampton ages) to the top of the series (mid-*perneri* Zone), i.e. the whole Dataset S1 that the recalibration covers (58 shared zone bases in `gts2012_os_composite_levels.csv`). The results table below (Hirnantian–Přídolí window) is the earlier run, kept for comparison.
- **Spectral analysis:** continuous wavelet transform (WaverideR `analyze_wavelet`, Morlet ω = 8, periods 0.8–8 Myr) of the standardised HMM turnover probability; significance of the time-averaged spectrum from 1000 AR1 surrogates; the 2.6- and 1.3-Myr signals are CWT band reconstructions (`extract_signal`; Crampton's bands 0.21–0.52 and 0.53–0.90 cycles/Myr).

**Results (Hirnantian–Přídolí window)**

| Time scale | ~2.6-Myr band | ~1.3-Myr band |
|---|---|---|
| Crampton et al. 2018 calibration | 2.58 Myr, p = 0.03 | 1.55 Myr, p = 0.12 |
| Recalibrated (median model) | only 4.2 Myr, p = 0.16 | **1.64 Myr, p = 0.006** |
| Recalibrated, 200 Monte Carlo models | interior peak in 98 %; 2.84 Myr (1.97–4.45) | interior peak in 87 %; 1.41 Myr (1.13–1.85) |

- On the original calibration the Hirnantian–Silurian part of the record reproduces Crampton's ~2.6-Myr signal.
- On the recalibrated scale the Silurian is ~17 % shorter between the same levels (Hirnantian–Přídolí 23.8 instead of 28.8 Myr on the Crampton ages), and the dominant turnover cycle becomes the ~1.4–1.6-Myr band; the ~2.6-Myr band is no longer significant in the median model, and its Monte Carlo period spans 2–4.5 Myr. A 2.6-Myr cycle on the old scale would be ~2.2 Myr after a uniform 17 % compression; the recalibration is not uniform, though (relative to the Crampton ages: Aeronian 2.2 vs 2.9 Myr, Homerian 2.0 vs 3.3, Ludlow 3.8 vs 4.9, but Telychian 6.3 vs 5.8), so the old ~2.6-Myr pacing is smeared rather than shifted.
- Caveat: the Monte Carlo models include the composite-spacing warp (spacing_sd = 0.2), which by design scrambles sub-zone timing; the CWT periods of single draws therefore scatter widely. The phase relation with the astronomical solution cannot be tested (no Silurian solution for g4–g3 or s4–s3).

**Results for the full window (late Tremadocian–Přídolí)**

| Time scale | ~2.6-Myr band | ~1.3-Myr band |
|---|---|---|
| Crampton et al. 2018 calibration | **2.56 Myr, p = 0.006** | 1.45 Myr, p = 0.20 |
| Recalibrated (median model) | 3.75 Myr, p = 0.06 | **1.64 Myr, p = 0.005** |
| Recalibrated, 200 Monte Carlo models | interior peak in 100 %; 3.68 Myr (1.97–4.65) | interior peak in 94 %; 1.57 Myr (1.14–1.85) |

- On their own calibration the whole series reproduces Crampton's significant ~2.6-Myr turnover cycle.
- On the recalibrated scale the dominant, significant cycle is the ~1.6-Myr band, as in the Silurian-only window; the long-period band moves to ~3.7 Myr and is not significant at the 5 % level. The Ordovician part is stretched (Katian 9.9 Myr instead of 7.8 on the Crampton ages; Darriwilian 9.1), the Silurian compressed, so a single 2.6-Myr period cannot survive on both.

## 11. Extension into the Ordovician and what was "off"

**What was off.** In the Katian–Pragian run the oldest constraints were the four Wanhe dates of Ling et al. (2019). Below them the model was an extrapolation that just copied the GTS2020 relative spacing, and within the Hirnantian the smoothness penalty, the Hirnantian cyclostratigraphy (J3, Y1) and LG4 squeezed the *M. persculptus* Zone to **37 kyr** (base *M. extraordinarius* 443.73, base *M. persculptus* 442.86, base *A. ascensus* 442.74 Ma). Nothing older than the *complexus* Zone held the age model.

**What was added.**

- **Composite:** 31 Ordovician stage and graptolite-zone bases from the base of the Tremadocian (GTS2020 Table 20.1 spline ages; `gts2020_silurian_boundaries.csv` now has 96 rows).
- **Dates** (`silurian_dates.csv`, 84 rows):
  - the 40 Ordovician dates of GTS2020 Appendix 2 (O1–O40; CA-ID-TIMS except the Pb–Pb O1/O2 and multigrain O21/O22), positioned in the graptolite zones from their published graptolite or conodont zones (`note` column). O19 (Indian River, no fossils) stays off.
  - L16, Likhall, base *Y. crassus* (Lindskog et al. 2017).
  - **Zhang et al. 2025** (Sci. Adv. 11, eadv6788), CA-ID-TIMS from Wangjiawan and Beigong:
    - WJW01 443.62 ± 0.22, upper *pacificus*;
    - WJW02 442.66 ± 0.17, near base Hirnantian;
    - WJW03 442.18 ± 0.32, lowest *ascensus*;
    - AJB02 442.63 ± 0.21, lower *persculptus*.
- **Durations** (`silurian_durations.csv`), astrochronological, as reviewed by Sinnesael et al. 2023:
  - Floian 7.08 ± 0.405 Myr (Ma et al. 2019);
  - Dapingian 1.97 ± 0.7 and Darriwilian 8.38 ± 0.4 Myr (Zhong et al. 2018);
  - Hirnantian 1.74 ± 0.4 (Lu et al. 2019) and 1.225 Myr (Zhang et al. 2020/21), both off (same basin as J3/Y1).
- **Scenarios F and G** in script 01:
  - F drops the Hirnantian cyclostratigraphy, so the Zhang 2025 dates decide the Hirnantian;
  - G drops Ling et al. 2019.

**Result.**

| | A_all | F (no Hirnantian cyclostrat.) | G (no Ling 2019) | D (dates only) | Zhang et al. 2025 |
|---|---|---|---|---|---|
| base Katian | 452.95 ± 762 | 452.96 ± 803 | 452.97 ± 785 | 453.03 ± 650 | – |
| base Hirnantian | 443.09 ± 397 | 443.00 ± 372 | 442.98 ± 482 | 443.05 ± 328 | 442.65 |
| base Rhuddanian | 442.26 ± 403 | 442.45 ± 430 | 442.21 ± 417 | 442.27 ± 454 | 442.33 |
| Hirnantian (Myr) | 0.85 ± 418 | 0.56 ± 593 | 0.82 ± 434 | 0.79 ± 547 | 0.32 |

- The base of the Silurian is now **442.26 ± 403 kyr**, within 0.1 Myr of Zhang et al. (2025), and stable across scenarios.
- The *persculptus* Zone is 0.47 Myr long. Ling et al. (2019) and Zhang et al. (2025) fit together (all |z| < 1); once the late Katian can stretch, no interlaboratory offset is needed.
- The Katian is 9.9 Myr long (GTS2020: 7.5). The *complanatus*–*pacificus* interval moves from 449.4–448.6 to 446.2–444.3 Ma: this is where the GTS2020 spacing (no dates between the Manheim K-bentonite and the Hirnantian) was most wrong.
- The Hirnantian stays ~0.8 Myr with or without the cyclostratigraphic durations. The 0.32 Myr of Zhang et al. needs the ash beds to sit closer to the stage base than the zone ranges used here allow; the dates alone (scenario D) give 0.79 ± 547 kyr.

**Remaining tensions.**

- **Darriwilian:** with the dates only, the Darriwilian is 11.55 ± 1.7 Myr and the base Sandbian 458.43 Ma. The Zhong et al. (2018) duration of 8.38 Myr pulls the base Sandbian to 460.15 Ma and leaves O23 (upper *C. sweeti*, 458.76) 2.4σ too young. If the Yangtze Darriwilian is condensed, switch SZ3 off.
- **O10** (Knock, *C. morsus*, "latest Dapingian", 472.01) is older than the Floian dates O8/O9 and does not fit; its correlation needs checking.
- **Tremadocian:** only the Pb–Pb dates O1/O2 and O3 constrain it, so its base is uncertain by ±5.2 Myr.


## 12. Corrections to the Ludlow–Přídolí and the Katian–Lochkovian fit

Two results of the Ordovician run (§11) contradicted the Ludlow–Přídolí astrochronologies:

- **The *M. perneri*–*?transgrediens* Zone** took 3.3 of 4.2 Myr (80 %) of the Přídolí. In the Přídolí astrochronozonation (Arts et al., in review; manuscript v22) the *W. perneri*–*Sk. transgrediens* interval is about the upper half of the series, and the GTS2020 composite already spaces it at 52 %.
  - The cause was the position of two Cellon ties. Lower *Oul. el. detortus* was allowed up to the *bouceki*/*perneri* boundary. The *Sl. beatus* level was forced into the upper *bouceki* Zone. Both sit about 1 Myr above the base of the Přídolí, so the *bouceki* Zone was squeezed below them.
  - The FAD of *Oul. el. detortus* approximates the base of the *bouceki* Biozone (proposed Radotinian base; Manda et al. 2023), so this tie is now placed in *bouceki* 0–0.4.
  - The Cellon *beatus* correlation is unconfirmed (manuscript v22), so the *beatus* tie is widened to *branikensis* 0.5 – *bouceki* 1.0.
  - PER1 (base *perneri* → base Lochkovian = 2.16 ± 0.25 Myr, half of the 4324 ± 207 kyr Přídolí) encodes the half-Přídolí position.
- **The Gorstian** was 0.78 ± 221 kyr, below the minimum of Arts et al. (2024): Cellon contains 0.99 ± 0.10 Myr of Gorstian above a hiatus (*K. ortus absidata* and *Oz. bohemica longa* zones missing).
  - The *K. crassa* tie had been allowed into the latest Homerian. It is now placed in *N. nilssoni* 0.05–0.5.
  - A new tie at the Cellon Homerian–Gorstian level (19.5 m) is placed at or above the base of the Gorstian, with t = base *ploeckensis* + 0.99 Myr.
  - The *ploeckensis* tie is narrowed to *scanicus* 0.95 – *leintwardinensis* 0.15.

**Interval.** Scripts 01, 03 and 05 now fit only the Katian to Lochkovian (`gts2020_interval()`, base Katian to base Pragian), so the Silurian is bracketed by the Katian (O35–O40, Ling et al. 2019, Zhang et al. 2025) and Lochkovian (D1–D9, DS1, CEL2) constraints. The Pragian dates D10–D11 and DS2 are therefore off, and the top of the Lochkovian is poorly constrained (base Pragian ± 3.7 Myr).

**Result (A_all, 1000 Monte Carlo draws):**

- *M. perneri*–*?transgrediens* 2.28 ± 0.63 Myr = 56 % of a 4.07 ± 0.54 Myr Přídolí; *bouceki* 0.97 Myr.
- Gorstian 0.94 ± 0.23 Myr. Without the floating records and own durations (scenario C) 1.08 ± 0.84 Myr; with the dates only (D) 0.98 ± 0.77 Myr.
  - The Gorstian cannot become much longer without breaking two constraints:
    - the Balticor Mulde-to-Lau duration (BAL1, 3.456 Myr), which already fits at 3.62;
    - the upper-Homerian position of the Altajme Djupvik bentonite (426.87 Ma on the Altajme scale).
  - Within these constraints the Gorstian is about 1.0 Myr, at the Cellon minimum. The hiatus at the Cellon Homerian–Gorstian boundary is therefore short.

**Grand cycles (Katian–Přídolí window, script 05):**

| Time scale | ~2.6-Myr band | ~1.3-Myr band |
|---|---|---|
| Crampton et al. 2018 calibration | 2.55 Myr, p = 0.002 | 1.52 Myr, p = 0.10 |
| Recalibrated (median model) | 3.70 Myr, p = 0.015 | 1.34 Myr, p = 0.022 |
| Recalibrated, 200 Monte Carlo models | 2.99 Myr (1.95–4.69) | 1.51 Myr (1.13–1.85) |

### 12.1 All Cramer et al. 2026 dates, and what limits the Gorstian

**Altajme dates.** AJ5 (430.24 Ma, 231.07 m), AJ6 (430.81 Ma, 269.30 m, lowermost Högklint Fm) and AJ8 (432.49 Ma, 314.13 m, Lower Visby Fm) are now switched on, so all eight Altajme dates of Cramer et al. (2026) are used. Gotland has no graptolites at these levels, so they are placed through the Altajme astrochronology:

- AJ6 lies at 22 % and AJ5 at 44 % of the Altajme Sheinwoodian. Each position is mapped linearly onto the GTS2020 Sheinwoodian, ±15 % of the stage: AJ6 *murchisoni* 0.25 – *firmus* 0.2; AJ5 *murchisoni* 0.8 – *belophorus* 0.3.
- AJ8 lies 1.13 Myr below the base of the Sheinwoodian: *lapworthi* 0.3 – top *insectus*.

All eight fit (|z| < 0.6).

**Result (A_all, 1000 draws; χ² = 31.9 for 73 constraints).**

| Base of | Age (Ma) ± kyr |
|---|---|
| Sheinwoodian | 431.42 ± 411 |
| Homerian | 428.75 ± 395 |
| Gorstian | 426.67 ± 584 (Gorstian 0.95 ± 212 kyr) |
| Ludfordian | 425.72 ± 680 |
| Přídolí | 422.92 ± 559 |
| Lochkovian | 418.86 ± 702 |
| Rhuddanian | 442.25 ± 436 |

The *perneri*–*?transgrediens* Zone is 2.31 Myr, 57 % of the Přídolí.

**What limits the Gorstian (sensitivity tests, `run_g/gtest.R`).** Earlier text in §12 said the Balticor duration BAL1 and the Djupvik bentonite limit it. That is wrong. The tests:

| Test | Gorstian (Myr) | χ² |
|---|---|---|
| BAL1 off | 0.95 | |
| Djupvik tie off | 0.93 | |
| both off | 0.96 | |
| Djupvik, AJ1 and AJ2 off | 0.96 | |
| **Cellon CEL1 set off** | **1.32 ± 0.48** | |
| forced to 1.3 Myr | reaches 1.10 | 70.9 (vs 36.8) |
| forced to 1.73 Myr | reaches 1.32 | 81.5 |

When forced, BAL1 and Djupvik keep fitting (|z| < 0.7). The misfits grow in CEL1 (*ploeckensis* z −1.4) and, through the smoothing, at Sommerodde *griestoniensis* and Cellon Lower *detortus*.

The Gorstian is therefore set by the Cellon record alone: about 0.99 Myr from the Cellon Homerian–Gorstian level to base *ploeckensis*, with these levels placed at the bases of *N. nilssoni* and *S. leintwardinensis*. It becomes longer only if:

- the Cellon gap removes lower Gorstian as well (the missing *K. ortus absidata* and *Oz. bohemica longa* zones are upper Homerian), or
- base *ploeckensis* lies below the base of the Ludfordian.

**Grand cycles (Katian–Přídolí window).**

| Time scale | ~2.6-Myr band | ~1.3-Myr band |
|---|---|---|
| Crampton calibration | 2.55 Myr, p = 0.002 | |
| Recalibrated (median model) | 2.20 Myr, p = 0.065 | 1.69 Myr, p = 0.002 |
| Recalibrated, Monte Carlo | 2.82 (1.97–4.66) | 1.51 (1.13–1.83) |

### 12.2 Position of base *A. ploeckensis* (chart-based default)

The Cellon *ploeckensis* tie is now placed from *L. scanicus* 0.5 to *S. leintwardinensis* 0.3; before it was *scanicus* 0.95 – *leintwardinensis* 0.15.

Evidence for a base below the base of the Ludfordian:

- Manda et al. 2012 ("Integrated stratigraphy of the Ludfordian in the Prague Synform"): the upper Gorstian comprises the *K. variabilis* Interval Zone and the *A. ploeckensis* Biozone, which "may even straddle the Gorstian/Ludfordian boundary".
- Cramer et al. 2011: base *ploeckensis* is about at base *leintwardinensis*, but possibly below it.
- Walliser's zonation, as summarised by Slavík 2014, puts the zone in the Gorstian.

Evidence against (direct finds):

- Slavík 2014 (Est. J. Earth Sci. 63:305–311): the only Prague Synform occurrences lie in the *leintwardinensis*–*linearis* Zone, and "its earlier entry … is doubted".
- Spiridonov et al. 2017 (Gondwana Res. 51:272–288; citing Corriga et al. 2009): the range of *W. inflata* ends at the beginning of the *ploeckensis* Zone, in the early Ludfordian, in Sardinia.
- Štorch et al. 2014 (Palaeontology 57:1003–1043): the zone ends in the middle of the *leintwardinensis* Biozone at Požáry. This constrains only its top.

The range is therefore asymmetric: it reaches deep into *scanicus* (chart-based) but only 0.3 into *leintwardinensis*.

Result (A_all): Gorstian **1.02 ± 330 kyr** (was 0.95 ± 212); base Gorstian 426.66 ± 596 kyr; base Ludfordian 425.65 ± 745 kyr.

Gorstian in the other scenarios: B 1.09, C 1.09, D 0.96, F 1.04, G 1.03 Myr.

Grand cycles (Katian–Přídolí window, this run):

| Band | Period (Myr) | p |
|---|---|---|
| ~2.6-Myr band | 3.68 | 0.001 |
| ~1.3-Myr band | 1.71 | 0.026 |

The long-period peak jumps between ~2.2 and ~3.7 Myr from run to run with small changes in the Ludlow age model, so the period of that band is not robust; the ~1.7-Myr peak is stable.
