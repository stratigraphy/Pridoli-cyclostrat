published_constraints_S30.csv
Supplementary Table S30 of "A global astrochronozonation for the Silurian Pridoli Series"
(Arts and Da Silva). 45 rows, sorted by age.

The published geological constraints on the Earth-Moon distance and the length of day
plotted in Figure 11e, f, plus this study's own estimate.

COLUMNS
  set           provenance group:
                  cyclo22    cyclostratigraphic points used by Farhat et al. (2022) to fit
                             their tidal model (their tables D.1, D.2)
                  post2022   studies published after Farhat et al. (2022), or earlier
                             studies they did not use
                  rhythmite  tidal rhythmite and tidalite estimates
                  this_study Cellon section, this paper
  age_ma        age of the constraint, Ma
  a_RE          Earth-Moon distance, in Earth radii
  a_sd          1 sigma on a_RE (blank where the source gives none)
  lod_h         length of the solar day, hours
  lod_sd        1 sigma on lod_h
  k_arcsec      precession constant, arcsec/yr (blank where not reported or not applicable)
  k_sd          1 sigma on k_arcsec
  observable    the quantity the study actually measured. Cyclostratigraphy measures a
                precession frequency; tidal rhythmites measure a number of days or months.
                Everything else in the row is derived from that measurement through a model.
  converted_by  who performed the conversion from the observable to a_RE and lod_h. A row
                converted by a different author than the one in "reference" means the
                original study reported only the observable.
  site          section, core or locality
  reference     source publication

NOTES
  Uncertainties are 1 sigma throughout. Where a source reports asymmetric bounds, the
  larger half-width is used.
  Rows beyond about 560 Ma lie outside the interval plotted in Figure 11e, f and are
  retained for completeness.
  The Zeeden et al. (2023) rows are the eight sub-datasets of their table 1, converted
  through the implementation described in Supplementary Section S2 rather than taken as
  published, and are flagged as such by "converted_by".
  The this_study row is the Cellon inversion of Section 4.11: a = 57.43 R_E
  (95% interval 57.24-57.65), length of day 21.60 h (21.45-21.78). The tabulated sigma is
  a quarter of the 95% interval width. The precession constant, 20.82 kyr
  (20.53-21.17), is given as a period in the text and is left blank here because the
  column is in arcsec/yr.
