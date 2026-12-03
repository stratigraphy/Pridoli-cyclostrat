published_constraints_S30.csv
Supplementary Table S30 of "An astrochronozonation for the Silurian Pridoli Series"
(Arts et al.). 83 rows, sorted by age.

The published geological constraints on the precession constant k, Earth-Moon distance
and length of solar day plotted in Supplementary Figure S6e, f, plus Pre-Phanerozoic
records, Zeeden et al. (2023) sub-datasets, and this study's Cellon estimate at 421 Ma.

COLUMNS
  set           provenance group:
                  cyclo22      cyclostratigraphic points used by Farhat et al. (2022, table D.1)
                  rhythmite    tidal rhythmite and tidalite estimates (Farhat et al. 2022, table D.2)
                  wu2024       Phanerozoic-Ediacaran TimeOptBMCMC compilation of Wu et al. (2024,
                               Science Advances 10, eado2412; 34 records, including lower-Silurian
                               Paslek at 435 Ma and Lochkovian Pod Barrandovem at 405 Ma)
                  post2022     other studies published since Farhat et al. (2022), including
                               Zhang et al. (2022), Zhou et al. (2022, 2024), De Vleeschouwer et al. (2023),
                               Eulenfeld and Heubeck (2023), Shi et al. (2023), Zeeden et al. (2023,
                               Devonian synthesis), Huang et al. (2024), Fan et al. (2026), Ge et al. (2026),
                               and Lantink et al. (2026)
                  zeeden23_sub eight individual Devonian sub-intervals of Zeeden et al. (2023, table 1)
                               retained for provenance (their combined synthesis is in post2022)
                  this_study   Cellon section, this paper (421 Ma)
  age_ma        age of the constraint, Ma
  a_RE          Earth-Moon distance, in Earth radii
  a_sd          1 sigma on a_RE (NA where the source gives none)
  lod_h         length of the solar day, hours
  lod_sd        1 sigma on lod_h
  k_arcsec      precession constant (luni-solar precession frequency), arcsec/yr
  k_sd          1 sigma on k_arcsec
  observable    the quantity the study actually measured
  converted_by  who performed the conversion from the observable to a_RE and lod_h
  site          section, core or locality
  reference     source publication

NOTES
  Uncertainties are 1 sigma throughout. Where a source reports asymmetric bounds, the
  larger half-width is used.
  Rows beyond 560 Ma lie outside the Phanerozoic interval plotted in Fig. S6e, f and are
  retained in Table S30 for completeness.
  The this_study row is the Cellon four-term multiplet inversion of Supplementary Section S7:
  k = 62.25 arcsec/yr (95% formal interval 61.21-63.13 arcsec/yr; axial precession period
  2*pi/k = 20.82 kyr, 20.53-21.17 kyr), Earth-Moon distance a = 57.43 R_E (57.24-57.65 R_E),
  length of solar day 21.60 h (21.45-21.78 h). Tabulated 1-sigma values are one quarter of
  the formal 95% Monte Carlo interval width.
