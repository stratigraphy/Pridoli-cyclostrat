# Pridoli-cyclostrat — An Astrochronozonation for the Silurian Přídolí Series

**Authors:** Michiel Arts, Carlo Corradini, Jiří Frýda, Sigitas Radzevičius, Andrej Spiridonov, Nina Wichern, and Anne-Christine Da Silva  
**Target journal:** *Newsletters on Stratigraphy*

This repository contains the complete, self-contained analytical code, input datasets, recalibrated biostratigraphic/astrochronological tables, and vector/raster figures for **"An astrochronozonation for the Silurian Přídolí Series"**.

---

## Repository Structure

```text
Pridoli-cyclostrat/
├── Pridoli_analysis.R         # Single end-to-end R script reproducing every analysis, table, and figure
├── Pridoli_analysis.Rproj     # RStudio project file (sets working directory automatically)
├── R/                         # Standalone helper script (composite_recalibration.R; sourced automatically)
├── data/                      # All input proxy, chemostratigraphic, biostratigraphic, and astronomical series
├── tables/                    # Generated Main Tables 1–7 and Supplementary Tables S9–S47 (CSV & XLSX)
├── conop_pridoli/
│   └── conop_pridoli_output/  # Scenario P1–P5 recalibration tables, constraint fits, and diagnostic PDFs
├── figures/                   # Main Figures 1–11 and Supplementary Figures S1–S9 (editable PDF + 300-dpi PNG)
├── saved_results/
│   └── legacy_tables/         # Superseded pre-CONOP single-anchor summary tables retained for provenance
├── .zenodo.json               # Zenodo archive metadata
├── CITATION.cff               # Citation File Format metadata
└── LICENSE                    # GNU General Public License v3.0 (code)
```

> **Note on Figure 1:** `figures/Fig01_location_stratigraphy.pdf` (and `.png`/`.tif`) is a drafted location, palaeogeographic, and lithostratigraphic overview figure; `Fig02`–`Fig11` and `FigS1`–`FigS9` are generated programmatically by `Pridoli_analysis.R`.

---

## Reproducing All Results

### Requirements
* **R ≥ 4.1** (tested on R 4.4.x)
* CRAN packages: `astrochron`, `WaverideR` (≥ 0.6.0), `readxl`, `scico`, `matrixStats`, `dtw`, `DescTools`, `openxlsx` (and optionally `writexl`).
* **No custom R packages required:** the monotone piecewise-linear composite recalibration solver is included directly as plain R code in `R/composite_recalibration.R` and sourced automatically by `Pridoli_analysis.R`.

### Running the workflow
Open `Pridoli_analysis.Rproj` in RStudio, or run from the repository root in a terminal:

```bash
Rscript -e "source('Pridoli_analysis.R', encoding = 'UTF-8')"
```

* **Runtime:** A full top-to-bottom run from raw input files takes ~1.5–2.5 hours on a multi-core workstation (dominated by scoring the 183-member age-model population in Section 7 and the 10,000-draw Monte Carlo CONOP recalibration across scenarios `P1`–`P5`).
* **Large intermediate `.rds` / `.RData` caches:** All final CSV/XLSX tables (including the 122,500-row `TableS18` and `TableS19` ensemble grids) and all PDF/PNG figures are already included in `tables/`, `conop_pridoli/conop_pridoli_output/`, and `figures/`. Raw intermediate R binary caches (`saved_results/*.rds` and `pridoli_recalibration_results.rds`, >100 MB) are regenerated automatically by running `Pridoli_analysis.R` (and can also be archived in a companion Zenodo cache record if fast checkpoint reloading is desired).

---

## Data Provenance & Licences

* **Code (`Pridoli_analysis.R`, `R/composite_recalibration.R`):** Distributed under **GPL-3.0-or-later** (`LICENSE`).
* **Input datasets (`data/`):**
  * **Milaičiai-103 core proxies, $\delta^{13}\text{C}_{\text{carb}}$, and conodont counts:** Spiridonov et al. (2020), Mendeley Data, <https://doi.org/10.17632/sdnmmd4gzh.3> (**CC BY-NC 4.0** — non-commercial reuse terms apply to those source files).
  * **Cellon section induration & zones:** Walliser (1964); Corradini et al. (2015a); Arts et al. (2024), <https://doi.org/10.3389/feart.2024.1357751> (**CC BY 4.0**).
  * **Klonk core & GSSP magnetic susceptibility and Klonk/Požáry $\delta^{13}\text{C}_{\text{carb}}$:** Re-digitised from Crick et al. (2001) and Buggisch & Mann (2004).
  * **Appalachian Helderberg $\delta^{13}\text{C}_{\text{carb}}$:** Husson et al. (2016, Table S5), <https://doi.org/10.1016/j.epsl.2015.11.044>.
  * **Graptoloid species-level CONOP composite:** Crampton et al. (2026), Dryad, <https://doi.org/10.5061/dryad.vx0k6dk71> (**CC0 1.0**).
  * **Astronomical & Earth–Moon reference models:** Laskar et al. (2004, `La04gisi.csv`) and Farhat et al. (2022, `AstroGeo22.txt`).
