# Enteric viruses in Irish oysters

Analysis code, figures and manuscript files for:

> Fitzpatrick AH, Rupnik A, Devilly L, Fahy J, Doré W, Keaveney S. *Enteric viruses in Irish oysters: the interplay of treatment, geographical location and seasonality.* Manuscript prepared for *Food and Environmental Virology*.

Oysters were sampled from production areas (PA) and end-product (EP) batches at seven Irish shellfisheries between April 2017 and March 2018 (428 samples: 230 EP, 198 PA). Norovirus genogroups I and II (NoV GI, NoV GII), sapovirus (SaV) and hepatitis A virus (HAV) were quantified by RT-qPCR following ISO 15216-1:2017. HAV was not detected. The work was funded by the Department of Agriculture, Food and the Marine (DAFM) under the FoVIRA project (FIRM 15F724).

## Repository layout

| Folder / file | Contents |
|---|---|
| `scripts/` | R and Python analysis scripts used for the manuscript |
| `results/` | Output tables from the R scripts |
| `figures/` | `Fig1.png`–`Fig5.png` (manuscript figures, 300 dpi) and `figures/source/` (R-generated panels of Fig. 5) |
| `bibliography/oysters_fev.bib` | BibTeX file for the references cited in the manuscript |
| `paper/` | Manuscript: Word version, LaTeX version (`paper/latex/`) and supplementary material (`paper/supplementary/`) |

## Datasets (Zenodo)

The anonymized datasets (`DL_clean.csv`, `clean.csv`) are deposited on Zenodo at <https://zenodo.org/records/24974890>. The raw laboratory Excel export is withheld to protect producer confidentiality and internal laboratory records. To reproduce the analyses, download `DL_clean.csv` from Zenodo into a local `data/` directory (`data/DL_clean.csv`).

### Columns in `DL_clean.csv`

`lab_number` anonymized sample ID (`FoVIRA_001`–`FoVIRA_428`); `date` date sampled; `organisation` anonymized shellfishery (`Shellfishery_1`–`Shellfishery_7`); `product_type` End product or Production area; `depurated`; `treatment` (1 = EP, 0 = PA); `variable` (NoV_GI, NoV_GII, SaV); `status` censored (TRUE/FALSE); `left`, `right` lower and upper bounds of the result (positive results below the limit of quantification have `left` = 0 and `right` = ½ LOQ: 50 gc/g for NoV, 81.5 gc/g for SaV); `detected` measured value (gc/g); `positive` (1/0). The concentration used in the analyses is `right`.

## Reproducing the manuscript

Run from the repository root (the RStudio project is `SaV.Rproj`) after placing `DL_clean.csv` from Zenodo in `data/`:

1. (`scripts/DLclean.R` – cleaning and anonymization script used on the confidential raw laboratory export to generate `data/DL_clean.csv`.)
2. `scripts/statistics.R` – Shapiro-Wilk, Wilcoxon, Kruskal-Wallis, proportion tests, Kendall correlations, PAM clustering with t-SNE, FAMD. Writes to `results/` and `figures/`.
3. `scripts/monthly-stats.R` – monthly prevalence and summary statistics.
4. `python3 scripts/make_figures.py` – manuscript Figs 1–5 (`figures/Fig1.png`–`Fig5.png`). Fig. 5 joins the two R plots in `figures/source/`. Colours are consistent throughout: EP red, PA blue.
5. `python3 scripts/make_supplement.py` – supplementary Tables S1–S11 (`paper/supplementary/`).

R packages used: tidyverse, readxl, janitor, data.table, zoo, ggpubr, ggsci, broom, corrr, cluster, Rtsne, FactoMineR, factoextra, reshape2, cowplot. Python (3.10+): pandas, numpy, scipy, matplotlib, pillow, python-docx.

### Note on the proportion tests

The PA versus EP proportion tests in `scripts/statistics.R` compute counts directly from the data, and the results are in `results/prop_test_prevalence_treatment.csv` (one-sided two-sample test for equality of proportions).

## Manuscript files (`paper/`)

- `enteric_viruses_irish_oysters_FEV.docx` – Word manuscript formatted for *Food and Environmental Virology*.
- `latex/` – LaTeX version for the Springer Nature template (`main.tex`, `oysters_fev.bib`, `figures/`). Add `sn-jnl.cls` and `sn-basic.bst` from the [Springer Nature LaTeX author support page](https://www.springernature.com/gp/authors/campaigns/latex-author-support) to compile. See `paper/latex/README.md`.
- `supplementary/Online_Resource_1.docx` – supplementary Tables S1–S11; the same tables are in `supplementary/tables/` as CSV files.

## Contact

- Corresponding author: Sinéad Keaveney (sinead.keaveney@marine.ie), Marine Institute, Rinville, Oranmore, Co. Galway, Ireland.
- Code & repository: Amy H. Fitzpatrick, UCD School of Veterinary Medicine, University College Dublin.

