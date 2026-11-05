# Enteric viruses in Irish oysters (SaV)

Data, analysis code, figures and manuscript files for:

> Fitzpatrick AH, Rupnik A, Devilly L, Fahy J, Doré W, Keaveney S. *Enteric viruses in Irish oysters: the interplay of treatment, geographical location and seasonality.* Manuscript prepared for *Food and Environmental Virology*.

Oysters were sampled from production areas (PA) and end-product (EP) batches at seven Irish shellfisheries between April 2017 and March 2018 (428 samples: 230 EP, 198 PA). Norovirus genogroups I and II (NoV GI, NoV GII), sapovirus (SaV) and hepatitis A virus (HAV) were quantified by RT-qPCR following ISO 15216-1:2017. HAV was not detected. The work was funded by the Department of Agriculture, Food and the Marine (DAFM) under the FoVIRA project.

## Repository layout

| Folder / file | Contents |
|---|---|
| `data/rawdata/rawdata020419.xlsx` | Raw RT-qPCR results (one row per sample) |
| `data/DL_clean.csv` | Cleaned long-format data used for the manuscript (one row per sample and virus) |
| `data/clean.csv` | Alternative cleaned version of the data (censoring bound set to 100 gc/g rather than 50 gc/g) |
| `scripts/` | R and Python analysis scripts (see below) |
| `results/` | Output tables from the R scripts |
| `figures/` | `Fig1.png`–`Fig5.png` (manuscript figures, 300 dpi), `figures/source/` (R-generated panels of Fig. 5) and earlier exploratory plots |
| `bibliography/oysters_fev.bib` | BibTeX file for the references cited in the manuscript (`references.bib` files are the larger working libraries) |
| `paper/` | Manuscript: Word version, LaTeX version (`paper/latex/`) and supplementary material (`paper/supplementary/`) |

### Columns in `data/DL_clean.csv`

`lab_number` sample ID; `date` date sampled; `organisation` shellfishery; `product_type` End product or Production area; `depurated`; `treatment` (1 = EP, 0 = PA); `variable` (NoV_GI, NoV_GII, SaV); `status` censored (TRUE/FALSE); `left`, `right` lower and upper bounds of the result (positive results below the limit of quantification have `left` = 0 and `right` = ½ LOQ: 50 gc/g for NoV, 81.5 gc/g for SaV); `detected` measured value (gc/g); `positive` (1/0). The concentration used in the analyses is `right`.

## Reproducing the manuscript

Run from the repository root (the RStudio project is `SaV.Rproj`).

1. `scripts/DLclean.R` – raw Excel file to `data/DL_clean.csv` (applies the half-LOQ substitution).
2. `scripts/statistics.R` – Shapiro-Wilk, Wilcoxon, Kruskal-Wallis, proportion tests, Kendall correlations, PAM clustering with t-SNE, FAMD. Writes to `results/` and `figures/`.
3. `scripts/monthly-stats.R` – monthly prevalence and summary statistics.
4. `python3 scripts/make_figures.py` – manuscript Figs 1–5 (`figures/Fig1.png`–`Fig5.png`). Fig. 5 joins the two R plots in `figures/source/`. Colours are consistent throughout: EP red, PA blue.
5. `python3 scripts/make_supplement.py` – supplementary Tables S1–S11 (`paper/supplementary/`).

R packages used: tidyverse, readxl, janitor, data.table, zoo, ggpubr, ggsci, broom, corrr, cluster, Rtsne, FactoMineR, factoextra, reshape2, cowplot. Python (3.10+): pandas, numpy, scipy, matplotlib, pillow, python-docx.

Other scripts in `scripts/` (for example `compare-substitution.R`, `NADA.R`, `Envstats.R`, `IcenReg_sav.R`, `fitdistrplus.R`) are exploratory analyses of methods for left-censored data and are not part of the manuscript.

### Note on the proportion tests

The PA versus EP proportion tests in `scripts/statistics.R` previously used hand-typed counts, some of which were transposed. They are now computed directly from the data, and the results are in `results/prop_test_prevalence_treatment.csv` (previously `fisher_prevalence_treatment.csv`; the test is a one-sided two-sample test for equality of proportions, not Fisher's exact test).

## Manuscript files (`paper/`)

- `enteric_viruses_irish_oysters_FEV.docx` – Word manuscript formatted for *Food and Environmental Virology*.
- `latex/` – LaTeX version for the Springer Nature template (`main.tex`, `oysters_fev.bib`, `figures/`). Add `sn-jnl.cls` and `sn-basic.bst` from the [Springer Nature LaTeX author support page](https://www.springernature.com/gp/authors/campaigns/latex-author-support) to compile. See `paper/latex/README.md`.
- `supplementary/Online_Resource_1.docx` – supplementary Tables S1–S11; the same tables are in `supplementary/tables/` as CSV files.
- `paper.Rmd`, `draft1.docx`, `draft2.docx` – earlier drafts.

## Data availability and citation

The data and code will be made public when the manuscript is submitted, and a Zenodo archive (DOI to be added here) will accompany the article.

## Contact

Amy H. Fitzpatrick, UCD School of Veterinary Medicine, University College Dublin.
