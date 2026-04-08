# QTL Scan Analysis

This folder contains a reproducible QTL mapping workflow built from the original script and data files in this repository.

## What This Analysis Produces

The main analysis report is generated from:

- `qtl-scan-results.Rmd`

Rendered outputs:

- `qtl-scan-results.md` (GitHub-friendly report)
- `qtl-scan-results.html` (local preview)
- `qtl-scan-results_files/figure-gfm/` (plots used by the markdown report)

## Data Inputs

The report can run on one of three datasets by setting `cross_choice` in the Rmd:

- `P1_QTLscan/`
- `P2_QTLscan/`
- `composit_QTLscan/`

Each dataset uses MapQTL-format files:

- genotype file (`*_geno.txt`)
- map file (`*_map.txt`)
- phenotype file (`PCG_pheno.txt`)

## Analysis Workflow

The report performs the following steps:

1. Load MapQTL genotype, map, and phenotype files with `qtl::read.cross()`.
2. Clean known phenotype formatting issues on-the-fly before import.
3. Compute genotype probabilities (`calc.genoprob`).
4. Run interval mapping (`scanone`, method = HK) for all valid numeric traits.
5. Extract top LOD peaks by trait.
6. Plot genome-wide LOD profiles for traits with stronger peaks.
7. Optionally run permutation testing for the top trait and overlay threshold lines.

## Requirements

R packages:

- qtl
- rmarkdown
- knitr

On Ubuntu, you can install with:

```bash
sudo apt-get update
sudo apt-get install -y r-base r-cran-qtl r-cran-rmarkdown r-cran-knitr
```

## How To Run

From this folder:

```bash
Rscript -e 'rmarkdown::render("qtl-scan-results.Rmd", output_format="github_document")'
```

This regenerates:

- `qtl-scan-results.md`
- `qtl-scan-results.html`
- updated plot images under `qtl-scan-results_files/`

## Configuration

In `qtl-scan-results.Rmd`, update these parameters:

- `cross_choice`: one of `"P1"`, `"P2"`, `"composite"`
- `top_n_traits`: number of traits to visualize
- `lod_floor`: minimum LOD used to define stronger peaks
- `run_permutation`: toggle permutation section
- `n_perm`: number of permutations when enabled

## Notes on Reproducibility

- The report avoids interactive file selection and uses fixed relative paths.
- The phenotype parser includes a cleanup step for known merged-header/merged-value formatting artifacts in the provided phenotype files.
- Results are deterministic given the same data and settings (except where permutation is enabled; set a random seed in the Rmd if strict reproducibility of permutation values is needed).
