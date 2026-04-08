QTL Scan Report
================
Generated from qtl-scan data
2016-01-15

- [Overview](#overview)
- [Setup](#setup)
- [Input Files](#input-files)
- [Load Cross Data](#load-cross-data)
- [Preprocessing](#preprocessing)
- [Genome Scans Across Traits](#genome-scans-across-traits)
- [LOD Profiles For Traits With Strong
  Peaks](#lod-profiles-for-traits-with-strong-peaks)
- [Example Permutation Threshold (Top
  Trait)](#example-permutation-threshold-top-trait)

## Overview

This report reproduces a streamlined QTL scan workflow from `qtl-scan.R`
using the files in this repository.

It performs:

1.  Data import from the MapQTL-format genotype/map/phenotype files.
2.  Genotype probability calculation.
3.  Interval mapping (`scanone`, Haley-Knott).
4.  Peak extraction for each mapped trait.
5.  Visualization of genome-wide LOD profiles for high-signal traits.

## Setup

``` r
# Choose one: "P1", "P2", "composite"
cross_choice <- "P1"

# Analysis controls
scan_step <- 1
error_prob <- 0.01
top_n_traits <- 6
lod_floor <- 3.0

# Optional permutation test for the top trait
run_permutation <- TRUE
n_perm <- 200
```

## Input Files

``` r
get_cross_files <- function(choice = c("P1", "P2", "composite")) {
  choice <- match.arg(choice)
  base <- switch(
    choice,
    P1 = "P1_QTLscan",
    P2 = "P2_QTLscan",
    composite = "composit_QTLscan"
  )

  list(
    genfile = file.path(base, switch(choice,
      P1 = "PCG_P1_geno.txt",
      P2 = "PCG_P2_geno.txt",
      composite = "PCG_composit_geno.txt"
    )),
    mapfile = file.path(base, switch(choice,
      P1 = "PCG_P1_map.txt",
      P2 = "PCG_P2_map.txt",
      composite = "PCG_composit_map.txt"
    )),
    phefile = file.path(base, "PCG_pheno.txt")
  )
}

clean_mapqtl_pheno <- function(phefile) {
  lines <- readLines(phefile, warn = FALSE)
  if (length(lines) < 5) {
    stop("Phenotype file seems too short: ", phefile)
  }

  # Fix merged header tokens like "D32016_LL" and "D32017_LL".
  lines[5] <- gsub("(D3)([0-9]{4}[_[:alnum:]]+)", "\\1 \\2", lines[5], perl = TRUE)

  # Keep ntrt in sync with the parsed header width.
  hdr_tokens <- strsplit(trimws(lines[5]), "[[:space:]]+")[[1]]
  lines[2] <- paste0("ntrt=", length(hdr_tokens))

  # Fix merged numeric values like "226.6251.698752741" -> "226.625 1.698752741".
  # Apply repeatedly in case a line contains multiple merged boundaries.
  for (i in 6:length(lines)) {
    prev <- ""
    cur <- lines[i]
    while (!identical(prev, cur)) {
      prev <- cur
      cur <- gsub("([0-9]\\.[0-9]{3,})(?=[0-9]\\.)", "\\1 ", cur, perl = TRUE)
    }
    lines[i] <- cur
  }

  tmp <- tempfile(pattern = "pcg_pheno_clean_", fileext = ".txt")
  writeLines(lines, tmp)
  tmp
}

files <- get_cross_files(cross_choice)
files
```

    ## $genfile
    ## [1] "P1_QTLscan/PCG_P1_geno.txt"
    ## 
    ## $mapfile
    ## [1] "P1_QTLscan/PCG_P1_map.txt"
    ## 
    ## $phefile
    ## [1] "P1_QTLscan/PCG_pheno.txt"

``` r
missing_files <- files[!file.exists(unlist(files))]
if (length(missing_files) > 0) {
  stop("Missing input files: ", paste(names(missing_files), collapse = ", "))
}
```

## Load Cross Data

``` r
phefile_clean <- clean_mapqtl_pheno(files$phefile)

pcg <- read.cross(
  format = "mapqtl",
  genfile = files$genfile,
  phefile = phefile_clean,
  mapfile = files$mapfile
)
```

    ##  --Read the following data:
    ##  Number of individuals:  63 
    ##  Number of markers:  1522 
    ##  Number of phenotypes:  28 
    ##  --Cross type: 4way

``` r
pcg <- jittermap(pcg)

cat("Individuals:", nind(pcg), "\n")
```

    ## Individuals: 63

``` r
cat("Chromosomes:", nchr(pcg), "\n")
```

    ## Chromosomes: 20

``` r
cat("Phenotypes:", ncol(pcg$pheno), "\n")
```

    ## Phenotypes: 28

``` r
ok_plot <- TRUE
tryCatch(
  {
    plot(pcg, main = paste("Marker map:", cross_choice))
  },
  error = function(e) {
    ok_plot <<- FALSE
  }
)

if (!ok_plot) {
  chr_counts <- nmar(pcg)
  barplot(
    chr_counts,
    las = 2,
    ylab = "Number of markers",
    main = paste("Marker counts by chromosome:", cross_choice),
    cex.names = 0.8
  )
}
```

![](qtl-scan-results_files/figure-gfm/map-overview-1.png)<!-- -->

## Preprocessing

``` r
pcg_prob <- calc.genoprob(
  pcg,
  step = scan_step,
  error.prob = error_prob
)

pheno_is_numeric <- vapply(pcg_prob$pheno, is.numeric, logical(1))
pheno_cols <- which(pheno_is_numeric)

is_valid_trait <- function(x) {
  x <- x[!is.na(x)]
  length(x) >= 10 && stats::sd(x) > 0
}

pheno_cols <- pheno_cols[vapply(pcg_prob$pheno[pheno_cols], is_valid_trait, logical(1))]

if (length(pheno_cols) == 0) {
  stop("No numeric phenotype columns were found for QTL scanning.")
}

pheno_names <- colnames(pcg_prob$pheno)
if (is.null(pheno_names)) {
  pheno_names <- paste0("Trait_", seq_len(ncol(pcg_prob$pheno)))
}

data.frame(
  pheno_col = pheno_cols,
  trait = pheno_names[pheno_cols],
  row.names = NULL
)
```

    ##    pheno_col      trait
    ## 1          1         nr
    ## 2          2   2016_DOY
    ## 3          3    2016_wt
    ## 4          4    2016_TN
    ## 5          5    2016_TL
    ## 6          6    2016_PN
    ## 7          7    2016_D1
    ## 8          8    2016_D2
    ## 9          9    2016_D3
    ## 10        10    2016_LL
    ## 11        11   2017_DOY
    ## 12        12    2017_wt
    ## 13        13    2017_TN
    ## 14        14    2017_TL
    ## 15        15    2017_PN
    ## 16        16    2017_D1
    ## 17        17    2017_D2
    ## 18        18    2017_D3
    ## 19        19    2017_LL
    ## 20        20 2years_DOY
    ## 21        21  2years_wt
    ## 22        22  2years_TN
    ## 23        23  2years_TL
    ## 24        26  2years_D2
    ## 25        27  2years_D3
    ## 26        28  2years_LL

## Genome Scans Across Traits

``` r
scan_list <- lapply(pheno_cols, function(i) {
  out <- tryCatch(
    scanone(pcg_prob, pheno.col = i, method = "hk"),
    error = function(e) NULL
  )
  if (is.null(out) || nrow(out) == 0) {
    return(NULL)
  }
  list(
    pheno_col = i,
    trait = pheno_names[i],
    out = out
  )
})

scan_list <- Filter(Negate(is.null), scan_list)

if (length(scan_list) == 0) {
  stop("No valid trait scans were produced. Check phenotype formatting and trait columns.")
}

peak_table <- do.call(rbind, lapply(scan_list, function(out) {
  lod_col <- 3
  idx <- which.max(out$out[, lod_col])
  data.frame(
    pheno_col = out$pheno_col,
    trait = out$trait,
    chr = as.character(out$out$chr[idx]),
    pos_cM = out$out$pos[idx],
    max_lod = out$out[idx, lod_col],
    stringsAsFactors = FALSE
  )
}))

peak_table <- peak_table[order(peak_table$max_lod, decreasing = TRUE), ]
row.names(peak_table) <- NULL
peak_table
```

    ##    pheno_col      trait     chr    pos_cM  max_lod
    ## 1         20 2years_DOY  group6 15.127007 7.610390
    ## 2          2   2016_DOY  group6 15.127007 7.322557
    ## 3         21  2years_wt  group8 33.734041 6.747627
    ## 4          7    2016_D1  group2 22.000000 5.695690
    ## 5         11   2017_DOY  group6 15.127007 5.249842
    ## 6         14    2017_TL group12 25.911008 4.965732
    ## 7         22  2years_TN  group8 24.222025 4.891767
    ## 8          6    2016_PN group17 43.407033 4.764946
    ## 9         13    2017_TN  group8 44.568069 4.499642
    ## 10        12    2017_wt  group8 21.647021 4.475173
    ## 11         3    2016_wt  group8 18.253018 4.463578
    ## 12         4    2016_TN  group8 18.253018 4.084288
    ## 13        28  2years_LL  group2  5.578003 3.795791
    ## 14        26  2years_D2  group2 21.795016 3.458500
    ## 15        27  2years_D3  group3 85.441129 3.406124
    ## 16         9    2016_D3 group15 21.581011 3.383748
    ## 17        10    2016_LL  group2 89.894096 3.352712
    ## 18        23  2years_TL  group4 77.469090 3.249628
    ## 19        19    2017_LL  group2 21.000000 3.224272
    ## 20        16    2017_D1 group20 24.672019 3.121121
    ## 21         5    2016_TL group11 78.187067 3.082132
    ## 22        15    2017_PN group19 42.318022 3.075453
    ## 23        17    2017_D2  group7 81.000000 3.051564
    ## 24         8    2016_D2  group2 22.293017 3.038915
    ## 25        18    2017_D3 group16 47.000000 2.840021
    ## 26         1         nr group13 89.000051 2.785311

``` r
top_peaks <- subset(peak_table, max_lod >= lod_floor)

if (nrow(top_peaks) == 0) {
  top_peaks <- head(peak_table, min(top_n_traits, nrow(peak_table)))
} else {
  top_peaks <- head(top_peaks, min(top_n_traits, nrow(top_peaks)))
}

knitr::kable(
  top_peaks,
  digits = 3,
  caption = paste0(
    "Traits with reasonable peak signal (LOD >= ",
    lod_floor,
    ", top ",
    top_n_traits,
    " shown)"
  )
)
```

| pheno_col | trait      | chr     | pos_cM | max_lod |
|----------:|:-----------|:--------|-------:|--------:|
|        20 | 2years_DOY | group6  | 15.127 |   7.610 |
|         2 | 2016_DOY   | group6  | 15.127 |   7.323 |
|        21 | 2years_wt  | group8  | 33.734 |   6.748 |
|         7 | 2016_D1    | group2  | 22.000 |   5.696 |
|        11 | 2017_DOY   | group6  | 15.127 |   5.250 |
|        14 | 2017_TL    | group12 | 25.911 |   4.966 |

Traits with reasonable peak signal (LOD \>= 3, top 6 shown)

## LOD Profiles For Traits With Strong Peaks

``` r
par(mfrow = c(ceiling(nrow(top_peaks) / 2), 2), mar = c(3.5, 3.5, 2.5, 1))

for (i in seq_len(nrow(top_peaks))) {
  ph_col <- top_peaks$pheno_col[i]
  trait_name <- top_peaks$trait[i]
  out <- scan_list[[which(vapply(scan_list, function(x) x$pheno_col, integer(1)) == ph_col)]]$out

  plot(
    out,
    ylab = "LOD",
    main = paste0("Trait: ", trait_name)
  )
  abline(h = lod_floor, lty = 2, col = "gray40")
}
```

![](qtl-scan-results_files/figure-gfm/lod-profiles-1.png)<!-- -->

## Example Permutation Threshold (Top Trait)

``` r
if (run_permutation) {
  best_trait_col <- top_peaks$pheno_col[1]
  best_trait_name <- top_peaks$trait[1]

  operm <- scanone(
    pcg_prob,
    pheno.col = best_trait_col,
    method = "hk",
    n.perm = n_perm
  )

  thresh_05 <- summary(operm, alpha = 0.05)
  thresh_10 <- summary(operm, alpha = 0.10)

  cat("Top trait:", best_trait_name, "(column", best_trait_col, ")\n")
  cat("Permutation threshold alpha=0.10:", thresh_10, "\n")
  cat("Permutation threshold alpha=0.05:", thresh_05, "\n")
}
```

    ## Doing permutation in batch mode ...
    ## Top trait: 2years_DOY (column 20 )
    ## Permutation threshold alpha=0.10: 4.264943 
    ## Permutation threshold alpha=0.05: 4.929585

``` r
if (run_permutation) {
  best_trait_col <- top_peaks$pheno_col[1]
  best_out <- scan_list[[which(vapply(scan_list, function(x) x$pheno_col, integer(1)) == best_trait_col)]]$out

  plot(
    best_out,
    ylab = "LOD",
    main = paste0("Top trait with permutation threshold: ", top_peaks$trait[1])
  )
  abline(h = as.numeric(summary(operm, alpha = 0.05)), col = "red", lty = 2)
  legend(
    "topright",
    legend = c("Genome scan", "Permutation alpha=0.05"),
    lty = c(1, 2),
    col = c("black", "red"),
    bty = "n"
  )
}
```

![](qtl-scan-results_files/figure-gfm/top-trait-with-threshold-1.png)<!-- -->
