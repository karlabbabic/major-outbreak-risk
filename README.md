# R code accompanying the manuscript *Estimating the risk of sustained transmission from early infectious disease outbreak data*

This repository contains the R code used to estimate the probability of a major outbreak (PMO) from early incidence data using three methods described in the manuscript: an analytic calculation, trajectory matching (TM) and machine learning (ML).

## Reproduce the figures

Open `major-outbreak-risk.Rproj` in RStudio. To install the packages used for plotting, run:

``` r
install.packages(c("data.table", "ggplot2", "patchwork", "scales", "S7"))
```

From the project root, run:

``` r
source("run_all_figures.R")
```

The script reads the CSVs in `plot_inputs/` and saves Figures 1, 3–5 and S1–S8 as PDFs in `figures/`. Figure 1 reruns its short, seeded simulation using the supplied serial interval weights. Figure 2 is provided as a schematic. The plotting inputs are included in the repository, so you can reproduce the figures without downloading the simulation datasets or retraining the models.

The manuscript plots use Arial and R’s Cairo graphics device.

## Main scripts

- `R/simulation/` contains the serial interval calculations, simulation settings and code for generating the outbreak datasets.
- `R/training/training_ML_convergence.R` fits random forests at increasing training dataset sizes. For the manuscript analyses, use `results/convergence/` as the output directory.
- `R/training/training_and_prediction_TM_and_ML.R` fits the nine full size models and calculates ML and TM estimates. Use `results/full_size/` as the output directory. Both training scripts use the `ranger` package.
- `R/analysis/` contains the analytic PMO calculation and the analyses of TM convergence, outbreak thresholds, fixed reproduction numbers and underreporting.
- `R/plotting/` contains the individual figure scripts and shared figure style.

After retraining, run `Rscript R/training/export_training_plot_inputs.R` from the project root to export the ML convergence curves and the plotted sequences from the full size ML/TM tables to `plot_inputs/`.
