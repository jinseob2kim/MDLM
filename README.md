# How a Straight Line Draws a U

The multidimensional linear model (MDLM) and inference for the nadir.

This repository contains the paper and the code that reproduces the analyses, tables and figures in it.

The idea started in two blog posts, both in Korean:

- [Linear model in multidimensional space](https://blog.zarathu.com/posts/2018-11-08-mdlm/) (2018)
- [Introducing imaginary axes](https://blog.zarathu.com/posts/2019-08-14-mdlmwithimaginaryaxes/) (2019)

A vector moves along a straight line as the exposure increases, and the outcome records its length. The recorded mean is a hyperbola whose parameters are the nadir, the height of the floor and the slope of the arms. Covariates are further directions of the same vector: the parallel component shifts the nadir and the perpendicular component lifts the floor. Imaginary axes give inverted-U shapes. An observation exponent λ links the model to quadratic regression (λ = 1, against λ = 2 for the hyperbola). The paper shows that when the exposure distribution and the true curve are symmetric about the nadir, any symmetric model with a unique best fit recovers it whatever its arms, that in an unbalanced design wrong arms bias it in a direction that can be predicted for a normal exposure and a fixed exponent between 1 and 2, and that estimating λ restores consistency when the true curve belongs to the family, under conditions on the design and on the range searched for λ. The simulations compare the model with quadratic regression, a GAM, a restricted cubic spline and a fractional polynomial.

## Structure

| Path | Content |
|---|---|
| `paper/MDLM.qmd` | Paper (Quarto). The results quoted in the text are read from `results/paper_objects.rds` |
| `paper/MDLM_supplement.qmd` | Supplementary material (Sections S1–S3, Proposition S1, Tables S1–S9), a separate document |
| `paper/_setup.qmd` | Setup chunk shared by the paper and the supplement |
| `paper/references.bib`, `paper/american-medical-association.csl` | References and their style (AMA) |
| `paper/figures/` | Figures 1–6 (PNG, 10 × 7.5 in); `R/analysis.R` also writes 800 dpi TIFF files to `paper/figures/tiff/`, which git does not track |
| `R/functions.R` | Fitting (Gauss–Newton least squares), sandwich covariance (observed Hessian, HC3 residuals), profile estimation of λ, Fieller and delta intervals, nadirs of the GAM, restricted cubic spline and fractional polynomial, cubic score test of the symmetric fit |
| `R/simulation.R` | Simulation Studies 1 and 2 |
| `R/simulation_smoothers.R` | Study 2 data sets reanalysed with a six-knot spline and local quadratic regression (Table S6) |
| `R/global.R` | Data import and preprocessing for the applications |
| `R/analysis.R` | Tables, figures and the objects used in the paper |
| `data/` | SUPPORT data (full public file and the 996-patient teaching subset) |
| `results/` | Simulation output, `Tables.xlsx`, `Figures.pptx`, `paper_objects.rds` |
| `slide/` | Lecture slides in Korean introducing the paper (Quarto revealjs; the HTML and a PDF printed from it). Their numbers are read from `results/paper_objects.rds`; `Rscript slide/make_slide_data.R` makes the data for their figures, then `quarto render` in `slide/` builds the deck |
| `submission/` | Cover letter and title page (Markdown and Word) |

## Reproduce

Run from the repository root.

```sh
Rscript R/simulation.R      # about 1 hour with 64 cores; SIM_CORES sets the cores
                            # quick test of the code: mkdir -p test && SIM_REPS=200 SIM_OUT=test Rscript R/simulation.R
                            # (keeps results/ intact; R/analysis.R needs the full 2000 replicates)
Rscript R/simulation_smoothers.R   # about 3 minutes with 40 cores; after R/simulation.R
Rscript R/analysis.R        # about 5 minutes; sources R/global.R
quarto render               # paper/MDLM and paper/MDLM_supplement, in HTML and Word
```

R packages: data.table, magrittr, mgcv, Hmisc, ggplot2, patchwork, flextable, flexlsx, openxlsx2, officer, rvg, jstable, carData, knitr.

The model is also a generalized linear model with a power link, so the basic fit needs no special code (glm does not impose the constraint Q ⪰ 0 of real axes; a fit outside it calls for an imaginary axis):

```r
glm(y ~ x + I(x^2), family = gaussian(link = power(2)))   # MDLM, lambda = 2
```

## Data

- SUPPORT: Knaus et al. (1995), from the Vanderbilt Biostatistics data repository (<https://hbiostat.org/data>). The 996-patient subset is the one distributed with Dupont (2009).
- SLID: Survey of Labour and Income Dynamics, Ontario 1994, from the R package carData.

## History

The R package that was previously in this repository (MDLM on CRAN, 2019) is available in the git history up to commit `30c2b1b`.
