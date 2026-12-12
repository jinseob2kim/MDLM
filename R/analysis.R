## Analyses for the paper: simulation summaries, applications, tables and figures
## Run from the project root after R/simulation.R and R/simulation_smoothers.R:   Rscript R/analysis.R
## Output: results/Tables.xlsx, results/Figures.pptx, paper/figures/*.png, paper/figures/tiff/*.tiff, results/paper_objects.rds

source("R/functions.R"); source("R/global.R")
library(mgcv); library(ggplot2); library(patchwork)
library(flextable); library(flexlsx); library(openxlsx2); library(officer); library(rvg)
set.seed(20181108)

## ---- labels, formats ------------------------------------------------------------------
meth_lab <- c(QR = "Quadratic (\u03bb = 1)", MDLM = "MDLM (\u03bb = 2)",
              "MDLM-lambda" = "MDLM (\u03bb estimated)", GAM = "GAM")
meth_col <- setNames(c("#E69F00", "#0072B2", "#009E73", "grey25"), meth_lab)
meth_lty <- setNames(c("solid", "solid", "solid", "22"), meth_lab)
## simulation: the four methods above and two least-squares smoothers
meth1 <- c("QR", "MDLM", "MDLM-lambda", "GAM", "RCS", "FP")
meth1_lab <- c(meth_lab, RCS = "Restricted cubic spline", FP = "Fractional polynomial")
meth1_col <- setNames(c("#E69F00", "#0072B2", "#009E73", "grey25", "#CC79A7", "#D55E00"), meth1_lab[meth1])
meth1_shp <- setNames(c(16, 17, 15, 1, 2, 0), meth1_lab[meth1])
big <- function(x) ifelse(abs(x) >= 10000, formatC(x, format = "d", big.mark = ","), formatC(x, format = "d"))   # 1000, 2000; 10,000
fmt <- function(x, d = 1) { r <- round(x, d); r[!is.na(r) & r == 0] <- 0; gsub("-", "\u2212", sprintf("%.*f", as.integer(d), r)) }   # no "\u22120.000"
fmt_ci <- function(est, lo, hi, d = 1) {
  sep <- ifelse(lo < 0 | hi < 0, " to ", "\u2013")
  paste0(fmt(est, d), " (", fmt(lo, d), sep, fmt(hi, d), ")")
}
fmt_set <- function(est, lo, hi, type, d = 1, lower = -Inf) {  # Fieller sets may be unbounded;
  low_txt <- fifelse(is.infinite(lower), "(\u2212\u221e", paste0("(", fmt(lower, 0)))   # lower: bound of the reported scale
  fcase(type == "bounded", fmt_ci(est, lo, hi, d),
        type == "two rays", paste0(fmt(est, d), " ", low_txt, ", ", fmt(lo, d), "] \u222a [", fmt(hi, d), ", \u221e)"),
        type == "ray" & lo <= lower, paste0(fmt(est, d), " ", low_txt, ", ", fmt(hi, d), "]"),
        type == "ray" & is.infinite(hi), paste0(fmt(est, d), " [", fmt(lo, d), ", \u221e)"),
        type == "empty", paste0(fmt(est, d), " (empty set)"),
        default = paste0(fmt(est, d), " (unbounded)"))
}
fmt_p <- function(p) fifelse(p < 0.001, "<0.001", formatC(p, format = "f", digits = 3))
theme_set(theme_bw(base_size = 14) +
            theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"),
                  legend.position = "bottom", plot.margin = margin(5.5, 14, 5.5, 5.5)))
## axis labels with a true minus sign: ggplot2 takes its default position scales from the environment of the plot
minus_lab <- function(b) { r <- gsub("-", "\u2212", format(b, trim = TRUE, justify = "left")); r[is.na(b)] <- NA; r }
scale_x_continuous <- function(..., labels = minus_lab) ggplot2::scale_x_continuous(..., labels = labels)
scale_y_continuous <- function(..., labels = minus_lab) ggplot2::scale_y_continuous(..., labels = labels)
ft_style <- function(ft) {
  ft %>% theme_booktabs() %>% fontsize(size = 9, part = "all") %>% font(fontname = "Arial", part = "all") %>%
    align(align = "center", part = "header") %>% autofit()
}

## =======================================================================================
## 1. Simulation Study 1: nadir of one profile
## =======================================================================================
sim1 <- readRDS("results/sim1_raw.rds"); sim2 <- readRDS("results/sim2_raw.rds")
## failed: an error in fitting (caught by tryCatch in R/simulation.R, cause not recorded), or, with lambda estimated, a delta-method
## standard error that is not finite (a negative delta-method variance).
## nomin: a parametric fit gives no nadir when its link-scale curvature is not positive or, for
## lambda != 1, when its link-scale floor is negative, so that the mean is not defined at the vertex (an imaginary
## floor; a zero floor is the V, whose vertex is still the minimum). Such fits are counted (Table S2) and, like failed fits, left out of the summaries. Smoothers always give a
## grid minimiser; Table S2 counts the minimisers at an end of the grid (edge = -1 lower, 1 upper)
sim1[, failed := type == "failed" | (method == "MDLM-lambda" & !is.finite(se))]
sim1[, nomin := !failed & !is.na(curv) & (curv <= 0 | (method != "QR" & floor < 0))]
sim1[, use := !failed & !nomin]
## fits kept although their sandwich covariance is numerically not positive semidefinite: with b'theta scaled to 1, est, se and the two
## finite Fieller roots determine the 2 x 2 covariance of (a'theta, b'theta), since (t - est)^2 - c q(t) = A (t - lo)(t - hi) (S2)
sim1[, psd_bad := FALSE]
sim1[use & method == "MDLM-lambda" & type %in% c("bounded", "two rays"), psd_bad := {
  cc <- qchisq(.95, 1); A <- -cc * se^2 / ((est - lo) * (est - hi))
  vbb <- (1 - A) / cc; vab <- (A * (lo + hi) - 2 * est) / (2 * cc); vaa <- (est^2 - A * lo * hi) / cc
  vaa < 0 | vbb < 0 | vab^2 > vaa * vbb * (1 + 1e-6)
}]
sim1[, `:=`(at_edge = !is.na(edge) & edge != 0, at_low = !is.na(edge) & edge == -1)]
sim1[, err := est - tau_true]
sim1[, cov := fifelse(method == "MDLM-lambda", lo_d <= tau_true & tau_true <= hi_d, cover)]
sim1[, wid_r := fifelse(method == "MDLM-lambda", hi_d - lo_d, fifelse(type == "bounded", hi - lo, Inf))]
s1 <- sim1[, .(bias = median(err[use]), rsd = mad(est[use]), esd = sd(est[use]),       # robust and empirical SD
               p99 = quantile(abs(err[use]), 0.99, names = FALSE), cover = 100 * mean(cov[use]),
               unb = 100 * mean(type[use] %in% c("two rays", "ray", "whole line")),
               wid = median(wid_r[use]), lam = median(lambda[!failed]), mbias = mean(err[use]),   # lambda: all fits that did not fail
               cov_all = 100 * mean(use & cov %in% TRUE),       # all replicates: failed fits and fits without a nadir miss
               fail = sum(failed), nomin = 100 * mean(nomin[!failed]),
               edge = 100 * mean(at_edge[!failed]), edge_lo = 100 * mean(at_low[!failed]), nuse = sum(use),
               bnd = if (method == "MDLM-lambda") 100 * mean(boundary[!failed] %in% TRUE) else NA_real_),   # lambda within 0.1% of an end of [0.25, 64]
           by = .(shape, offset, n, method)]
s1_psd <- sim1[method == "MDLM-lambda", .(nb = sum(psd_bad), d = 100 * abs(mean(cov[use & !psd_bad]) - mean(cov[use]))),   # coverage
               by = .(shape, offset, n)]                                                            # change without them
## Monte Carlo SE of the coverage, given the replicates actually summarised
mcse_max <- s1[, max(100 * sqrt(cover / 100 * (1 - cover / 100) / nuse), na.rm = TRUE)]
s1sym <- unique(sim1[, .(shape, offset, n, rep, p_sym)])[
  , .(rej = 100 * mean(p_sym < 0.05, na.rm = TRUE), ntest = sum(!is.na(p_sym))), by = .(shape, offset, n)]
## the score test when the fit with lambda estimated put lambda at an end of its search interval (symmetric arms: type I error)
s1sym_bnd <- sim1[method == "MDLM-lambda" & shape != "asymmetric" & !is.na(p_sym),
                  .(rej = 100 * mean(p_sym < 0.05), ntest = .N), by = .(shape, bnd = boundary %in% TRUE)]
## where the extreme estimates with lambda estimated come from: of the 1% largest absolute errors at m = 1.5 and n = 1000,
## how many came from fits with lambda at the lower end of its search interval, 0.25
s1_tail <- sim1[method == "MDLM-lambda" & use & n == 1000 & offset == 1.5 & shape %in% c("linear", "quadratic", "log16")][
  , big := abs(err) > quantile(abs(err), 0.99), by = shape][
  , .(top = sum(big), top_low = sum(big & abs(log(lambda / 0.25)) < 1e-3)), by = shape]
shape_lab <- c(linear = "Straight (\u03bb = 2)", quadratic = "Quadratic (\u03bb = 1)", log16 = "Near-logarithmic (\u03bb = 16)",
               asymmetric = "Asymmetric")
arm_lab <- c(linear = "straight", quadratic = "quadratic", log16 = "near-logarithmic", asymmetric = "asymmetric")
mv <- c(0, 0.5, 1, 1.5)
fmt_b <- function(x) fmt(x, fifelse(!is.na(x) & abs(x) >= 10, 1, 3))         # fewer digits for the very large biases
t1_long <- s1[, .(n, Arms = factor(shape_lab[shape], levels = shape_lab), Method = factor(meth1_lab[method], levels = meth1_lab[meth1]),
                  m = paste0("m", offset), Bias = fmt_b(bias), SD = fmt_b(rsd),
                  Cover = paste0(fmt(cover, 1), fifelse(method %in% c("QR", "MDLM") & unb > 50, "\u2020", "", na = "")))]   # \u2020 most Fieller sets unbounded
t1_wide <- dcast(t1_long, n + Arms + Method ~ m, value.var = c("Bias", "SD", "Cover"))
t1_wide <- t1_wide[, c("n", "Arms", "Method", paste0(c("Bias_m", "SD_m", "Cover_m"), rep(mv, each = 3))), with = FALSE]
setorder(t1_wide, n, Arms, Method); t1_wide[, `:=`(Arms = as.character(Arms), Method = as.character(Method))]

sim1_foot <- c(
  "Design: x ~ N(m, 1); Y ~ Gamma with mean \u03bc(x) and coefficient of variation 0.5; 2000 replicates per cell. True arms: straight, \u03bc = \u221a(1 + 2x\u00b2); quadratic, \u03bc = 1 + 0.5x\u00b2; near-logarithmic, \u03bc = (1 + 16x\u00b2)^(1/16); asymmetric, \u03bc = \u221a(1 + 2x\u00b2) + 0.5x. True nadir 0, or \u22121/\u221a14 = \u22120.267 for the asymmetric curve.",
  paste0("Bias, median of (estimate \u2212 true nadir); robust SD, 1.4826 \u00d7 median absolute deviation of the estimates (empirical SDs in Table S3); both in units of the exposure SD. Cover, percentage of 95% intervals that contain the true nadir (Monte Carlo SE at most ", fmt(mcse_max, 1), " percentage points). Summaries are over the fits that gave a nadir: failed fits (listed below) and fits without a nadir were left out (Table S2 gives the percentage without a nadir and the coverage over all replicates)."),
  "Intervals: Fieller (quadratic; MDLM, \u03bb = 2); delta method with the joint (\u03b8, \u03bb) covariance (MDLM, \u03bb estimated by profile least squares over [0.25, 64]); 2.5th and 97.5th percentiles of the grid minimisers of 1000 draws, posterior (GAM, cubic regression spline with 10 knots, REML) or from the normal approximation with HC3 covariance (restricted cubic spline with 4 knots; second-degree fractional polynomial, conditional on the selected powers). Sandwich covariance: observed-Hessian bread, HC3 residuals."
)
make_t1 <- function(dt, cap, with_n = FALSE) {
  d <- copy(dt); if (!with_n) d[, n := NULL] else d[, n := big(n)]
  k <- if (with_n) 3 else 2                                        # label columns
  ft <- flextable(d) %>%
    set_header_labels(values = setNames(as.list(c(if (with_n) "n", "True arms", "Method",
                                                  rep(c("Bias", "Robust SD", "Cover (%)"), 4))), names(d))) %>%
    add_header_row(values = c(rep("", k), paste0("m = ", mv)), colwidths = c(rep(1, k), 3, 3, 3, 3)) %>%
    merge_v(j = if (with_n) c("n", "Arms") else "Arms") %>% valign(j = 1:(k - 1), valign = "top") %>%
    align(j = 1:k, align = "left", part = "body") %>% align(j = (k + 1):ncol(d), align = "center", part = "body") %>%
    set_caption(cap) %>% add_footer_lines(sim1_foot)
  if (any(grepl("\u2020", unlist(d)))) ft <- add_footer_lines(ft, "\u2020 More than half of the 95% Fieller sets were unbounded (two rays, a single ray or the whole line); percentages in Table S2.")
  fl <- s1[fail > 0 & n %in% dt$n]                                 # replicates dropped for non-convergence
  fit_lab <- c(QR = "quadratic regression", MDLM = "MDLM with \u03bb = 2", "MDLM-lambda" = "MDLM with \u03bb estimated", GAM = "GAM",
               RCS = "restricted cubic spline", FP = "fractional polynomial")
  if (nrow(fl)) ft <- add_footer_lines(ft, paste0("Failed fits (an error in fitting or, with \u03bb estimated, a non-finite delta-method standard error), excluded: ",
    paste0(fl$fail, " replicate", fifelse(fl$fail > 1, "s", ""), " of ", fit_lab[fl$method], " (",
           arm_lab[fl$shape], " arms, n = ", big(fl$n), ", m = ", fl$offset, ")", collapse = "; "), "."))
  ft_style(ft) %>% hline(i = 1, j = (k + 1):ncol(d), part = "header", border = fp_border_default(width = 0.75)) %>%
    fix_border_issues()
}
ft_list <- list()
ft_list[["Table1"]] <- make_t1(t1_wide[n == 1000], "Table 1. Simulation Study 1: estimation of the nadir with n = 1000")
ft_list[["TableS1"]] <- make_t1(t1_wide[n != 1000], "Table S1. Simulation Study 1: estimation of the nadir with n = 250 and n = 4000", with_n = TRUE)

## Table S2: per cell, fits without a nadir, unbounded Fieller sets and coverage over all replicates (parametric fits),
## and minimisers at an end of the grid (smoothers)
q_lab <- c(nomin = "No nadir", unb = "Unbounded Fieller set", cov_all = "Coverage, all replicates", edge = "Minimiser at grid end",
           bnd = "\u03bb at an end of [0.25, 64]")
tS2 <- melt(s1[, .(shape, offset, n, method, nomin, unb, cov_all, edge, bnd)], id.vars = c("shape", "offset", "n", "method"),
            variable.name = "q", variable.factor = FALSE)[(method %in% c("GAM", "RCS", "FP")) == (q == "edge")][q != "bnd" | method == "MDLM-lambda"]
tS2 <- dcast(tS2[, .(Arms = factor(shape_lab[shape], levels = shape_lab), Method = factor(meth1_lab[method], levels = meth1_lab[meth1]),
                     Quantity = factor(q_lab[q], levels = q_lab), col = paste0("n", n, "_m", offset), val = fmt(value, 1))],
             Arms + Method + Quantity ~ col, value.var = "val")
tS2 <- tS2[, c("Arms", "Method", "Quantity", paste0("n", rep(c(250, 1000, 4000), each = 4), "_m", mv)), with = FALSE]
setorder(tS2, Arms, Method, Quantity)
tS2[, c("Arms", "Method", "Quantity") := lapply(.SD, as.character), .SDcols = c("Arms", "Method", "Quantity")]
ft_list[["TableS2"]] <- flextable(tS2) %>%
  set_header_labels(values = setNames(as.list(c("True arms", "Method", "Quantity (%)", rep(paste0("m = ", mv), 3))), names(tS2))) %>%
  add_header_row(values = c("", "", "", paste0("n = ", c(250, 1000, 4000))), colwidths = c(1, 1, 1, 4, 4, 4)) %>%
  merge_v(j = c("Arms", "Method")) %>% valign(j = 1:2, valign = "top") %>% align(j = 1:3, align = "left", part = "body") %>%
  align(j = 4:15, align = "center", part = "body") %>%
  set_caption("Table S2. Simulation Study 1: fits without a nadir, unbounded Fieller sets, coverage over all replicates, minimisers at the end of the grid and estimated exponents at the end of their range") %>%
  add_footer_lines(c("No nadir: percentage of the fits that did not fail but gave no nadir, left out of Tables 1 and S1: the link-scale curvature (coefficient of x\u00b2) was not positive (for the MDLM, an imaginary exposure axis) or, for the MDLM, the link-scale floor \u03b8\u2080 \u2212 \u03b8\u2081\u00b2/(4\u03b8\u2082) was negative (an imaginary floor).",
                     "Unbounded Fieller set: percentage of the fits with a nadir whose 95% Fieller set was unbounded (two rays, a single ray or the whole line); for the MDLM with \u03bb estimated, shown for comparison only (its intervals come from the delta method).",
                     "Coverage, all replicates: percentage of all 2000 replicates with an interval that contained the true nadir; failed fits and fits without a nadir count as misses.",
                     "Minimiser at grid end (smoothers): percentage of fits whose minimiser over the grid of 801 points spanning the central 99% of x lay at an end of the grid; these fits were kept in Tables 1 and S1.",
                     "\u03bb at an end of [0.25, 64] (MDLM with \u03bb estimated): percentage of the fits that did not fail whose estimated exponent lay within 0.1% of an end of its search interval.",
                     "Design as in Table 1.")) %>%
  ft_style() %>% hline(i = 1, j = 4:15, part = "header", border = fp_border_default(width = 0.75)) %>% fix_border_issues()

## Table S3: spread and tails of the estimates with n = 1000; Table 1 gives the robust SD, which ignores the tails
t3s <- dcast(s1[n == 1000, .(Arms = factor(shape_lab[shape], levels = shape_lab), Method = factor(meth1_lab[method], levels = meth1_lab[meth1]),
                             m = paste0("m", offset), RSD = fmt_b(rsd), ESD = fmt_b(esd), P99 = fmt_b(p99))],
             Arms + Method ~ m, value.var = c("RSD", "ESD", "P99"))
t3s <- t3s[, c("Arms", "Method", paste0(c("RSD_m", "ESD_m", "P99_m"), rep(mv, each = 3))), with = FALSE]
setorder(t3s, Arms, Method); t3s[, `:=`(Arms = as.character(Arms), Method = as.character(Method))]
ft_list[["TableS3"]] <- flextable(t3s) %>%
  set_header_labels(values = setNames(as.list(c("True arms", "Method", rep(c("Robust SD", "Empirical SD", "99th centile"), 4))), names(t3s))) %>%
  add_header_row(values = c("", "", paste0("m = ", mv)), colwidths = c(1, 1, 3, 3, 3, 3)) %>%
  merge_v(j = "Arms") %>% valign(j = 1, valign = "top") %>% align(j = 1:2, align = "left", part = "body") %>%
  align(j = 3:14, align = "center", part = "body") %>%
  set_caption("Table S3. Simulation Study 1: spread and tails of the estimated nadirs with n = 1000") %>%
  add_footer_lines(c("Robust SD, 1.4826 \u00d7 median absolute deviation of the estimates (as in Table 1); empirical SD, their standard deviation; 99th centile, 99th percentile of the absolute error |estimate \u2212 true nadir|. All in units of the exposure SD, over the fits that gave a nadir.",
                     "Design and methods as in Table 1.")) %>%
  ft_style() %>% hline(i = 1, j = 3:14, part = "header", border = fp_border_default(width = 0.75)) %>% fix_border_issues()

tS4 <- dcast(s1sym[, .(Arms = factor(shape_lab[shape], levels = shape_lab), offset = fmt(offset, 1),
                       n = paste0("n = ", big(n)), rej = fmt(rej, 1))],
             Arms + offset ~ n, value.var = "rej")[, Arms := as.character(Arms)]
setcolorder(tS4, c("Arms", "offset", "n = 250", "n = 1000", "n = 4000"))
nt_max <- max(s1sym$ntest)
nt_miss <- s1sym[shape %in% s1sym[ntest < nt_max, shape] & n %in% s1sym[ntest < nt_max, n]][order(shape, n, offset)][
  , .(txt = paste0(paste0(big(ntest), collapse = ", "), " for m = ", paste0(offset, collapse = ", "))), by = .(shape, n)]
nt_miss[, txt := sub(", (\\S+) for", " and \\1 for", sub("(.*), ", "\\1 and ", txt))]
ft_list[["TableS4"]] <- flextable(tS4) %>%
  set_header_labels(Arms = "True arms", offset = "Exposure mean m") %>%
  add_header_row(values = c("", "", "Rejection at the 5% level (%)"), colwidths = c(1, 1, 3)) %>%
  merge_v(j = "Arms") %>% valign(j = 1, valign = "top") %>% align(j = 1, align = "left", part = "body") %>%
  align(j = 2:5, align = "center", part = "body") %>%
  set_caption("Table S4. Simulation Study 1: rejection rate of the cubic score test, a check of the symmetric fit") %>%
  add_footer_lines(c("Heteroskedasticity-robust score (Lagrange multiplier) test for a cubic term on the link scale, computed at the symmetric fit with \u03bb estimated; rows with straight, quadratic or near-logarithmic arms give the type I error, rows with asymmetric arms the power.",
                     paste0("Design as in Table 1. Rates are over the replicates in which the test could be computed: ", big(nt_max), " per cell",
                            if (nrow(nt_miss)) paste0(", except with ", paste0(arm_lab[nt_miss$shape], " arms and n = ", nt_miss$n, ": ", nt_miss$txt, collapse = "; ")), "."))) %>% ft_style()

## =======================================================================================
## 2. Simulation Study 2: nadir difference between two subgroups
## =======================================================================================
scen_lab <- c(A = "A. No shift, straight arms", B = "B. No shift, quadratic arms",
              C = "C. Shift of 0.5, straight arms", D = "D. No shift, straight arms, unequal speeds",
              E = "E. No shift, quadratic arms in group 1, straight arms in group 2",
              F = "F. No shift, asymmetric arms (outside the family)")
meth2_lab <- c(QR = "Quadratic (\u03bb = 1)", "MDLM, separate speeds" = "MDLM (\u03bb = 2), separate speeds",
               "MDLM, common speed" = "MDLM (\u03bb = 2), common speed", "MDLM-lambda" = "MDLM (common \u03bb estimated)",
               "MDLM-lambda, separate" = "MDLM (\u03bb estimated in each group)", GAM = "GAM",
               RCS = "Restricted cubic spline", FP = "Fractional polynomial")
## a replicate in which the parametric fit in either group has no nadir gives no difference in nadirs
sim2[, failed := is.na(diff) | !is.finite(lo) | !is.finite(hi)]          # as in Study 1: error or no finite interval
sim2[, nomin := !failed & !is.na(curv0) & (curv0 <= 0 | curv1 <= 0 | (method != "QR" & (floor0 < 0 | floor1 < 0)))]
sim2[, use := !failed & !nomin]
s2 <- sim2[, .(mdiff = mean(diff[use]), sdd = sd(diff[use]), rej = 100 * mean(!(lo[use] <= 0 & 0 <= hi[use])),
               cover = 100 * mean(lo[use] <= true_diff[use] & true_diff[use] <= hi[use]),
               fail = sum(failed), nomin = 100 * mean(nomin[!failed]), nnomin = sum(nomin),
               t0 = mean(tau0[use]), t1 = mean(tau1[use]), lam = median(lambda[use]),     # mean nadir in each group
               se = if (method %in% c("GAM", "RCS", "FP")) NA_real_ else median((hi[use] - lo[use]) / (2 * qnorm(.975))),   # typical SE (symmetric intervals)
               bnd = if (method == "MDLM-lambda") sum(abs(log(lambda[use] / 0.25)) < 1e-3) else NA_integer_,  # common lambda at the lower end, among the replicates summarised
               bnd_sep = if (method == "MDLM-lambda, separate") sum(bnd0 | bnd1, na.rm = TRUE) else NA_integer_),   # either group at an end
           by = .(scenario, n, method)]
## lambda estimated in each group: rejection and coverage without the fits with lambda at an end of its range in either group,
## and the cubic score test in each group, among the replicates with both exponents inside their range, since it treats lambda as
## interior (share of replicates in which it flagged at least one group; rejection among the others)
s2sep <- sim2[method == "MDLM-lambda, separate" & use == TRUE, {
  rj <- !(lo <= 0 & 0 <= hi); cv <- lo <= true_diff & true_diff <= hi; ib <- !(bnd0 | bnd1); pm <- pmin(p_sym0, p_sym1); ok <- ib & !is.na(pm)
  .(nuse = .N, nbnd = sum(!ib), rej = 100 * mean(rj), rej_int = 100 * mean(rj[ib]), cover = 100 * mean(cv), cover_int = 100 * mean(cv[ib]),
    ntest = sum(ok), flag = 100 * mean(pm[ok] < 0.05), flag0 = 100 * mean(p_sym0[ok] < 0.05), flag1 = 100 * mean(p_sym1[ok] < 0.05),
    n_unflag = sum(ok & pm >= 0.05), rej_unflag = 100 * mean(rj[ok & pm >= 0.05]))
}, by = .(scenario, n)]
print(s2sep)
t2 <- dcast(s2[, .(Scenario = scen_lab[scenario], Method = meth2_lab[method], n,
                   Diff = fmt(mdiff, 3), Reject = fmt(rej, 1), Cover = fmt(cover, 1))],
            Scenario + Method ~ n, value.var = c("Diff", "Reject", "Cover"))
t2[, Method := factor(Method, levels = meth2_lab)]; setorder(t2, Scenario, Method); t2[, Method := as.character(Method)]
setcolorder(t2, c("Scenario", "Method", "Diff_1000", "Reject_1000", "Cover_1000", "Diff_4000", "Reject_4000", "Cover_4000"))
ft_list[["Table2"]] <- flextable(t2) %>%
  set_header_labels(values = list(Scenario = "Scenario", Method = "Method",
                                  Diff_1000 = "Mean difference", Reject_1000 = "Reject (%)", Cover_1000 = "Cover (%)",
                                  Diff_4000 = "Mean difference", Reject_4000 = "Reject (%)", Cover_4000 = "Cover (%)")) %>%
  add_header_row(values = c("", "", "n = 1000", "n = 4000"), colwidths = c(1, 1, 3, 3)) %>%
  merge_v(j = "Scenario") %>% valign(j = 1, valign = "top") %>% align(j = 1:2, align = "left", part = "body") %>%
  align(j = 3:8, align = "center", part = "body") %>%
  set_caption("Table 2. Simulation Study 2: difference in nadir between two subgroups with different exposure distributions") %>%
  add_footer_lines(c(
    "Two equal groups with x ~ N(\u22120.75, 1) and x ~ N(0.75, 1); \u03bc = \u221a(h\u00b2 + s\u00b2(x \u2212 \u03c4)\u00b2) (straight arms) or h + 0.5(x \u2212 \u03c4)\u00b2 (quadratic arms) with floors h = 1 and 1.5 and speed s = \u221a2 in both groups, except in D (\u221a2 and \u221a2/2); in E, group 1 has the quadratic and group 2 the straight arms; in F, both groups have \u03bc = \u221a(1 + 2x\u00b2) + 0.5x, outside the family, with nadir \u22121/\u221a14 and floor \u221a(7/8); Y ~ Gamma with coefficient of variation 0.5; 2000 replicates. True difference in nadir 0 (A, B, D, E, F) or 0.5 (C).",
    "Mean difference, mean of the estimated difference (group 2 \u2212 group 1). Reject, percentage of 95% intervals that exclude 0 (type I error in A, B, D, E, F; power in C). Cover, percentage of 95% intervals that contain the true difference.",
    "Parametric models: a link-scale quadratic in each group; the common-speed MDLM shares the coefficient of x\u00b2 and the MDLM with a common \u03bb shares \u03bb; the MDLM with \u03bb estimated in each group is fitted separately, as are the smoothers (restricted cubic spline with 4 knots; second-degree fractional polynomial). Intervals: delta method (joint (\u03b8, \u03bb) covariance when \u03bb is estimated; sum of the two variances for separate fits); percentiles of the differences of grid minimisers from 1000 draws (GAM with group-specific smooths, REML, joint posterior; spline and fractional polynomial, normal approximation with HC3 covariance). Sandwich covariance: observed-Hessian bread, HC3 residuals."))
## replicates left out: failed fits, and parametric fits without a minimum in either group
x2 <- s2[fail > 0 | nomin > 0]
if (nrow(x2)) ft_list[["Table2"]] <- add_footer_lines(ft_list[["Table2"]], paste0("Left out of the summaries: ",
  paste0(x2$scenario, ", n = ", big(x2$n), ", ", meth2_lab[x2$method], ": ",
         fifelse(x2$fail > 0, paste0(x2$fail, " failed fit", fifelse(x2$fail > 1, "s", "")), ""),
         fifelse(x2$fail > 0 & x2$nomin > 0, " and ", ""),
         fifelse(x2$nnomin > 0, paste0(x2$nnomin, " fit", fifelse(x2$nnomin > 1, "s", ""), " without a nadir in a group"), ""), collapse = "; "), "."))
## fits with a common lambda at the lower end of its range are kept: the joint covariance treats lambda as interior
b2 <- dcast(s2[method == "MDLM-lambda", .(scenario, n, bnd)], n ~ scenario, value.var = "bnd")
and_list <- function(x) if (length(x) > 1) paste0(paste0(x[-length(x)], collapse = ", "), " and ", x[length(x)]) else as.character(x)
ft_list[["Table2"]] <- add_footer_lines(ft_list[["Table2"]], paste0("With a common \u03bb estimated, the estimate lay at the lower end of its range in ",
  and_list(unlist(b2[1, -1])), " of the replicates summarised for A\u2013F at n = ", b2$n[1], " and in ", and_list(unlist(b2[2, -1])), " at n = ", b2$n[2],
  "; these fits are included, although the joint covariance treats \u03bb as an interior parameter."))
## the same for lambda estimated in each group, at either end of its range in either group; largest change on leaving them out
d2max <- s2sep[, .(d = pmax(abs(rej_int - rej), abs(cover_int - cover))), by = .(scenario, n)][which.max(d)]
bs2 <- dcast(s2[method == "MDLM-lambda, separate", .(scenario, n, bnd_sep)], n ~ scenario, value.var = "bnd_sep")
ft_list[["Table2"]] <- add_footer_lines(ft_list[["Table2"]], paste0("With \u03bb estimated in each group, the estimate lay at an end of its range in either group in ",
  and_list(unlist(bs2[1, -1])), " of the 2000 replicates of A\u2013F at n = ", bs2$n[1], " and in ", and_list(unlist(bs2[2, -1])), " at n = ", bs2$n[2],
  "; the largest change in a rejection or coverage rate on leaving these fits out was ", fmt(d2max$d, 1), " percentage points (",
  d2max$scenario, ", n = ", d2max$n, ")."))
ft_list[["Table2"]] <- ft_style(ft_list[["Table2"]]) %>%
  hline(i = 1, j = 3:8, part = "header", border = fp_border_default(width = 0.75)) %>% fix_border_issues()

## =======================================================================================
## 3. Application: SUPPORT hospital survivors, six physiological measures
## =======================================================================================
dig <- c(meanbp = 1, hrt = 1, resp = 1, temp = 2, sod = 1, lwblc = 1)
back <- function(v) if (v == "lwblc") exp else identity       # report white cell count in its own units
lab_of <- function(v, ol = out.label) ol[variable == v, var_label][1]

sup_list <- lapply(varlist$Exposure, function(v) {
  dd <- out[!is.na(get(v)), .(y = loglos, xr = get(v), age)]
  m <- median(dd$xr); sx <- sd(dd$xr); x <- (dd$xr - m) / sx; bt <- back(v)
  X <- cbind("(Intercept)" = 1, x = x, "x^2" = x^2); nv <- nadir_vectors(X, "x")
  fq <- fit_pq(dd$y, X, 1); fm <- fit_pq(dd$y, X, 2, x = x); fl <- fit_lambda(dd$y, X, x = x)
  nq <- fieller(fq$theta, vcov_pq(fq), nv$a, nv$b); nm <- fieller(fm$theta, vcov_pq(fm), nv$a, nv$b)
  nl <- fieller(fl$theta, fl$V, nv$a, nv$b)
  g <- gam(y ~ s(x, k = 10, bs = "cr"), data = data.frame(y = dd$y, x = x), method = "REML")
  r <- quantile(x, c(0.005, 0.995))
  gx <- seq(r[1], r[2], length.out = 801)
  ng <- nadir_gam(g, list(data.frame(x = gx)))[[1]]
  sl <- sqrt(fl$V_joint["lambda", "lambda"])
  ## least-squares smoothers: restricted cubic spline and second-degree fractional polynomial
  kn <- quantile(x, RCS_Q, names = FALSE); nr <- nadir_lm(dd$y, rcs_basis(x, kn), rcs_basis(gx, kn), gx)
  sh <- fp_shift(x); pw <- fp2_select(x, dd$y, sh); nf <- nadir_lm(dd$y, fp_basis(x, pw, sh), fp_basis(gx, pw, sh), gx)
  bench <- data.table(variable = v, method = c("RCS", "FP"), est = bt(m + sx * c(nr$est, nf$est)),
                      lo = bt(m + sx * c(quantile(nr$draws, .025), quantile(nf$draws, .025))),
                      hi = bt(m + sx * c(quantile(nr$draws, .975), quantile(nf$draws, .975))),
                      edge = c(nr$est, nf$est) %in% range(gx), powers = c(NA, paste(fmt(pw, 1), collapse = ", ")))
  ## outcome in log hours instead of log days: the outcome shifts by log 24, the exposure does not change
  fh <- fit_lambda(dd$y + log(24), X, c(0.25, 256), x = x); nh <- fieller(fh$theta, fh$V, nv$a, nv$b)
  slh <- sqrt(fh$V_joint["lambda", "lambda"])
  units <- data.table(variable = v, scale = c("days", "hours"), lambda = c(fl$lambda, fh$lambda),
                      lam_lo = c(fl$lambda * exp(-qnorm(.975) * sl / fl$lambda), fh$lambda * exp(-qnorm(.975) * slh / fh$lambda)),
                      lam_hi = c(fl$lambda * exp(qnorm(.975) * sl / fl$lambda), fh$lambda * exp(qnorm(.975) * slh / fh$lambda)),
                      bnd = c(fl$at_boundary, fh$at_boundary), est = bt(m + sx * c(nl$est, nh$est)),
                      lo = bt(m + sx * c(nl$est - qnorm(.975) * nl$se, nh$est - qnorm(.975) * nh$se)),
                      hi = bt(m + sx * c(nl$est + qnorm(.975) * nl$se, nh$est + qnorm(.975) * nh$se)))
  ## fit diagnostics: floor of the link-scale quadratic relative to its largest value in the data
  diag <- data.table(variable = v, lambda = fl$lambda, floor_rel = shape_pq(fl$theta, fl$lambda)[["floor_link"]] / max(fl$eta),
                     eta_min_rel = min(fl$eta) / max(fl$eta), offset = fl$offset, lambda_hours = fh$lambda)
  ## floor (mean log LOS at the nadir) and arm exponent for the lambda-estimated fit
  fl_floor <- delta_fun(function(p) { th <- p[1:3]; (th[1] - th[2]^2 / (4 * th[3]))^(1 / p[4]) },
                        c(fl$theta, fl$lambda), fl$V_joint)
  nadir <- data.table(
    variable = v, method = c("QR", "MDLM", "MDLM-lambda", "GAM"),
    est = bt(m + sx * c(nq$est, nm$est, nl$est, ng$est)),
    lo = bt(m + sx * c(nq$lo, nm$lo, nl$est - qnorm(.975) * nl$se, quantile(ng$draws, .025))),
    hi = bt(m + sx * c(nq$hi, nm$hi, nl$est + qnorm(.975) * nl$se, quantile(ng$draws, .975))),
    type = c(nq$type, nm$type, "bounded", "bounded"),
    inside = c(nq$est, nm$est, nl$est, ng$est) >= r[1] & c(nq$est, nm$est, nl$est, ng$est) <= r[2],
    at_end = c(FALSE, FALSE, FALSE, any(quantile(ng$draws, c(.025, .975)) %in% range(gx))))   # GAM interval reaches an end of the grid
  info <- data.table(
    variable = v, n = nrow(dd), med = bt(median(dd$xr)), q1 = bt(quantile(dd$xr, .25)), q3 = bt(quantile(dd$xr, .75)),
    lambda = fl$lambda, lam_lo = fl$lambda * exp(-qnorm(.975) * sl / fl$lambda),
    lam_hi = fl$lambda * exp(qnorm(.975) * sl / fl$lambda), lam_bnd = fl$at_boundary,
    p_asym = asym_test(fl, x)[["p"]], above = mean(x > nl$est),
    floor = fl_floor[["est"]], floor_lo = fl_floor[["lo"]], floor_hi = fl_floor[["hi"]],
    rss_q = fq$rss, rss_m = fm$rss, rss_l = fl$rss, rss_g = sum(residuals(g)^2), edf_g = sum(g$edf))
  ## curves and binned means for the figure
  xs <- seq(quantile(x, 0.01), quantile(x, 0.99), length.out = 300)
  Xg <- cbind(1, xs, xs^2)
  curve <- data.table(variable = v, xr = bt(m + sx * xs),
                      QR = drop(Xg %*% fq$theta), MDLM = drop(Xg %*% fm$theta)^(1 / 2),
                      "MDLM-lambda" = drop(Xg %*% fl$theta)^(1 / fl$lambda),
                      GAM = predict(g, data.frame(x = xs))) %>%
    melt(id.vars = c("variable", "xr"), variable.name = "method", value.name = "mu", variable.factor = FALSE)
  bins <- dd[xr >= quantile(xr, 0.01) & xr <= quantile(xr, 0.99)][
    , bin := cut(xr, unique(quantile(xr, seq(0, 1, length.out = 26))), include.lowest = TRUE)][
    , .(xr = bt(mean(xr)), y = mean(y), nb = .N), by = bin][, variable := v][, bin := NULL]

  ## age: nadir shift (parallel component) and floor lift (perpendicular component), per 10 years
  w <- (dd$age - 60) / 10
  X2 <- cbind("(Intercept)" = 1, x = x, "x^2" = x^2, "x:w" = x * w, w = w, "w^2" = w^2)
  fq2 <- fit_pq(dd$y, X2, 1); fl2 <- fit_lambda(dd$y, X2)
  shift <- function(p) -p[["x:w"]] / (2 * p[["x^2"]]) * sx
  floor_at <- function(w0) function(p) {
    la <- p[["lambda"]]; tau <- -(p[["x"]] + p[["x:w"]] * w0) / (2 * p[["x^2"]])
    eta <- p[["(Intercept)"]] + p[["x"]] * tau + p[["x^2"]] * tau^2 + p[["x:w"]] * tau * w0 + p[["w"]] * w0 + p[["w^2"]] * w0^2
    if (la == 1) eta else eta^(1 / la)
  }
  pq2 <- c(fq2$theta, lambda = 1); Vq2 <- rbind(cbind(vcov_pq(fq2), lambda = 0), lambda = 0)
  pl2 <- c(fl2$theta, lambda = fl2$lambda)
  a2 <- b2 <- setNames(rep(0, ncol(X2)), colnames(X2)); a2[["x:w"]] <- sx; b2[["x^2"]] <- 2
  sh_q <- fieller(fq2$theta, vcov_pq(fq2), a2, b2)              # lambda fixed: Fieller set for the ratio -sx theta3 / (2 theta2)
  sh_l <- delta_fun(shift, fl2$theta, fl2$V)
  vtx_out <- function(th) {                                     # a vertex at age 50 or 70 outside the central 99% of the exposure
    vx <- -(th[["x"]] + th[["x:w"]] * c(-1, 1)) / (2 * th[["x^2"]]); any(vx < r[1] | vx > r[2])
  }
  lift_q <- delta_fun(function(p) (floor_at(1)(p) - floor_at(-1)(p)) / 2, pq2, Vq2)
  lift_l <- delta_fun(function(p) (floor_at(1)(p) - floor_at(-1)(p)) / 2, pl2, fl2$V_joint)
  g2 <- gam(y ~ te(x, w, k = c(10, 5), bs = "cr"), data = data.frame(y = dd$y, x = x, w = w), method = "REML")
  r2 <- quantile(x, c(0.005, 0.995)); grid2 <- seq(r2[1], r2[2], length.out = 801)
  ng2 <- nadir_gam(g2, list(data.frame(x = grid2, w = -1), data.frame(x = grid2, w = 1)))
  sh_g <- (ng2[[2]]$draws - ng2[[1]]$draws) / 2 * sx
  ## the same with the speed allowed to change with age: theta6 x^2 w, outside the quadratic form in (1, x, w); shift and lift as
  ## (value at age 70 - value at age 50) / 2, and the change per decade in the coefficient of x^2, relative to its value at age 60
  fl3 <- fit_lambda(dd$y, cbind(X2, "x^2:w" = x^2 * w)); pl3 <- c(fl3$theta, lambda = fl3$lambda)
  q3 <- function(p, w0) p[["x^2"]] + p[["x^2:w"]] * w0
  nad3 <- function(p, w0) -(p[["x"]] + p[["x:w"]] * w0) / (2 * q3(p, w0))
  floor3 <- function(p, w0) {
    tau <- nad3(p, w0); eta <- p[["(Intercept)"]] + p[["x"]] * tau + q3(p, w0) * tau^2 + p[["x:w"]] * tau * w0 + p[["w"]] * w0 + p[["w^2"]] * w0^2
    eta^(1 / p[["lambda"]])
  }
  sh_3 <- delta_fun(function(p) (nad3(p, 1) - nad3(p, -1)) / 2 * sx, pl3, fl3$V_joint)
  lift_3 <- delta_fun(function(p) (floor3(p, 1) - floor3(p, -1)) / 2, pl3, fl3$V_joint)
  sp_3 <- delta_fun(function(p) p[["x^2:w"]] / p[["x^2"]], pl3, fl3$V_joint)
  speed <- data.table(variable = v, lambda = fl3$lambda, bnd = fl3$at_boundary, bnd2 = fl2$at_boundary,
                      curv_pos = all(c(q3(pl3, -1), q3(pl3, 1)) > 0),                  # a minimum at ages 50 and 70
                      n_neg = sum(q3(pl3, w) <= 0), age0 = 60 - 10 * pl3[["x^2"]] / pl3[["x^2:w"]],   # no minimum beyond age0
                      speed = sp_3[["est"]], speed_lo = sp_3[["lo"]], speed_hi = sp_3[["hi"]], speed_p = 2 * pnorm(-abs(sp_3[["est"]] / sp_3[["se"]])),
                      shift = sh_3[["est"]], shift_lo = sh_3[["lo"]], shift_hi = sh_3[["hi"]],
                      lift = lift_3[["est"]], lift_lo = lift_3[["lo"]], lift_hi = lift_3[["hi"]])
  ## the form of age: the score test of Section 3.6 applied to w^3 in both models, and both models with theta7 w^3 added (outside the
  ## quadratic form, like theta6 x^2 w), with shift and lift as above; point estimates only, since w^3 brings the observed Hessian
  ## close to singular (condition numbers of the equilibrated Hessian, also for the models of Table 4 and Table S9)
  floor_w3 <- function(p, w0) {
    q0 <- p[["x^2"]] + (if ("x^2:w" %in% names(p)) p[["x^2:w"]] * w0 else 0); tau <- -(p[["x"]] + p[["x:w"]] * w0) / (2 * q0)
    (p[["(Intercept)"]] + p[["x"]] * tau + q0 * tau^2 + p[["x:w"]] * tau * w0 + p[["w"]] * w0 + p[["w^2"]] * w0^2 + p[["w^3"]] * w0^3)^(1 / p[["lambda"]])
  }
  fl2c <- fit_lambda(dd$y, cbind(X2, "w^3" = w^3)); pl2c <- c(fl2c$theta, lambda = fl2c$lambda)
  fl3c <- fit_lambda(dd$y, cbind(X2, "x^2:w" = x^2 * w, "w^3" = w^3)); pl3c <- c(fl3c$theta, lambda = fl3c$lambda)
  cubic <- data.table(variable = v, p_w3 = asym_test(fl2, w)[["p"]], p_w3_speed = asym_test(fl3, w)[["p"]],
                      bnd = fl2c$at_boundary | fl3c$at_boundary,
                      curv_pos = fl2c$theta[["x^2"]] > 0 && all(c(q3(pl3c, -1), q3(pl3c, 1)) > 0),   # a minimum at ages 50 and 70
                      kappa2 = vcov_pq(fl2, TRUE, diagnostics = TRUE)$kappa, kappa3 = vcov_pq(fl3, TRUE, diagnostics = TRUE)$kappa,
                      kappa2c = vcov_pq(fl2c, TRUE, diagnostics = TRUE)$kappa, kappa3c = vcov_pq(fl3c, TRUE, diagnostics = TRUE)$kappa,
                      shift = shift(fl2c$theta), dshift = abs(shift(fl2c$theta) - sh_l[["est"]]) / sh_l[["se"]],   # change, in SEs of Table 4
                      lift = (floor_w3(pl2c, 1) - floor_w3(pl2c, -1)) / 2, lift_speed = (floor_w3(pl3c, 1) - floor_w3(pl3c, -1)) / 2)
  age <- data.table(
    variable = v, method = c("QR", "MDLM-lambda", "GAM"),
    shift = c(sh_q$est, sh_l[["est"]], (ng2[[2]]$est - ng2[[1]]$est) / 2 * sx),
    shift_lo = c(sh_q$lo, sh_l[["lo"]], quantile(sh_g, .025)),
    shift_hi = c(sh_q$hi, sh_l[["hi"]], quantile(sh_g, .975)), type = c(sh_q$type, "bounded", "bounded"),
    shift_p = c(2 * pnorm(-abs(fq2$theta[["x:w"]] / sqrt(vcov_pq(fq2)["x:w", "x:w"]))),   # lambda fixed: Wald test of theta3 = 0
                2 * pnorm(-abs(sh_l[["est"]] / sh_l[["se"]])), NA),                        # lambda estimated: zero shift (scale-free)
    outside = c(vtx_out(fq2$theta), vtx_out(fl2$theta), FALSE),
    lift = c(lift_q[["est"]], lift_l[["est"]], NA), lift_lo = c(lift_q[["lo"]], lift_l[["lo"]], NA),
    lift_hi = c(lift_q[["hi"]], lift_l[["hi"]], NA), lambda = c(1, fl2$lambda, NA))
  list(nadir = nadir, info = info, curve = curve, bins = bins, age = age, speed = speed, cubic = cubic, bench = bench, units = units, diag = diag)
})
sup_nadir <- rbindlist(lapply(sup_list, `[[`, "nadir")); sup_info <- rbindlist(lapply(sup_list, `[[`, "info"))
sup_curve <- rbindlist(lapply(sup_list, `[[`, "curve")); sup_bins <- rbindlist(lapply(sup_list, `[[`, "bins"))
sup_age <- rbindlist(lapply(sup_list, `[[`, "age")); sup_speed <- rbindlist(lapply(sup_list, `[[`, "speed"))
sup_cubic <- rbindlist(lapply(sup_list, `[[`, "cubic"))
stopifnot(!sup_cubic$bnd, sup_cubic$curv_pos, is.finite(sup_cubic$lift), is.finite(sup_cubic$lift_speed))
sup_cubic[variable == "lwblc", shift := exp(shift)]                  # white cell count: ratio of nadirs, as in Table 4
sup_bench <- rbindlist(lapply(sup_list, `[[`, "bench")); sup_units <- rbindlist(lapply(sup_list, `[[`, "units"))
print(rbindlist(lapply(sup_list, `[[`, "diag")))

## white cell count on its original scale (the analyses above use the log scale)
wr <- out[!is.na(lwblc), .(y = loglos, xr = exp(lwblc))]
m_w <- median(wr$xr); s_w <- sd(wr$xr); x_w <- (wr$xr - m_w) / s_w
X_w <- cbind("(Intercept)" = 1, x = x_w, "x^2" = x_w^2); nv_w <- nadir_vectors(X_w, "x")
fq_w <- fit_pq(wr$y, X_w, 1); fm_w <- fit_pq(wr$y, X_w, 2, x = x_w); fl_w <- fit_lambda(wr$y, X_w, x = x_w)
nl_w <- fieller(fl_w$theta, fl_w$V, nv_w$a, nv_w$b)
wbc_raw <- list(qxx = c(QR = fq_w$theta[["x^2"]], MDLM = fm_w$theta[["x^2"]]),                 # negative: a peak, not a nadir
                vertex = m_w + s_w * c(QR = -fq_w$theta[["x"]] / (2 * fq_w$theta[["x^2"]]), MDLM = -fm_w$theta[["x"]] / (2 * fm_w$theta[["x^2"]])),
                lambda = fl_w$lambda, bnd = fl_w$at_boundary,
                nadir = m_w + s_w * c(est = nl_w$est, lo = nl_w$est - qnorm(.975) * nl_w$se, hi = nl_w$est + qnorm(.975) * nl_w$se),
                p_asym = asym_test(fl_w, x_w)[["p"]])
print(wbc_raw)

t3 <- sup_nadir[, .(variable, method, txt = paste0(fmt_set(est, lo, hi, type, dig[variable], lower = fifelse(variable == "lwblc", 0, -Inf)),
                                                   fifelse(inside, "", "\u2020"), fifelse(at_end, "\u00a7", "")))] %>%
  dcast(variable ~ method, value.var = "txt")
t3 <- merge(sup_info[, .(variable, n = big(n),
                         mediqr = paste0(fmt(med, dig[variable]), " (", fmt(q1, dig[variable]), "\u2013", fmt(q3, dig[variable]), ")"),
                         lam = paste0(fmt_ci(lambda, lam_lo, lam_hi, 1), fifelse(lam_bnd, "\u2021", "")),
                         p_asym = fmt_p(p_asym))], t3, by = "variable")
t3 <- t3[match(varlist$Exposure, variable)][, Exposure := sapply(variable, lab_of)]
t3 <- t3[, .(Exposure, n, mediqr, QR, MDLM, `MDLM-lambda`, GAM, lam, p_asym)]
ft_list[["Table3"]] <- flextable(t3) %>%
  set_header_labels(values = list(Exposure = "Exposure", n = "n", mediqr = "Median (IQR)",
                                  QR = meth_lab[["QR"]], MDLM = meth_lab[["MDLM"]], `MDLM-lambda` = meth_lab[["MDLM-lambda"]],
                                  GAM = "GAM", lam = "\u03bb (95% CI)", p_asym = "P, cubic test")) %>%
  add_header_row(values = c("", "", "", "Nadir (95% CI)", "", ""), colwidths = c(1, 1, 1, 4, 1, 1)) %>%
  align(j = 1, align = "left", part = "body") %>% align(j = 2:9, align = "center", part = "body") %>%
  set_caption("Table 3. Exposure values associated with the shortest hospital stay among SUPPORT hospital survivors") %>%
  add_footer_lines(c(
    "Outcome: log length of stay (days). Each exposure analysed in a separate model, exposure centred at its median and scaled by its SD (white blood cell count on the log scale, results back-transformed); values of zero for blood pressure, heart rate, respiratory rate and white cell count treated as missing.",
    "Intervals: Fieller (quadratic, MDLM with \u03bb = 2; sets can be unbounded); delta method with the joint (\u03b8, \u03bb) covariance (MDLM with \u03bb estimated by profile least squares over [0.25, 64]; interval for \u03bb on the log scale); percentiles of the grid minimisers of 1000 posterior draws (GAM, cubic regression spline with 10 knots, REML). Sandwich covariance: observed-Hessian bread and HC3 residuals.",
    "P, cubic test: heteroskedasticity-robust score test for a cubic term on the link scale at the fit with \u03bb estimated (lack of fit in the cubic direction, sensitive to asymmetry). \u2020 Estimate outside the central 99% of observed exposure values. \u2021 \u03bb at the boundary of the search interval. \u00a7 Interval reaches an end of the grid, the central 99% of the exposure.")) %>%
  ft_style()

sup_age[variable == "lwblc", `:=`(shift = exp(shift), shift_lo = exp(shift_lo), shift_hi = exp(shift_hi))]
t4 <- sup_age[, .(variable, method, txt = paste0(fmt_set(shift, shift_lo, shift_hi, type, fcase(variable == "temp", 2, variable == "lwblc", 3, default = 1),
                                                         lower = fifelse(variable == "lwblc", 0, -Inf)),
                                                 fifelse(outside, "\u2020", ""), fifelse(variable == "lwblc", "\u00a7", "")))] %>%
  dcast(variable ~ method, value.var = "txt")
t4 <- merge(t4, sup_age[method == "MDLM-lambda", .(variable, p = fmt_p(shift_p),
                                                   lift = fmt_ci(lift, lift_lo, lift_hi, 3))], by = "variable")
t4 <- merge(t4, sup_age[method == "QR", .(variable, lift_q = fmt_ci(lift, lift_lo, lift_hi, 3))], by = "variable")
t4 <- t4[match(varlist$Exposure, variable)][, Exposure := sapply(variable, lab_of)]
t4 <- t4[, .(Exposure, QR, `MDLM-lambda`, p, GAM, lift_q, lift)]
ft_list[["Table4"]] <- flextable(t4) %>%
  set_header_labels(values = list(Exposure = "Exposure", QR = meth_lab[["QR"]], `MDLM-lambda` = meth_lab[["MDLM-lambda"]],
                                  p = "P", GAM = "GAM", lift_q = meth_lab[["QR"]], lift = meth_lab[["MDLM-lambda"]])) %>%
  add_header_row(values = c("", "Shift of the nadir per 10 years of age (95% CI)", "Change in the floor per 10 years (95% CI)"),
                 colwidths = c(1, 4, 2)) %>%
  align(j = 1, align = "left", part = "body") %>% align(j = 2:7, align = "center", part = "body") %>%
  set_caption("Table 4. Age and the exposure value associated with the shortest stay: shift of the nadir and lift of the floor") %>%
  add_footer_lines(c(
    "Model: \u03bc^\u03bb = \u03b8\u2080 + \u03b8\u2081x + \u03b8\u2082x\u00b2 + \u03b8\u2083xw + \u03b8\u2084w + \u03b8\u2085w\u00b2, a quadratic form in (1, x, w), with x the exposure centred at its median and divided by its SD s, and w = (age \u2212 60)/10. Shift of the nadir per 10 years = \u2212s\u03b8\u2083/(2\u03b8\u2082), in exposure units. Change in the floor = (floor at age 70 \u2212 floor at age 50)/2, on the log length-of-stay scale.",
    "Intervals: Fieller for the shift in quadratic regression (sets can be unbounded); delta method otherwise, with the joint (\u03b8, \u03bb) covariance when \u03bb is estimated (sandwich covariance: observed-Hessian bread, HC3 residuals); GAM (tensor-product smooth of exposure and age, REML): (nadir at age 70 \u2212 nadir at age 50)/2, percentiles of 1000 posterior draws. P: Wald test of zero shift for the MDLM with \u03bb estimated, with the delta-method standard error.",
    "\u2020 Vertex at age 50 or 70 outside the central 99% of the exposure. \u00a7 White blood cell count analysed on the log scale: ratio of nadirs per 10 years, with P for the shift on the log scale.")) %>%
  ft_style()

## Table S9: the age model of Table 4 with the speed allowed to change with age
stopifnot(!sup_speed$bnd, !sup_speed$bnd2, sup_speed$curv_pos)      # lambda inside its range in both models; a minimum at ages 50 and 70
sup_speed[variable == "lwblc", `:=`(shift = exp(shift), shift_lo = exp(shift_lo), shift_hi = exp(shift_hi))]
dg4 <- function(v) fcase(v == "temp", 2, v == "lwblc", 3, default = 1)
neg9 <- sup_speed[n_neg > 0][match(intersect(varlist$Exposure, variable), variable)]   # exposures whose coefficient turns negative in the data
tS9 <- merge(sup_age[method == "MDLM-lambda", .(variable, sh_c = fmt_ci(shift, shift_lo, shift_hi, dg4(variable)), li_c = fmt_ci(lift, lift_lo, lift_hi, 3))],
             sup_speed[, .(variable, sp = fmt_ci(100 * speed, 100 * speed_lo, 100 * speed_hi, 0), p = fmt_p(speed_p),
                           sh_s = fmt_ci(shift, shift_lo, shift_hi, dg4(variable)), li_s = fmt_ci(lift, lift_lo, lift_hi, 3))], by = "variable")
tS9 <- tS9[match(varlist$Exposure, variable)][, Exposure := sapply(variable, lab_of)][, .(Exposure, sp, p, sh_c, sh_s, li_c, li_s)]
ft_list[["TableS9"]] <- flextable(tS9) %>%
  set_header_labels(values = list(Exposure = "Exposure", sp = "Change in the coefficient of x\u00b2 per 10 years, % (95% CI)", p = "P",
                                  sh_c = "Common speed", sh_s = "Speed by age", li_c = "Common speed", li_s = "Speed by age")) %>%
  add_header_row(values = c("", "", "", "Shift of the nadir per 10 years (95% CI)", "Change in the floor per 10 years (95% CI)"),
                 colwidths = c(1, 1, 1, 2, 2)) %>%
  align(j = 1, align = "left", part = "body") %>% align(j = 2:7, align = "center", part = "body") %>%
  set_caption("Table S9. Age and the exposure value associated with the shortest stay, with the speed allowed to change with age") %>%
  add_footer_lines(c(
    "MDLM with \u03bb estimated. Common speed: the model of Table 4, \u03bc^\u03bb = \u03b8\u2080 + \u03b8\u2081x + \u03b8\u2082x\u00b2 + \u03b8\u2083xw + \u03b8\u2084w + \u03b8\u2085w\u00b2, with x the exposure centred at its median and divided by its SD s, and w = (age \u2212 60)/10. Speed by age: the same with \u03b8\u2086x\u00b2w added, so that the coefficient of x\u00b2, the squared speed on the link scale, is \u03b8\u2082 + \u03b8\u2086w; this term lies outside the quadratic form in (1, x, w).",
    "Change in the coefficient of x\u00b2 per 10 years, 100\u03b8\u2086/\u03b8\u2082, relative to its value at age 60; P, Wald test of \u03b8\u2086/\u03b8\u2082 = 0. Shift of the nadir per 10 years = (nadir at age 70 \u2212 nadir at age 50)/2, in exposure units (\u2212s\u03b8\u2083/(2\u03b8\u2082) with a common speed). Change in the floor = (floor at age 70 \u2212 floor at age 50)/2, on the log length-of-stay scale. White blood cell count analysed on the log scale: ratio of nadirs per 10 years.",
    paste0("The coefficient of x\u00b2 was positive at ages 50 to 70 for every exposure, but its linear change makes it negative, so that the model has no nadir, above about age ",
           and_list(paste0(fmt(neg9$age0, 0), " for ", tolower(sapply(neg9$variable, function(v) sub(" \\(.*$", "", lab_of(v)))))), " (",
           and_list(neg9$n_neg), " patients beyond the unrounded thresholds)."),
    "\u03bb estimated by profile least squares over [0.25, 64], inside its range in every model; intervals by the delta method with the joint (\u03b8, \u03bb) covariance (sandwich covariance: observed-Hessian bread, HC3 residuals).")) %>%
  ft_style()

## Table S7: least-squares smoothers; Table S8: outcome in log hours
tS7 <- sup_bench[, .(variable, method, txt = paste0(fmt_ci(est, lo, hi, dig[variable]), fifelse(edge, "\u2020", "")))] %>%
  dcast(variable ~ method, value.var = "txt")
tS7 <- merge(tS7, sup_bench[method == "FP", .(variable, powers)], by = "variable")
tS7 <- tS7[match(varlist$Exposure, variable)][, Exposure := sapply(variable, lab_of)][, .(Exposure, RCS, FP, powers)]
ft_list[["TableS7"]] <- flextable(tS7) %>%
  set_header_labels(values = list(Exposure = "Exposure", RCS = "Restricted cubic spline", FP = "Fractional polynomial",
                                  powers = "Fractional polynomial powers")) %>%
  add_header_row(values = c("", "Nadir (95% CI)", ""), colwidths = c(1, 2, 1)) %>%
  align(j = 1, align = "left", part = "body") %>% align(j = 2:4, align = "center", part = "body") %>%
  set_caption("Table S7. SUPPORT hospital survivors: nadirs from two least-squares smoothers") %>%
  add_footer_lines(c(
    "Outcome, exposures and scaling as in Table 3. Restricted cubic spline with knots at the 5th, 35th, 65th and 95th percentiles of the exposure; second-degree fractional polynomial with the pair of powers from {\u22122, \u22121, \u22120.5, 0, 0.5, 1, 2, 3} with the smallest residual sum of squares (power 0, logarithm; a repeated power p, x^p and x^p log x), on the standardised exposure shifted to be positive; both fitted by least squares.",
    "Nadir: minimiser over a grid of 801 points spanning the central 99% of the exposure. Intervals: 2.5th and 97.5th percentiles of the grid minimisers of 1000 draws from the normal approximation to the coefficients with HC3 covariance; for the fractional polynomial, conditional on the selected powers. \u2020 Minimiser at an end of the grid: the fitted curve has no interior minimum.")) %>%
  ft_style()
tS8 <- sup_units[, .(variable, scale, lam = paste0(fmt_ci(lambda, lam_lo, lam_hi, 1), fifelse(bnd, "\u2021", "")),
                     nad = fmt_ci(est, lo, hi, dig[variable]))] %>%
  dcast(variable ~ scale, value.var = c("lam", "nad"))
tS8 <- tS8[match(varlist$Exposure, variable)][, Exposure := sapply(variable, lab_of)][, .(Exposure, lam_days, lam_hours, nad_days, nad_hours)]
ft_list[["TableS8"]] <- flextable(tS8) %>%
  set_header_labels(values = list(Exposure = "Exposure", lam_days = "Log days", lam_hours = "Log hours",
                                  nad_days = "Log days", nad_hours = "Log hours")) %>%
  add_header_row(values = c("", "\u03bb (95% CI)", "Nadir (95% CI)"), colwidths = c(1, 2, 2)) %>%
  align(j = 1, align = "left", part = "body") %>% align(j = 2:5, align = "center", part = "body") %>%
  set_caption("Table S8. SUPPORT hospital survivors: the MDLM with \u03bb estimated, with length of stay in days or in hours") %>%
  add_footer_lines(c(
    "Outcome: log length of stay in days (as in Table 3) or in hours, which adds log 24 to every outcome value; exposures and scaling as in Table 3. \u03bb estimated by profile least squares over [0.25, 64] (days) or [0.25, 256] (hours).",
    "Intervals: delta method with the joint (\u03b8, \u03bb) covariance (sandwich covariance: observed-Hessian bread and HC3 residuals); interval for \u03bb on the log scale. \u2021 \u03bb at the boundary of the search interval.")) %>%
  ft_style()

## Kim (2018) example: 996-patient SUPPORT teaching subset (Dupont 2009)
dp <- out.dupont[!is.na(map)]
Xd <- cbind("(Intercept)" = 1, x = dp$map, "x^2" = dp$map^2); nvd <- nadir_vectors(Xd, "x")
fd_m <- fit_pq(dp$loglos, Xd, 2, x = dp$map); fd_q <- fit_pq(dp$loglos, Xd, 1)
nd_m <- fieller(fd_m$theta, vcov_pq(fd_m), nvd$a, nvd$b); nd_q <- fieller(fd_q$theta, vcov_pq(fd_q), nvd$a, nvd$b)
dupont <- list(n = nrow(dp), mdlm = nd_m, qr = nd_q, shape = shape_pq(fd_m$theta, 2),
               slope = sqrt(fd_m$theta[[3]]), rss = c(QR = fd_q$rss, MDLM = fd_m$rss))

## =======================================================================================
## 4. Application: imaginary axis, wages and age (SLID, Ontario 1994)
## =======================================================================================
sl <- out.slid[!is.na(age) & !is.na(wages)]
xs_ <- (sl$age - 40) / 10; ys_ <- sl$wages; male <- as.numeric(sl$sex == "Male")
Xs <- cbind(F = 1 - male, M = male, "x:F" = xs_ * (1 - male), "x:M" = xs_ * male,
            "x^2:F" = xs_^2 * (1 - male), "x^2:M" = xs_^2 * male)
peak_vec <- function(g) {
  a <- b <- setNames(rep(0, ncol(Xs)), colnames(Xs)); a[paste0("x:", g)] <- 1; b[paste0("x^2:", g)] <- 2
  list(a = a, b = b)
}
pk <- lapply(c(F = "F", M = "M"), peak_vec)
sq <- fit_pq(ys_, Xs, 1, int_cols = 1:2); sm <- fit_pq(ys_, Xs, 2, int_cols = 1:2, x = xs_, groups = male)
slm <- fit_lambda(ys_, Xs, int_cols = 1:2, x = xs_, groups = male)
slid_fits <- list(QR = list(f = sq, V = vcov_pq(sq)), MDLM = list(f = sm, V = vcov_pq(sm)),
                  "MDLM-lambda" = list(f = slm, V = slm$V))
slid_peak <- rbindlist(lapply(names(slid_fits), function(mth) {
  f <- slid_fits[[mth]]$f; V <- slid_fits[[mth]]$V
  fF <- fieller(f$theta, V, pk$F$a, pk$F$b); fM <- fieller(f$theta, V, pk$M$a, pk$M$b)
  gd <- fM$grad - fF$grad; d <- fM$est - fF$est; se <- sqrt(drop(crossprod(gd, V %*% gd)))
  use_delta <- mth == "MDLM-lambda"
  data.table(method = mth, group = c("Female", "Male", "Difference"),
             est = c(40 + 10 * fF$est, 40 + 10 * fM$est, 10 * d),
             lo = c(40 + 10 * (if (use_delta) fF$est - 1.96 * fF$se else fF$lo),
                    40 + 10 * (if (use_delta) fM$est - 1.96 * fM$se else fM$lo), 10 * (d - 1.96 * se)),
             hi = c(40 + 10 * (if (use_delta) fF$est + 1.96 * fF$se else fF$hi),
                    40 + 10 * (if (use_delta) fM$est + 1.96 * fM$se else fM$hi), 10 * (d + 1.96 * se)),
             type = c(if (use_delta) "bounded" else fF$type, if (use_delta) "bounded" else fM$type, "bounded"),
             qxx = c(f$theta[["x^2:F"]], f$theta[["x^2:M"]], NA))
}))
sexf <- factor(sl$sex)
gs <- gam(y ~ sexf + s(x, by = sexf, k = 10, bs = "cr"), data = data.frame(y = ys_, x = xs_, sexf = sexf), method = "REML")
gnd <- lapply(levels(sexf), function(k) {
  r <- quantile(xs_[sexf == k], c(0.005, 0.995))
  data.frame(x = seq(r[1], r[2], length.out = 801), sexf = factor(k, levels = levels(sexf)))
})
gpk <- nadir_gam(gs, gnd, peak = TRUE)
gdd <- 10 * (gpk[[2]]$draws - gpk[[1]]$draws)
slid_peak <- rbind(slid_peak, data.table(
  method = "GAM", group = c("Female", "Male", "Difference"),
  est = c(40 + 10 * gpk[[1]]$est, 40 + 10 * gpk[[2]]$est, 10 * (gpk[[2]]$est - gpk[[1]]$est)),
  lo = c(40 + 10 * quantile(gpk[[1]]$draws, .025), 40 + 10 * quantile(gpk[[2]]$draws, .025), quantile(gdd, .025)),
  hi = c(40 + 10 * quantile(gpk[[1]]$draws, .975), 40 + 10 * quantile(gpk[[2]]$draws, .975), quantile(gdd, .975)),
  type = "bounded", qxx = NA_real_))
## peak height (the lift between sexes) with lambda estimated
ph <- function(g) function(p) {
  la <- p[["lambda"]]; tau <- -p[[paste0("x:", g)]] / (2 * p[[paste0("x^2:", g)]])
  (p[[g]] + p[[paste0("x:", g)]] * tau + p[[paste0("x^2:", g)]] * tau^2)^(1 / la)
}
pslm <- c(slm$theta, lambda = slm$lambda)
slid_height <- rbind(
  data.table(group = "Female", t(delta_fun(ph("F"), pslm, slm$V_joint))),
  data.table(group = "Male", t(delta_fun(ph("M"), pslm, slm$V_joint))),
  data.table(group = "Difference", t(delta_fun(function(p) ph("M")(p) - ph("F")(p), pslm, slm$V_joint))))
sll <- sqrt(slm$V_joint["lambda", "lambda"])
slid_lambda <- c(est = slm$lambda, lo = slm$lambda * exp(-1.96 * sll / slm$lambda), hi = slm$lambda * exp(1.96 * sll / slm$lambda))
slid_asym <- asym_test(slm, xs_)                                     # pooled cubic direction, both sexes
slid_rss <- c(QR = sq$rss, MDLM = sm$rss, "MDLM-lambda" = slm$rss, GAM = sum(residuals(gs)^2))
## lambda estimated separately in each sex: the remedy of Study 2, scenario E, for arms that may differ
slid_sep <- rbindlist(lapply(c(Female = 0, Male = 1), function(g) {
  i <- male == g; x <- xs_[i]
  f <- fit_lambda(ys_[i], cbind(1, x, x^2), x = x)
  p <- fieller(f$theta, f$V, c(0, 1, 0), c(0, 0, 2))        # delta-method se from the joint sandwich over (theta, lambda)
  data.table(lambda = f$lambda, tau = p$est, se = p$se, boundary = f$at_boundary)
}), idcol = "group")
slid_sep <- rbind(slid_sep[, .(group, lambda, est = 40 + 10 * tau, lo = 40 + 10 * (tau - 1.96 * se), hi = 40 + 10 * (tau + 1.96 * se), boundary)],
                  slid_sep[, .(group = "Difference", lambda = NA_real_, est = 10 * diff(tau), lo = 10 * (diff(tau) - 1.96 * sqrt(sum(se^2))),
                               hi = 10 * (diff(tau) + 1.96 * sqrt(sum(se^2))), boundary = NA)])
## common exponent and a common link-scale coefficient q_xx of age^2 (the restriction of Study 2, scenario D)
Xc <- cbind(F = 1 - male, M = male, "x:F" = xs_ * (1 - male), "x:M" = xs_ * male, "x^2" = xs_^2)
fc <- fit_lambda(ys_, Xc, int_cols = 1:2, x = xs_, groups = male)
pcF <- fieller(fc$theta, fc$V, c(0, 0, 1, 0, 0), c(0, 0, 0, 0, 2)); pcM <- fieller(fc$theta, fc$V, c(0, 0, 0, 1, 0), c(0, 0, 0, 0, 2))
gc <- pcM$grad - pcF$grad; dc <- pcM$est - pcF$est
slid_D <- data.table(group = c("Female", "Male", "Difference"), lambda = fc$lambda,
                     est = c(40 + 10 * pcF$est, 40 + 10 * pcM$est, 10 * dc),
                     se = 10 * c(pcF$se, pcM$se, sqrt(drop(crossprod(gc, fc$V %*% gc)))))[, `:=`(lo = est - 1.96 * se, hi = est + 1.96 * se)]
## Test of the restriction. With lambda estimated, theta scales as c^lambda when the wage is multiplied by c, so a Wald test of
## the difference q_xx(F) - q_xx(M) depends on the currency unit; the ratio q_xx(F) / q_xx(M) is scale-free (Proposition 4)
## and is tested on the log scale with the delta method.
gq <- setNames(rep(0, ncol(Xs)), colnames(Xs)); gq[["x^2:F"]] <- 1 / slm$theta[["x^2:F"]]; gq[["x^2:M"]] <- -1 / slm$theta[["x^2:M"]]
lr <- log(slm$theta[["x^2:F"]] / slm$theta[["x^2:M"]]); lr_se <- sqrt(drop(crossprod(gq, slm$V %*% gq)))
slid_ratio <- c(est = exp(lr), lo = exp(lr - qnorm(.975) * lr_se), hi = exp(lr + qnorm(.975) * lr_se), p = 2 * pnorm(-abs(lr / lr_se)))
## the Wald test of the difference with wages in units of 20 CAD, 1 CAD and 1 cent: the same data give three P values
ceq <- c(0, 0, 0, 0, 1, -1)
slid_units <- rbindlist(lapply(c(20, 1, 0.01), function(u) {
  f <- fit_lambda(ys_ / u, Xs, int_cols = 1:2, x = xs_, groups = male)
  data.table(unit = u, lambda = f$lambda, ratio = f$theta[["x^2:F"]] / f$theta[["x^2:M"]],
             p_diff = 2 * pnorm(-abs(sum(ceq * f$theta) / sqrt(drop(crossprod(ceq, f$V %*% ceq))))))
}))
stopifnot(diff(range(slid_units$lambda)) < 1e-3, diff(range(slid_units$ratio)) < 1e-3 * abs(slid_ratio[["est"]]))
print(slid_ratio); print(slid_units)

t5 <- slid_peak[, .(method, group, txt = fmt_set(est, lo, hi, type, 1))] %>% dcast(group ~ method, value.var = "txt")
t5 <- merge(t5, slid_height[, .(group, height = fmt_ci(est, lo, hi, 2))], by = "group")
t5 <- t5[match(c("Female", "Male", "Difference"), group)][group == "Difference", group := "Difference (male \u2212 female)"]
t5 <- t5[, .(group, QR, MDLM, `MDLM-lambda`, GAM, height)]
ft_list[["Table5"]] <- flextable(t5) %>%
  set_header_labels(values = list(group = "", QR = meth_lab[["QR"]], MDLM = meth_lab[["MDLM"]],
                                  `MDLM-lambda` = meth_lab[["MDLM-lambda"]], GAM = "GAM",
                                  height = "Peak wage, MDLM (\u03bb estimated)")) %>%
  add_header_row(values = c("", "Age at the peak wage, years (95% CI)", "CAD per hour (95% CI)"), colwidths = c(1, 4, 1)) %>%
  align(j = 1, align = "left", part = "body") %>% align(j = 2:6, align = "center", part = "body") %>%
  set_caption("Table 5. Age at the peak of the wage profile by sex: an inverted U from an imaginary exposure axis (SLID, Ontario 1994)") %>%
  add_footer_lines(c(
    sprintf("Outcome: composite hourly wage; n = %s employed respondents (%s women, %s men). Age centred at 40 years and scaled per 10 years; sex-specific link-scale quadratics with a common \u03bb (estimated \u03bb = %s). The coefficient of age\u00b2 is negative in every fit (q\u2093\u2093 < 0), so age runs along an imaginary axis.",
            big(nrow(sl)), big(sum(male == 0)), big(sum(male == 1)),
            fmt_ci(slid_lambda[["est"]], slid_lambda[["lo"]], slid_lambda[["hi"]], 2)),
    "Intervals: Fieller for each sex (quadratic, MDLM with \u03bb = 2); delta method for the difference and for MDLM with \u03bb estimated (joint (\u03b8, \u03bb) covariance); percentiles of 1000 posterior draws of the grid maximisers (GAM with sex-specific cubic regression splines, REML). Sandwich covariance: observed-Hessian bread and HC3 residuals.")) %>%
  ft_style()

## SLID curves and yearly means for the figure
slid_curve <- rbindlist(lapply(c("Female", "Male"), function(k) {
  r <- range(sl$age[sl$sex == k]); a <- seq(r[1], r[2], length.out = 300); x0 <- (a - 40) / 10
  isM <- as.numeric(k == "Male")
  Xg <- cbind(1 - isM, isM, x0 * (1 - isM), x0 * isM, x0^2 * (1 - isM), x0^2 * isM)
  data.table(sex = k, age = a, QR = drop(Xg %*% sq$theta), MDLM = sqrt(pmax(drop(Xg %*% sm$theta), 0)),
             "MDLM-lambda" = pmax(drop(Xg %*% slm$theta), 0)^(1 / slm$lambda),
             GAM = predict(gs, data.frame(x = x0, sexf = factor(k, levels = levels(sexf)))))
})) %>% melt(id.vars = c("sex", "age"), variable.name = "method", value.name = "mu", variable.factor = FALSE)
slid_means <- sl[, .(wages = mean(wages), nb = .N), by = .(sex, age)]

## =======================================================================================
## 5. Population values for Section 3.5 (no sampling): least-squares vertices under a design
## =======================================================================================
## design on a fine grid: normal N(m, 1), or uniform with mean m and variance 1 (half-width sqrt(3))
design <- function(m, type) {
  x <- if (type == "normal") seq(m - 10, m + 10, length.out = 40001) else seq(m - sqrt(3), m + sqrt(3), length.out = 40001)
  w <- if (type == "normal") dnorm(x, m) else rep(1, length(x))
  w[c(1, length(w))] <- w[c(1, length(w))] / 2                     # trapezoid rule
  list(x = x, w = w / sum(w))
}
## vertex of the population least-squares fit of q(x)^(1/lambda), q = c + b (x - v)^2, to the true mean g
pop_vertex <- function(g, lambda, m, type) {
  d <- design(m, type); y <- g(d$x)
  if (lambda == 1) { cf <- lm.wfit(cbind(1, d$x, d$x^2), y, d$w)$coefficients; return(unname(-cf[2] / (2 * cf[3]))) }
  crit <- function(p) { q <- p[1] + p[2] * (d$x - p[3])^2; if (p[1] <= 0 || p[2] <= 0) return(1e10); sum(d$w * (q^(1 / lambda) - y)^2) }
  fits <- lapply(c(-0.5, 0, 0.5), function(v) optim(c(1, 1, v), crit, control = list(reltol = 1e-15, maxit = 50000)))
  fits[[which.min(sapply(fits, `[[`, "value"))]]$par[3]
}
g_straight <- function(x) sqrt(1 + 2 * x^2); g_quad <- function(x) 1 + 0.5 * x^2; g_log16 <- function(x) (1 + 16 * x^2)^(1 / 16)
## Proposition 5: Newton step m - G'(m)/G''(m), with G the true mean smoothed by N(0, 1), by numerical derivatives
G <- function(g, t) { d <- design(t, "normal"); sum(d$w * g(d$x)) }
newton <- function(g, m, e = 1e-3) {
  g1 <- (G(g, m + e) - G(g, m - e)) / (2 * e); g2 <- (G(g, m + e) - 2 * G(g, m) + G(g, m - e)) / e^2
  c(vertex = m - g1 / g2, G2 = g2)
}
pop <- list(
  newton = rbindlist(lapply(c(0.5, 1, 1.5), function(m) data.table(m = m, newton = newton(g_straight, m)[["vertex"]],
                                                                   ols = pop_vertex(g_straight, 1, m, "normal")))),
  G2_log16 = sapply(c(0.5, 1, 1.5), function(m) newton(g_log16, m)[["G2"]]),
  design = rbindlist(lapply(c(0.1, 0.2, 0.3, 0.4, 0.5, 0.75, 1), function(m) data.table(
    m = m, qr_normal = pop_vertex(g_straight, 1, m, "normal"), qr_uniform = pop_vertex(g_straight, 1, m, "uniform"),
    mdlm_normal = pop_vertex(g_quad, 2, m, "normal"), mdlm_uniform = pop_vertex(g_quad, 2, m, "uniform")))))
stopifnot(max(abs(pop$newton$newton - pop$newton$ols)) < 1e-4)  # Proposition 5 agrees with direct least squares
## mean of the uniform design at which the vertex of quadratic regression fitted to straight arms crosses the true nadir
pop$uniform_root <- uniroot(function(m) pop_vertex(g_straight, 1, m, "uniform"), c(0.5, 0.75), tol = 1e-10)$root

## Smoothers of Study 2 in the limit (no sampling): each fitted by least squares to the true mean of a group under that
## group's exposure distribution, x ~ N(-0.75, 1) or N(0.75, 1), with the scenarios of R/simulation.R; nadir: minimiser
## over the central 99% of the group's exposure.
## Restricted cubic spline: k knots at the equally spaced percentiles from the 5th to the 95th (Harrell's defaults), of
## each group's exposure (as in the simulation) or of the equal mixture of the two; coefficients fitted in each group.
## Local quadratic: at each point, a quadratic fitted with tricube weights to the nearest fraction (span) of the group's
## exposure distribution, the limit of loess with degree 2.
scen2p <- data.table(scenario = c("A", "B", "C", "D", "E", "F"), arms0 = c("s", "q", "s", "s", "q", "a"), arms1 = c("s", "q", "s", "s", "s", "a"),
                     tau0 = c(0, 0, -0.25, 0, 0, 0), tau1 = c(0, 0, 0.25, 0, 0, 0), h1 = c(1.5, 1.5, 1.5, 1.5, 1.5, 1),
                     sp1 = c(sqrt(2), sqrt(2), sqrt(2), sqrt(2) / 2, sqrt(2), sqrt(2)))
mu2 <- function(sc, g) {                                       # true mean in group g (0 or 1) of scenario sc
  s <- scen2p[scenario == sc]; tau <- c(s$tau0, s$tau1)[g + 1]; h <- c(1, s$h1)[g + 1]; sp <- c(sqrt(2), s$sp1)[g + 1]
  switch(c(s$arms0, s$arms1)[g + 1], s = function(x) sqrt(h^2 + sp^2 * (x - tau)^2), q = function(x) h + 0.5 * (x - tau)^2,
         a = function(x) sqrt(h^2 + sp^2 * (x - tau)^2) + 0.5 * (x - tau))      # F: the asymmetric curve of Study 1
}
q_mix <- function(p) sapply(p, function(pp) uniroot(function(x) (pnorm(x + 0.75) + pnorm(x - 0.75)) / 2 - pp, c(-10, 10), tol = 1e-12)$root)
rcs_pop <- function(m, kn, g) {
  d <- design(m, "normal"); b <- lm.wfit(rcs_basis(d$x, kn), g(d$x), d$w)$coefficients
  r <- qnorm(c(.005, .995), m); gx <- seq(r[1], r[2], length.out = 100001)
  gx[which.min(drop(rcs_basis(gx, kn) %*% b))]
}
lq_value <- function(x0, m, span, g) {
  dd <- uniroot(function(dd) pnorm(x0 + dd, m) - pnorm(x0 - dd, m) - span, c(1e-6, 30), tol = 1e-12)$root
  x <- seq(x0 - dd, x0 + dd, length.out = 4001); w <- pmax(1 - abs((x - x0) / dd)^3, 0)^3 * dnorm(x, m)
  lm.wfit(cbind(1, x - x0, (x - x0)^2), g(x), w)$coefficients[[1]]
}
lq_pop <- function(m, span, g) {
  r <- qnorm(c(.005, .995), m); gx <- seq(r[1], r[2], length.out = 801)
  i <- which.min(sapply(gx, lq_value, m = m, span = span, g = g))
  if (i %in% c(1, length(gx))) return(gx[i])
  optimize(lq_value, gx[c(i - 1, i + 1)], m = m, span = span, g = g, tol = 1e-9)$minimum
}
rcs_rows <- CJ(scenario = scen2p$scenario, k = 4:6, placement = c("group", "pooled"), sorted = FALSE)
pop$rcs2 <- rbindlist(lapply(seq_len(nrow(rcs_rows)), function(i) {
  r <- rcs_rows[i]; p <- seq(0.05, 0.95, length.out = r$k)
  t <- sapply(0:1, function(g) { m <- c(-0.75, 0.75)[g + 1]; rcs_pop(m, if (r$placement == "pooled") q_mix(p) else qnorm(p, m), mu2(r$scenario, g)) })
  cbind(r, t0 = t[1], t1 = t[2])
}))[, diff := t1 - t0]
lq_rows <- CJ(scenario = scen2p$scenario, span = c(0.3, 0.5, 0.75), sorted = FALSE)
pop$lq2 <- rbindlist(lapply(seq_len(nrow(lq_rows)), function(i) {
  r <- lq_rows[i]; t <- sapply(0:1, function(g) lq_pop(c(-0.75, 0.75)[g + 1], r$span, mu2(r$scenario, g)))
  cbind(r, t0 = t[1], t1 = t[2])
}))[, diff := t1 - t0]
## the limits with the knots of the simulation against the simulation means at n = 4000
pop$rcs_check <- merge(pop$rcs2[k == 4 & placement == "group", .(scenario, diff)], s2[method == "RCS" & n == 4000, .(scenario, mdiff)],
                       by = "scenario")[, max(abs(diff - mdiff))]
## Scenario E with a common exponent in the limit: a link-scale quadratic in each group and one lambda, by Gauss-Newton
## for each lambda (the criterion is convex for 1 <= lambda <= 2) and a one-dimensional search over lambda
pop_fit <- function(lambda, m, g) {
  d <- design(m, "normal"); sc <- sum(d$w * g(d$x)); y <- g(d$x) / sc; X <- cbind(1, d$x, d$x^2)   # y / its mean: moderate y^lambda
  crit <- function(th) { eta <- drop(X %*% th); if (!all(is.finite(eta)) || any(eta <= 0)) return(Inf); sum(d$w * (eta^(1 / lambda) - y)^2) }
  th <- lm.wfit(X, y^lambda, d$w)$coefficients
  if (!is.finite(crit(th))) th <- c(1, 0, 0)
  conv <- FALSE
  for (it in 1:500) {
    eta <- drop(X %*% th); J <- eta^(1 / lambda - 1) / lambda * X; r <- y - eta^(1 / lambda)
    if (sum(d$w * r^2) <= 1e-24 * sum(d$w * y^2)) { conv <- TRUE; break }                     # exact fit, as in fit_pq
    step <- lm.wfit(J, r, d$w)$coefficients
    if (!all(is.finite(step))) break                                                         # singular tangent plane: not converged
    ofs <- sqrt(sum(d$w * drop(J %*% step)^2) / sum(d$w * r^2))
    if (is.finite(ofs) && ofs < 1e-8) { conv <- TRUE; break }                                 # relative offset, as in fit_pq
    f0 <- crit(th); s <- 1
    while (crit(th + s * step) > f0 && s > 1e-12) s <- s / 2
    if (!is.finite(crit(th + s * step)) || crit(th + s * step) > f0) break                   # non-finite or increased criterion: not converged
    th <- th + s * step
  }
  c(value = crit(th) * sc^2, tau = unname(-th[2] / (2 * th[3])), conv = conv)
}
crit_E <- function(l) pop_fit(l, -0.75, mu2("E", 0))[["value"]] + pop_fit(l, 0.75, mu2("E", 1))[["value"]]
lam_E <- optimize(crit_E, c(1, 2), tol = 1e-10)$minimum
## no exponent of the estimator's grid of 25 over [0.25, 64] does better than the minimum found over [1, 2] (a grid of 241
## exponents over the same interval gave the same answer, but takes several minutes), and the fits at that minimum converged
gridE <- rbindlist(lapply(exp(seq(log(0.25), log(64), length.out = 25)), function(l) {
  a <- pop_fit(l, -0.75, mu2("E", 0)); b <- pop_fit(l, 0.75, mu2("E", 1))
  data.table(lambda = l, crit = a[["value"]] + b[["value"]], conv = a[["conv"]] == 1 & b[["conv"]] == 1)
}))
aE <- pop_fit(lam_E, -0.75, mu2("E", 0)); bE <- pop_fit(lam_E, 0.75, mu2("E", 1))
pop$scenE <- data.table(lambda = lam_E, t0 = aE[["tau"]], t1 = bE[["tau"]], crit = aE[["value"]] + bE[["value"]],
                        conv0 = aE[["conv"]] == 1, conv1 = bE[["conv"]] == 1)[, diff := t1 - t0]
stopifnot(min(gridE$crit) >= pop$scenE$crit, pop$scenE$conv0, pop$scenE$conv1)
pop$scenE_grid <- gridE
## Scenario F with lambda estimated in each group, in the limit: in each group the criterion on the estimator's grid of 25
## exponents over [0.25, 64], refined between the neighbours of its smallest value (true nadir -1/sqrt(14) in both groups)
pop$scenF <- rbindlist(lapply(0:1, function(g) {
  m <- c(-0.75, 0.75)[g + 1]; gF <- mu2("F", g); lg <- exp(seq(log(0.25), log(64), length.out = 25))
  cr <- sapply(lg, function(l) pop_fit(l, m, gF)[["value"]]); i <- which.min(cr)
  l <- exp(optimize(function(ll) pop_fit(exp(ll), m, gF)[["value"]], log(lg[c(max(i - 1, 1), min(i + 1, 25))]), tol = 1e-10)$minimum)
  a <- pop_fit(l, m, gF)
  data.table(group = g, lambda = l, tau = a[["tau"]], crit = a[["value"]], conv = a[["conv"]] == 1, grid_min = min(cr))
}))
stopifnot(pop$scenF$conv, pop$scenF$crit <= pop$scenF$grid_min)
pop$scenF_diff <- pop$scenF$tau[2] - pop$scenF$tau[1]
print(pop)

t6 <- rbind(pop$rcs2[, .(Smoother = "Restricted cubic spline", Tuning = paste0(k, " knots, ", placement, " percentiles"), scenario, val = fmt(diff, 3))],
            pop$lq2[, .(Smoother = "Local quadratic regression", Tuning = paste0("Span ", span), scenario, val = fmt(diff, 3))])
t6 <- dcast(t6[, Smoother := factor(Smoother, levels = c("Restricted cubic spline", "Local quadratic regression"))],
            Smoother + Tuning ~ scenario, value.var = "val")[, Smoother := as.character(Smoother)]
ft_list[["TableS5"]] <- flextable(t6) %>%
  add_header_row(values = c("", "", "Scenario"), colwidths = c(1, 1, ncol(t6) - 2)) %>%
  merge_v(j = "Smoother") %>% valign(j = 1, valign = "top") %>% align(j = 1:2, align = "left", part = "body") %>%
  align(j = 3:ncol(t6), align = "center", part = "body") %>%
  set_caption("Table S5. Simulation Study 2: population difference in nadirs (group 2 \u2212 group 1) from two least-squares smoothers with different tuning") %>%
  add_footer_lines(c(
    "Each smoother was fitted by least squares to the true mean of each group under that group's exposure distribution, x ~ N(\u22120.75, 1) or N(0.75, 1), without sampling; nadir, minimiser of the fitted curve over the central 99% of the group's exposure, on a grid of 100,001 points (spline) or by continuous minimisation (local quadratic). These population values approximate the large-sample limits of the estimators in Tables 2 and S6, which minimise over a grid of 801 points. Scenarios as in Table 2: true difference in nadirs 0 in A, B, D, E and F and 0.5 in C.",
    paste0("Restricted cubic spline: k knots at the equally spaced percentiles from the 5th to the 95th (the defaults of Harrell 2015: 5, 35, 65, 95 for k = 4; 5, 27.5, 50, 72.5, 95 for k = 5; 5, 23, 41, 59, 77, 95 for k = 6) of each group's exposure distribution (group percentiles, as in the simulation) or of the equal mixture of the two (pooled percentiles), with the coefficients fitted separately in each group. With four knots at the group percentiles these population values were within ", fmt(pop$rcs_check, 3), " of the mean differences at n = 4000 in Table 2."),
    "Local quadratic regression: at each point, a quadratic fitted with tricube weights to the nearest fraction (span) of the group's exposure distribution, the limit of loess with degree 2.")) %>%
  ft_style() %>% hline(i = 1, j = 3:ncol(t6), part = "header", border = fp_border_default(width = 0.75)) %>% fix_border_issues()

## Study 2 in finite samples: the spline with six knots and the local quadratic fit (R/simulation_smoothers.R, the data sets of
## Table 2), set beside the MDLM with lambda estimated in each group, the GAM and the four-knot spline of Table 2
sm2 <- readRDS("results/sim2_smooth_raw.rds")
meth7_lab <- c("MDLM-lambda, separate" = "MDLM (\u03bb estimated in each group)", GAM = "GAM", RCS = "Restricted cubic spline, 4 knots",
               "RCS, 6 knots" = "Restricted cubic spline, 6 knots", "Local quadratic, span 0.5" = "Local quadratic regression, span 0.5")
s7 <- rbind(sim2[use == TRUE & method %in% names(meth7_lab), .(scenario, n, method, diff, lo, hi, true_diff)],
            sm2[!is.na(diff), .(scenario, n, method, diff, lo, hi, true_diff)])[,
  .(mdiff = mean(diff), sdd = sd(diff), rej = 100 * mean(!(lo <= 0 & 0 <= hi)), cover = 100 * mean(lo <= true_diff & true_diff <= hi),
    nrep = .N), by = .(scenario, n, method)]
s7[, sd_ratio := sdd / sdd[method == "MDLM-lambda, separate"], by = .(scenario, n)]   # against lambda estimated in each group
## the two smoothers: a nadir in every replicate of every cell; the methods of Table 2 keep the replicates of Table 2
stopifnot(fsetequal(sm2[is.finite(diff), .(cell, rep, method)],
                    CJ(cell = unique(sim2$cell), rep = unique(sim2$rep), method = setdiff(names(meth7_lab), names(meth2_lab)))))
fmt7 <- function(x, d) fifelse(is.na(x), "\u2013", fmt(x, d))                       # local quadratic: no interval
t7 <- dcast(s7[, .(Scenario = scen_lab[scenario], Method = meth7_lab[method], n, Diff = fmt(mdiff, 3), SD = fmt(sdd, 3),
                   Reject = fmt7(rej, 1), Cover = fmt7(cover, 1))],
            Scenario + Method ~ n, value.var = c("Diff", "SD", "Reject", "Cover"))
t7[, Method := factor(Method, levels = meth7_lab)]; setorder(t7, Scenario, Method); t7[, Method := as.character(Method)]
setcolorder(t7, c("Scenario", "Method", paste0(c("Diff_", "SD_", "Reject_", "Cover_"), rep(c(1000, 4000), each = 4))))
ft_list[["TableS6"]] <- flextable(t7) %>%
  set_header_labels(values = setNames(as.list(c("Scenario", "Method", rep(c("Mean difference", "SD", "Reject (%)", "Cover (%)"), 2))),
                                      names(t7))) %>%
  add_header_row(values = c("", "", "n = 1000", "n = 4000"), colwidths = c(1, 1, 4, 4)) %>%
  merge_v(j = "Scenario") %>% valign(j = 1, valign = "top") %>% align(j = 1:2, align = "left", part = "body") %>%
  align(j = 3:10, align = "center", part = "body") %>%
  set_caption("Table S6. Simulation Study 2: difference in nadir from two smoothers with more flexibility, in finite samples") %>%
  add_footer_lines(c(
    "The data sets of Table 2: 2000 replicates for each scenario and sample size, with a true difference of 0.5 in C and 0 otherwise. The MDLM with \u03bb estimated in each group, the GAM and the restricted cubic spline with 4 knots are those of Table 2, over the same replicates.",
    "Restricted cubic spline with 6 knots: knots at the 5th, 23rd, 41st, 59th, 77th and 95th percentiles of each group's exposure, fitted by least squares in each group; nadir and percentile interval for the difference as for 4 knots. Local quadratic regression: loess of degree 2 with span 0.5 and tricube weights, computed directly at each point of the grid, in each group; nadir, minimiser over a grid of 801 points spanning the central 99% of the group's exposure; no interval was computed (\u2013).",
    "Mean difference, mean of the estimated difference (group 2 \u2212 group 1); SD, its empirical standard deviation across replicates (Monte Carlo standard error of a mean difference, SD/\u221a2000). Reject, percentage of 95% intervals that exclude 0 (type I error in A, B, D, E, F; power in C). Cover, percentage of 95% intervals that contain the true difference.")) %>%
  ft_style() %>% hline(i = 1, j = 3:10, part = "header", border = fp_border_default(width = 0.75)) %>% fix_border_issues()

## =======================================================================================
## 6. Figures
## =======================================================================================
plot_list <- list()
## Figure 1: the geometry -----------------------------------------------------------------
## path a_0 + a_x x with a_0 = (0, h) and a_x = (s, 0): a_0 is perpendicular to a_x, so tau = 0
pts <- data.table(x = -2:2)[, `:=`(p1 = x, p2 = 1)]
fA <- ggplot() +
  geom_segment(data = pts, aes(x = 0, y = 0, xend = p1, yend = p2), colour = "grey60",
               arrow = arrow(length = unit(0.1, "inches")), linewidth = 0.5) +
  geom_segment(aes(x = -2.7, y = 1, xend = 2.7, yend = 1), colour = "#0072B2", linewidth = 1.1) +
  geom_point(data = pts, aes(p1, p2), colour = "#0072B2", size = 2.4) +
  geom_text(data = pts, aes(p1, p2 + 0.22, label = paste0("x = ", gsub("-", "\u2212", x))), size = 3.6) +
  annotate("point", x = 0, y = 0, size = 2.5) + annotate("text", x = 0, y = -0.22, label = "O", size = 4.2) +
  annotate("text", x = 0.12, y = 0.5, label = "h", fontface = "italic", hjust = 0, size = 4.2) +
  annotate("text", x = 2.7, y = 0.78, label = "italic(a)[0] ~ '+' ~ italic(a)[x] * italic(x)", parse = TRUE, hjust = 1,
           colour = "#0072B2", size = 4.6) +
  coord_equal(xlim = c(-2.8, 2.8), ylim = c(-0.35, 1.35)) +
  labs(x = "First axis", y = "Second axis", title = "A. A straight path")
u <- seq(-3, 3, length.out = 601)
fB <- ggplot() +
  geom_line(aes(u, abs(u)), colour = "grey70", linetype = "22") +
  geom_line(aes(u, 1 + u^2 / 2, colour = "Parabola (\u03bb = 1)")) +
  geom_line(aes(u, sqrt(1 + u^2), colour = "Length (\u03bb = 2)")) +
  annotate("segment", x = 0, xend = 0, y = 0, yend = 1, linetype = "dotted") +
  annotate("text", x = 0.12, y = 0.5, label = "h", fontface = "italic", hjust = 0, size = 4.2) +
  annotate("text", x = 0, y = -0.22, label = "\u03c4", size = 4.2) +
  scale_colour_manual(values = c("Length (\u03bb = 2)" = "#0072B2", "Parabola (\u03bb = 1)" = "#E69F00"), name = NULL) +
  coord_cartesian(ylim = c(-0.25, 5)) + labs(x = "x", y = "Observed mean \u03bc(x)", title = "B. Its length") +
  theme(aspect.ratio = 0.8, legend.position = "inside", legend.position.inside = c(0.5, 0.97), legend.justification.inside = c(0.5, 1),
        legend.background = element_blank(), legend.text = element_text(size = 10), legend.key.height = unit(0.9, "lines"))
## C: a covariate along the path moves the nadir sideways (shift); one across the path raises the floor (lift)
fC <- ggplot() +
  geom_line(aes(u, 1 + sqrt(1 + u^2)), colour = "grey50", linetype = "22") +
  geom_line(aes(u, sqrt(1 + u^2)), colour = "#0072B2") +
  geom_line(aes(u, sqrt(1 + (u + 1)^2)), colour = "#D55E00") +
  geom_line(aes(u, sqrt(2^2 + u^2)), colour = "#009E73") +
  annotate("segment", x = c(0, -1), xend = c(0, -1), y = 0.6, yend = 0.93, colour = "grey60", linetype = "dotted") +
  annotate("segment", x = -0.04, xend = -0.96, y = 0.6, yend = 0.6, colour = "#D55E00", linewidth = 0.7,
           arrow = arrow(length = unit(0.07, "inches"), type = "closed")) +
  annotate("text", x = -0.5, y = 0.33, label = "shift", colour = "#D55E00", size = 4) +
  annotate("segment", x = 0, xend = 0, y = 1.07, yend = 1.93, colour = "#009E73", linewidth = 0.7,
           arrow = arrow(length = unit(0.07, "inches"), type = "closed")) +
  annotate("text", x = 0.16, y = 1.5, label = "lift", colour = "#009E73", size = 4, hjust = 0) +
  annotate("text", x = -2.95, y = 4.5, label = "additive (not MDLM)", colour = "grey35", size = 3.6, hjust = 0) +
  coord_cartesian(ylim = c(0, 4.7)) + scale_y_continuous(breaks = 0:4) +
  labs(x = "x", y = "Observed mean \u03bc(x)", title = "C. Shift and lift") +
  theme(aspect.ratio = 0.8)
lam_df <- rbindlist(lapply(c(1, 2, 4, 16), function(l) data.table(u = u, mu = (1 + 0.5 * l * u^2)^(1 / l), lam = l)))
lam_lev <- paste0("\u03bb = ", c(1, 2, 4, 16), c(" (quadratic)", " (MDLM)", "", ""))
lam_df[, lam_lab := factor(lam_lev[match(lam, c(1, 2, 4, 16))], levels = lam_lev)]
fD <- ggplot(lam_df, aes(u, mu, colour = lam_lab)) + geom_line() +
  scale_colour_manual(values = c("#E69F00", "#0072B2", "#56B4E9", "#CC79A7"), name = NULL) +
  coord_cartesian(ylim = c(0.8, 5)) + labs(x = "x", y = "Observed mean \u03bc(x)", title = "D. Exponent \u03bb") +
  theme(aspect.ratio = 0.8, legend.position = "inside", legend.position.inside = c(0.5, 0.97), legend.justification.inside = c(0.5, 1), legend.background = element_blank(),
        legend.text = element_text(size = 10), legend.key.height = unit(0.9, "lines"))
plot_list[["fig1_geometry"]] <- (fA / (fB | fC | fD) + plot_layout(heights = c(1, 1.1))) &
  theme(plot.title = element_text(size = 14))

## Figure 2: real and imaginary axes, one exposure ------------------------------------------
shp <- rbindlist(list(
  data.table(u = u, mu2 = 1 + u^2, panel = "A. Positive definite: U"),
  data.table(u = u, mu2 = u^2, panel = "B. Rank one: V, linear away from the vertex"),
  data.table(u = u, mu2 = 4 - u^2, panel = "C. Imaginary exposure axis: inverted U"),
  data.table(u = u, mu2 = u^2 - 1, panel = "D. Imaginary floor: concave branches")))
shp[, mu := fifelse(mu2 >= -1e-9, sqrt(pmax(mu2, 0)), NA_real_)]
shp[, eq := c("A. Positive definite: U" = "\u03bc\u00b2 = 1 + x\u00b2", "B. Rank one: V, linear away from the vertex" = "\u03bc\u00b2 = x\u00b2",
              "C. Imaginary exposure axis: inverted U" = "\u03bc\u00b2 = 4 \u2212 x\u00b2", "D. Imaginary floor: concave branches" = "\u03bc\u00b2 = x\u00b2 \u2212 1")[panel]]
## where mu^2 < 0 the mean is not defined (shaded)
undef <- data.table(panel = c("C. Imaginary exposure axis: inverted U", "C. Imaginary exposure axis: inverted U", "D. Imaginary floor: concave branches"),
                    xmin = c(-Inf, 2, -1), xmax = c(-2, Inf, 1))
undef_lab <- data.table(panel = c("C. Imaginary exposure axis: inverted U", "D. Imaginary floor: concave branches"),
                        x = c(2.6, 0), y = 0.35, lab = "\u03bc\u00b2 < 0")
plot_list[["fig2_signature"]] <- ggplot(shp, aes(u, mu)) +
  geom_rect(data = undef, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf), fill = "grey92", inherit.aes = FALSE) +
  geom_text(data = undef_lab, aes(x, y, label = lab), colour = "grey45", size = 3.8, inherit.aes = FALSE) +
  geom_line(colour = "#0072B2", linewidth = 1, na.rm = TRUE) +
  geom_text(data = unique(shp[, .(panel, eq)]), aes(x = 0, y = 3.4, label = eq), size = 4.5, inherit.aes = FALSE) +
  facet_wrap(~ panel, ncol = 2) + coord_cartesian(ylim = c(0, 3.6)) +
  labs(x = "x", y = "Observed mean \u03bc(x)") + theme(aspect.ratio = 0.7)

## Figure 3: Simulation Study 1 ----------------------------------------------------------------
f3d <- s1[n == 1000][, `:=`(Method = factor(meth1_lab[method], levels = meth1_lab[meth1]),
                             Arms = factor(shape_lab[shape], levels = shape_lab))]
f3d[, xd := offset + (as.integer(Method) - 3.5) * 0.028]          # the six methods side by side at each m
BIAS_LIM <- c(-2.1, 0.6); X3_LIM <- c(-0.12, 1.62)                 # the same horizontal range in both rows
## off-scale biases are drawn at the edge of the panel and labelled with their value (points outside the clipping
## region also crash the rvg vector device)
f3d[, bias_c := pmin(pmax(bias, BIAS_LIM[1]), BIAS_LIM[2])]
f3o <- f3d[bias != bias_c][order(abs(bias))]
f3o[, y_lab := bias_c + sign(bias_c) * (0.14 + 0.17 * (seq_len(.N) - 1)), by = .(Arms, offset)]   # stacked beyond the edge
p3a <- ggplot(f3d, aes(xd, bias_c, colour = Method, shape = Method)) + geom_hline(yintercept = 0, colour = "grey35", linetype = "22") +
  geom_line() + geom_point(size = 1.8) +
  geom_text(data = f3o, aes(xd + 0.05, y_lab, label = fmt(bias, 1)), size = 3, hjust = 1, show.legend = FALSE) +
  facet_wrap(~ Arms, nrow = 1) + scale_colour_manual(values = meth1_col) + scale_shape_manual(values = meth1_shp) +
  scale_x_continuous(breaks = mv, labels = c("0", "0.5", "1", "1.5")) +
  scale_y_continuous(expand = expansion(mult = c(0.2, 0.05))) + coord_cartesian(xlim = X3_LIM, ylim = BIAS_LIM) +
  labs(x = NULL, y = "Median bias of the nadir") +
  theme(aspect.ratio = 0.9, legend.position = "none", panel.spacing.x = unit(0.9, "lines"))
p3b <- ggplot(f3d, aes(xd, cover, colour = Method, shape = Method)) + geom_hline(yintercept = 95, colour = "grey35", linetype = "22") +
  geom_line() + geom_point(size = 1.8) + facet_wrap(~ Arms, nrow = 1) +
  scale_colour_manual(values = meth1_col, name = NULL) + scale_shape_manual(values = meth1_shp, name = NULL) +
  scale_x_continuous(breaks = mv, labels = c("0", "0.5", "1", "1.5")) + coord_cartesian(xlim = X3_LIM) +
  labs(x = "Mean of the exposure distribution (true nadir at 0; \u22120.27 for asymmetric arms)", y = "Coverage of 95% intervals (%)") +
  theme(aspect.ratio = 0.9, panel.spacing.x = unit(0.9, "lines")) + guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))
plot_list[["fig3_sim1"]] <- (p3a / p3b) & theme(strip.text = element_text(size = 10))

## Figure 4: Simulation Study 2 ----------------------------------------------------------------
f4d <- s2[, .(Scenario = factor(scen_lab[scenario], levels = scen_lab),
              Method = factor(meth2_lab[method], levels = rev(meth2_lab)), n = factor(n), rej)]
levels(f4d$Scenario) <- sub("^E\\. No shift, quadratic arms in group 1, straight arms in group 2$",
                            "E. No shift, quadratic and straight arms", levels(f4d$Scenario))
f4d[, yd := as.integer(Method) + fifelse(n == "1000", 0.17, -0.17)]   # the two sample sizes one above the other
plot_list[["fig4_sim2"]] <- ggplot(f4d, aes(rej, yd, shape = n, colour = n)) +
  geom_vline(data = data.table(Scenario = factor(levels(f4d$Scenario)[-3], levels = levels(f4d$Scenario)), v = 5),   # the null scenarios
             aes(xintercept = v), linetype = "22", colour = "grey35") +
  geom_point(size = 2.2) + facet_wrap(~ Scenario, ncol = 2) +
  scale_colour_manual(values = c("grey50", "black"), name = "n") + scale_shape_manual(values = c(1, 16), name = "n") +
  scale_x_sqrt(limits = c(0, 100), breaks = c(0, 5, 10, 25, 50, 75, 100), expand = expansion(mult = c(0.01, 0.03))) +   # opens up the region near 5%
  scale_y_continuous(breaks = seq_along(levels(f4d$Method)), labels = levels(f4d$Method), expand = expansion(add = 0.5)) +
  labs(x = "95% intervals that exclude a zero difference (%, square-root scale):\ntype I error in A, B, D, E and F; power in C", y = NULL) +
  theme(aspect.ratio = 0.45, strip.text = element_text(size = 10), axis.text.y = element_text(size = 9), panel.grid.major.y = element_blank(),
        legend.position = "bottom", legend.direction = "horizontal",
        legend.title = element_text(size = 12), legend.text = element_text(size = 11))

## Figure 5: SUPPORT ----------------------------------------------------------------------------
sup_lab <- setNames(sapply(varlist$Exposure, lab_of), varlist$Exposure)
lw_q <- setNames(c(1.7, 0.8, 0.8, 0.8), meth_lab)                # quadratic drawn wide underneath, visible where curves coincide
f5c <- sup_curve[, `:=`(Exposure = factor(sup_lab[variable], levels = sup_lab), Method = factor(meth_lab[method], levels = meth_lab))]
f5b <- sup_bins[, Exposure := factor(sup_lab[variable], levels = sup_lab)]
f5n <- sup_nadir[method == "MDLM-lambda"][, Exposure := factor(sup_lab[variable], levels = sup_lab)]
## distribution of each exposure over the plotted range (1st to 99th percentile), drawn as a band below the curves;
## integer-valued exposures get bins centred on integers
y5 <- range(c(f5b$y, f5c$mu)); band5 <- c(y5[1] - 0.30 * diff(y5), y5[1] - 0.06 * diff(y5))
f5h <- rbindlist(lapply(varlist$Exposure, function(v) {
  xr <- back(v)(out[!is.na(get(v)), get(v)]); r <- quantile(xr, c(0.01, 0.99), names = FALSE); xr <- xr[xr >= r[1] & xr <= r[2]]
  br <- if (all(xr == round(xr))) { w <- max(1, ceiling(diff(r) / 40)); seq(r[1] - 0.5, r[2] + w - 0.5, by = w) } else seq(r[1], r[2], length.out = 41)
  data.table(variable = v, xmin = head(br, -1), xmax = tail(br, -1), k = as.numeric(table(cut(xr, br, include.lowest = TRUE))))
}))[, h := band5[1] + (band5[2] - band5[1]) * k / max(k), by = variable][, Exposure := factor(sup_lab[variable], levels = sup_lab)]
plot_list[["fig5_support"]] <- ggplot() +
  geom_rect(data = f5h, aes(xmin = xmin, xmax = xmax, ymin = band5[1], ymax = h), fill = "grey80", colour = NA) +
  geom_point(data = f5b, aes(xr, y), colour = "grey55", size = 1.6) +
  geom_line(data = f5c[order(Method != meth_lab[["QR"]])], aes(xr, mu, colour = Method, linetype = Method, linewidth = Method)) +
  geom_vline(data = f5n, aes(xintercept = est), colour = "#009E73", linetype = "dotted") +
  facet_wrap(~ Exposure, scales = "free_x", ncol = 3) +
  scale_colour_manual(values = meth_col, name = NULL) + scale_linetype_manual(values = meth_lty, name = NULL) +
  scale_linewidth_manual(values = lw_q, name = NULL) +
  scale_y_continuous(breaks = pretty(y5)[pretty(y5) >= y5[1] - 0.05], expand = expansion(mult = c(0.02, 0.05))) +
  labs(x = NULL, y = "Mean log length of stay") + theme(aspect.ratio = 0.8)

## Figure 6: SLID -------------------------------------------------------------------------------
sex_lab <- c(Female = "Women", Male = "Men")
f6c <- slid_curve[, `:=`(Method = factor(meth_lab[method], levels = meth_lab), Sex = factor(sex_lab[sex], levels = sex_lab))]
f6m <- slid_means[, Sex := factor(sex_lab[as.character(sex)], levels = sex_lab)]
f6p <- slid_peak[group != "Difference" & method == "MDLM-lambda", .(Sex = factor(sex_lab[group], levels = sex_lab), est)]
Y6 <- 30; f6o <- f6m[wages > Y6]                                  # means above the plotted range: an arrow at the top
plot_list[["fig6_slid"]] <- ggplot() +
  geom_point(data = f6m[wages <= Y6], aes(age, wages, size = nb), colour = "grey55", alpha = 0.8, stroke = 0) +   # area ~ n
  geom_segment(data = f6o, aes(x = age, xend = age, y = Y6 - 2.2, yend = Y6 - 0.2), colour = "grey45",
               arrow = arrow(length = unit(0.07, "inches"), type = "closed")) +
  geom_text(data = f6o, aes(age - 0.8, Y6 - 1.2, label = paste0(formatC(wages, format = "f", digits = 1), " (n = ", nb, ")")),
            hjust = 1, size = 3.4, colour = "grey35") +
  geom_line(data = f6c[order(Method != meth_lab[["QR"]])], aes(age, mu, colour = Method, linetype = Method, linewidth = Method)) +
  geom_vline(data = f6p, aes(xintercept = est), colour = "#009E73", linetype = "dotted") +
  facet_wrap(~ Sex) + scale_size_area(max_size = 3.5, guide = "none") +
  scale_colour_manual(values = meth_col, name = NULL) + scale_linetype_manual(values = meth_lty, name = NULL) +
  scale_linewidth_manual(values = lw_q, name = NULL) + coord_cartesian(ylim = c(0, Y6)) +
  labs(x = "Age (years)", y = "Mean composite hourly wage (CAD)") + theme(aspect.ratio = 0.9) +
  guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2), linewidth = guide_legend(nrow = 2))

## ---- save figures: PowerPoint (vector), PNG at slide size and TIFF at 800 dpi (not tracked by git) ----
dir.create("paper/figures/tiff", showWarnings = FALSE, recursive = TRUE)
doc <- read_pptx()
for (nm in names(plot_list)) {
  doc <- add_slide(doc, layout = "Blank", master = "Office Theme") %>%
    ph_with(dml(ggobj = plot_list[[nm]]), location = ph_location_fullsize())
  ggsave(file.path("paper/figures", paste0(nm, ".png")), plot_list[[nm]], width = 10, height = 7.5, dpi = 300)
  ggsave(file.path("paper/figures/tiff", paste0(nm, ".tiff")), plot_list[[nm]], width = 10, height = 7.5, dpi = 800,
         compression = "lzw")
}
print(doc, target = "results/Figures.pptx")

## ---- save tables: Excel, one sheet per table --------------------------------------------
ft_list <- ft_list[order(grepl("S", names(ft_list)), names(ft_list))]
wb <- wb_workbook()
for (sn in names(ft_list)) {
  ft <- ft_list[[sn]]
  wb$add_worksheet(sn)
  wb <- wb_add_flextable(wb, sn, ft)
  ftxt <- ft$footer$dataset[[1]]
  wb$set_row_heights(sn, rows = 1 + nrow_part(ft, "header") + nrow_part(ft, "body") + seq_along(ftxt),
                     heights = 12.5 * (ceiling(nchar(ftxt) / (sum(flextable_dim(ft)$widths) * 72 / 5.3)) + 1))
}
wb$save("results/Tables.xlsx")

saveRDS(list(ft_list = ft_list, s1 = s1, s1sym = s1sym, s1sym_bnd = s1sym_bnd, s1_tail = s1_tail, s2 = s2, sup_nadir = sup_nadir, sup_info = sup_info, zero_n = zero_n,
             wbc_raw = wbc_raw, slid_ratio = slid_ratio, slid_units = slid_units,
             sup_bench = sup_bench, sup_units = sup_units, pop = pop,
             sup_age = sup_age, sup_speed = sup_speed, sup_cubic = sup_cubic, s2sep = s2sep, s1_psd = s1_psd, dupont = dupont, slid_peak = slid_peak, slid_height = slid_height,
             slid_lambda = slid_lambda, slid_asym = slid_asym, slid_rss = slid_rss, slid_sep = slid_sep, slid_D = slid_D, s7 = s7,
             slid_n = c(all = nrow(sl), female = sum(male == 0), male = sum(male == 1)),
             support_n = nrow(out)),
        "results/paper_objects.rds")
cat("analysis done\n")
