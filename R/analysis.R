## Analyses for the paper: simulation summaries, applications, tables and figures
## Run from the project root after R/simulation.R:   Rscript R/analysis.R
## Output: results/Tables.xlsx, results/Figures.pptx, paper/figures/*.png, results/paper_objects.rds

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
## failed: an error in the fit (no convergence, or a singular Hessian in the sandwich), or, with lambda estimated, a
## covariance matrix that is numerically not positive definite, so that the delta-method standard error is not finite.
## nomin: a parametric fit has no minimum and gives no nadir when its link-scale curvature is not positive or, for
## lambda != 1, when its link-scale floor is negative, so that the mean is not defined at the vertex (an imaginary
## floor; a zero floor is the V, whose vertex is still the minimum). Such fits are counted (Table S2) and, like failed fits, left out of the summaries. Smoothers always give a
## grid minimiser; Table S2 counts the minimisers at an end of the grid (edge = -1 lower, 1 upper)
sim1[, failed := type == "failed" | (method == "MDLM-lambda" & !is.finite(se))]
sim1[, nomin := !failed & !is.na(curv) & (curv <= 0 | (method != "QR" & floor < 0))]
sim1[, use := !failed & !nomin]
sim1[, `:=`(at_edge = !is.na(edge) & edge != 0, at_low = !is.na(edge) & edge == -1)]
sim1[, err := est - tau_true]
sim1[, cov := fifelse(method == "MDLM-lambda", lo_d <= tau_true & tau_true <= hi_d, cover)]
sim1[, wid_r := fifelse(method == "MDLM-lambda", hi_d - lo_d, fifelse(type == "bounded", hi - lo, Inf))]
s1 <- sim1[, .(bias = median(err[use]), rsd = mad(est[use]), cover = 100 * mean(cov[use]),
               unb = 100 * mean(type[use] %in% c("two rays", "ray", "whole line")),
               wid = median(wid_r[use]), lam = median(lambda[use]),
               cov_all = 100 * mean(use & cov %in% TRUE),       # all replicates: failed fits and fits without a minimum miss
               fail = sum(failed), nomin = 100 * mean(nomin[!failed]),
               edge = 100 * mean(at_edge[!failed]), edge_lo = 100 * mean(at_low[!failed]), nuse = sum(use)),
           by = .(shape, offset, n, method)]
## Monte Carlo SE of the coverage, given the replicates actually summarised
mcse_max <- s1[, max(100 * sqrt(cover / 100 * (1 - cover / 100) / nuse), na.rm = TRUE)]
s1sym <- unique(sim1[, .(shape, offset, n, rep, p_sym)])[
  , .(rej = 100 * mean(p_sym < 0.05, na.rm = TRUE)), by = .(shape, offset, n)]
shape_lab <- c(linear = "Straight (\u03bb = 2)", quadratic = "Quadratic (\u03bb = 1)", log16 = "Near-logarithmic (\u03bb = 16)",
               asymmetric = "Asymmetric")
mv <- c(0, 0.5, 1, 1.5)
fmt_b <- function(x) fmt(x, fifelse(!is.na(x) & abs(x) >= 10, 1, 3))         # fewer digits for the very large biases
t1_long <- s1[, .(n, Arms = factor(shape_lab[shape], levels = shape_lab), Method = factor(meth1_lab[method], levels = meth1_lab[meth1]),
                  m = paste0("m", offset), Bias = fmt_b(bias), SD = fmt_b(rsd),
                  Cover = paste0(fmt(cover, 1), fifelse(method %in% c("QR", "MDLM") & unb > 50, "\u2020", "", na = "")))]   # \u2020 most Fieller sets unbounded
t1_wide <- dcast(t1_long, n + Arms + Method ~ m, value.var = c("Bias", "SD", "Cover"))
t1_wide <- t1_wide[, c("n", "Arms", "Method", paste0(c("Bias_m", "SD_m", "Cover_m"), rep(mv, each = 3))), with = FALSE]
setorder(t1_wide, n, Arms, Method); t1_wide[, `:=`(Arms = as.character(Arms), Method = as.character(Method))]

sim1_foot <- c(
  "Exposure x ~ N(m, 1); response Y ~ Gamma with mean \u03bc(x) and coefficient of variation 0.5; 2000 replicates per cell. Straight arms: \u03bc = \u221a(1 + 2x\u00b2); quadratic arms: \u03bc = 1 + 0.5x\u00b2; near-logarithmic arms: \u03bc = (1 + 16x\u00b2)^(1/16), with the same floor and curvature at the nadir as the straight arms (all three with nadir 0); asymmetric: \u03bc = \u221a(1 + 2x\u00b2) + 0.5x (nadir \u22121/\u221a14 = \u22120.267).",
  paste0("Bias, median of (estimate \u2212 true nadir); SD, 1.4826 \u00d7 median absolute deviation of the estimates; both in units of the exposure SD. Cover, percentage of 95% intervals that contain the true nadir (Monte Carlo SE about 0.5 percentage points for coverage near 95% with all 2000 replicates; at most ", fmt(mcse_max, 1), " in any cell, given the replicates summarised). Fits of quadratic regression or the MDLM without a minimum (link-scale curvature not positive or, for the MDLM, link-scale floor negative, so that the mean is not defined at the vertex) give no nadir and were left out of these summaries (percentages in Table S2, which also gives the coverage over all replicates, counting failed fits and fits without a minimum as misses)."),
  "Intervals: Fieller (quadratic and MDLM with \u03bb = 2); delta method with the joint (\u03b8, \u03bb) covariance (MDLM with \u03bb estimated by profile least squares over [0.25, 64]); 2.5th and 97.5th percentiles of the grid minimisers of 1000 draws, from the posterior (GAM, cubic regression spline with 10 knots, REML) or from the normal approximation to the least-squares coefficients with HC3 covariance (restricted cubic spline with knots at the 5th, 35th, 65th and 95th percentiles; second-degree fractional polynomial with powers selected by least squares, interval conditional on the selected powers). Sandwich covariance for the parametric models: observed-Hessian bread and HC3 residuals."
)
make_t1 <- function(dt, cap, with_n = FALSE) {
  d <- copy(dt); if (!with_n) d[, n := NULL] else d[, n := formatC(n, format = "d", big.mark = ",")]
  k <- if (with_n) 3 else 2                                        # label columns
  ft <- flextable(d) %>%
    set_header_labels(values = setNames(as.list(c(if (with_n) "n", "True arms", "Method",
                                                  rep(c("Bias", "SD", "Cover (%)"), 4))), names(d))) %>%
    add_header_row(values = c(rep("", k), paste0("m = ", mv)), colwidths = c(rep(1, k), 3, 3, 3, 3)) %>%
    merge_v(j = if (with_n) c("n", "Arms") else "Arms") %>% valign(j = 1:(k - 1), valign = "top") %>%
    align(j = 1:k, align = "left", part = "body") %>% align(j = (k + 1):ncol(d), align = "center", part = "body") %>%
    set_caption(cap) %>% add_footer_lines(sim1_foot)
  if (any(grepl("\u2020", unlist(d)))) ft <- add_footer_lines(ft, "\u2020 More than half of the 95% Fieller sets were unbounded (two rays, a single ray or the whole line); percentages in Table S2.")
  fl <- s1[fail > 0 & n %in% dt$n]                                 # replicates dropped for non-convergence
  fit_lab <- c(QR = "quadratic regression", MDLM = "MDLM with \u03bb = 2", "MDLM-lambda" = "MDLM with \u03bb estimated", GAM = "GAM",
               RCS = "restricted cubic spline", FP = "fractional polynomial")
  arm_lab <- c(linear = "straight", quadratic = "quadratic", log16 = "near-logarithmic", asymmetric = "asymmetric")
  if (nrow(fl)) ft <- add_footer_lines(ft, paste0("Failed fits (no convergence, or a covariance matrix that was singular or not positive definite), excluded: ",
    paste0(fl$fail, " replicate", fifelse(fl$fail > 1, "s", ""), " of ", fit_lab[fl$method], " (",
           arm_lab[fl$shape], " arms, n = ", fl$n, ", m = ", fl$offset, ")", collapse = "; "), "."))
  ft_style(ft) %>% hline(i = 1, j = (k + 1):ncol(d), part = "header", border = fp_border_default(width = 0.75)) %>%
    fix_border_issues()
}
ft_list <- list()
ft_list[["Table1"]] <- make_t1(t1_wide[n == 1000], "Table 1. Simulation Study 1: estimation of the nadir with n = 1000")
ft_list[["TableS1"]] <- make_t1(t1_wide[n != 1000], "Table S1. Simulation Study 1: estimation of the nadir with n = 250 and n = 4000", with_n = TRUE)

## Table S2: per cell, fits without a minimum, unbounded Fieller sets and coverage over all replicates (parametric fits),
## and minimisers at an end of the grid (smoothers)
q_lab <- c(nomin = "No minimum", unb = "Unbounded Fieller set", cov_all = "Coverage, all replicates", edge = "Minimiser at grid end")
tS2 <- melt(s1[, .(shape, offset, n, method, nomin, unb, cov_all, edge)], id.vars = c("shape", "offset", "n", "method"),
            variable.name = "q", variable.factor = FALSE)[(method %in% c("GAM", "RCS", "FP")) == (q == "edge")]
tS2 <- dcast(tS2[, .(Arms = factor(shape_lab[shape], levels = shape_lab), Method = factor(meth1_lab[method], levels = meth1_lab[meth1]),
                     Quantity = factor(q_lab[q], levels = q_lab), col = paste0("n", n, "_m", offset), val = fmt(value, 1))],
             Arms + Method + Quantity ~ col, value.var = "val")
tS2 <- tS2[, c("Arms", "Method", "Quantity", paste0("n", rep(c(250, 1000, 4000), each = 4), "_m", mv)), with = FALSE]
setorder(tS2, Arms, Method, Quantity)
tS2[, c("Arms", "Method", "Quantity") := lapply(.SD, as.character), .SDcols = c("Arms", "Method", "Quantity")]
ft_list[["TableS2"]] <- flextable(tS2) %>%
  set_header_labels(values = setNames(as.list(c("True arms", "Method", "Quantity (%)", rep(paste0("m = ", mv), 3))), names(tS2))) %>%
  add_header_row(values = c("", "", "", paste0("n = ", formatC(c(250, 1000, 4000), format = "d", big.mark = ","))), colwidths = c(1, 1, 1, 4, 4, 4)) %>%
  merge_v(j = c("Arms", "Method")) %>% valign(j = 1:2, valign = "top") %>% align(j = 1:3, align = "left", part = "body") %>%
  align(j = 4:15, align = "center", part = "body") %>%
  set_caption("Table S2. Simulation Study 1: fits without a minimum, unbounded Fieller sets, coverage over all replicates and minimisers at the end of the grid") %>%
  add_footer_lines(c("No minimum: percentage of converged fits without a minimum, which give no nadir and were left out of the bias, SD and coverage in Tables 1 and S1: the link-scale curvature (the coefficient of x\u00b2) was not positive, an imaginary exposure axis for the MDLM, or, for the MDLM (\u03bb = 2 or estimated), the link-scale floor \u03b8\u2080 \u2212 \u03b8\u2081\u00b2/(4\u03b8\u2082) was negative, an imaginary floor, so that the mean is not defined at the vertex.",
                     "Unbounded Fieller set: percentage of the fits with a minimum whose 95% Fieller set was unbounded (two rays, a single ray or the whole line). For the MDLM with \u03bb estimated the Fieller sets, computed with the covariance of the coefficients that allows for the estimation of \u03bb, are shown for comparison only; its intervals in Tables 1 and S1 come from the delta method.",
                     "Coverage, all replicates: percentage of all 2000 replicates in which the method gave an interval that contained the true nadir; failed fits and fits without a minimum count as misses.",
                     "Minimiser at grid end (GAM, restricted cubic spline and fractional polynomial): percentage of fits whose minimiser over the grid of 801 points spanning the central 99% of x lay at an end of the grid, an edge of the data rather than an interior minimum; these fits were kept in Tables 1 and S1.",
                     "Design as in Table 1; 2000 replicates per cell.")) %>%
  ft_style() %>% hline(i = 1, j = 4:15, part = "header", border = fp_border_default(width = 0.75)) %>% fix_border_issues()

tS3 <- dcast(s1sym[, .(Arms = factor(shape_lab[shape], levels = shape_lab), offset = fmt(offset, 1),
                       n = paste0("n = ", formatC(n, format = "d", big.mark = ",")), rej = fmt(rej, 1))],
             Arms + offset ~ n, value.var = "rej")[, Arms := as.character(Arms)]
setcolorder(tS3, c("Arms", "offset", "n = 250", "n = 1,000", "n = 4,000"))
ft_list[["TableS3"]] <- flextable(tS3) %>%
  set_header_labels(Arms = "True arms", offset = "Exposure mean m") %>%
  add_header_row(values = c("", "", "Rejection at the 5% level (%)"), colwidths = c(1, 1, 3)) %>%
  merge_v(j = "Arms") %>% valign(j = 1, valign = "top") %>% align(j = 1, align = "left", part = "body") %>%
  align(j = 2:5, align = "center", part = "body") %>%
  set_caption("Table S3. Simulation Study 1: rejection rate of the cubic score test, a check of symmetry about the nadir") %>%
  add_footer_lines(c("Heteroskedasticity-robust score (Lagrange multiplier) test for a cubic term on the link scale, computed at the symmetric fit with \u03bb estimated; rows with straight, quadratic or near-logarithmic arms give the type I error, rows with asymmetric arms the power.",
                     "Design as in Table 1; 2000 replicates per cell.")) %>% ft_style()

## =======================================================================================
## 2. Simulation Study 2: nadir difference between two subgroups
## =======================================================================================
scen_lab <- c(A = "A. No shift, straight arms", B = "B. No shift, quadratic arms",
              C = "C. Shift of 0.5, straight arms", D = "D. No shift, straight arms, unequal speeds",
              E = "E. No shift, quadratic arms in group 1, straight arms in group 2")
meth2_lab <- c(QR = "Quadratic (\u03bb = 1)", "MDLM, separate speeds" = "MDLM (\u03bb = 2), separate speeds",
               "MDLM, common speed" = "MDLM (\u03bb = 2), common speed", "MDLM-lambda" = "MDLM (common \u03bb estimated)",
               "MDLM-lambda, separate" = "MDLM (\u03bb estimated in each group)", GAM = "GAM",
               RCS = "Restricted cubic spline", FP = "Fractional polynomial")
## a replicate in which the parametric fit in either group has no minimum gives no difference in nadirs
sim2[, failed := is.na(diff) | !is.finite(lo) | !is.finite(hi)]          # as in Study 1: error or no finite interval
sim2[, nomin := !failed & !is.na(curv0) & (curv0 <= 0 | curv1 <= 0 | (method != "QR" & (floor0 < 0 | floor1 < 0)))]
sim2[, use := !failed & !nomin]
s2 <- sim2[, .(mdiff = mean(diff[use]), sdd = sd(diff[use]), rej = 100 * mean(!(lo[use] <= 0 & 0 <= hi[use])),
               cover = 100 * mean(lo[use] <= true_diff[use] & true_diff[use] <= hi[use]),
               fail = sum(failed), nomin = 100 * mean(nomin[!failed]),
               t0 = mean(tau0[use]), t1 = mean(tau1[use]), lam = median(lambda[use])),   # mean nadir in each group
           by = .(scenario, n, method)]
t2 <- dcast(s2[, .(Scenario = scen_lab[scenario], Method = meth2_lab[method], n,
                   Diff = fmt(mdiff, 3), Reject = fmt(rej, 1), Cover = fmt(cover, 1))],
            Scenario + Method ~ n, value.var = c("Diff", "Reject", "Cover"))
t2[, Method := factor(Method, levels = meth2_lab)]; setorder(t2, Scenario, Method); t2[, Method := as.character(Method)]
setcolorder(t2, c("Scenario", "Method", "Diff_1000", "Reject_1000", "Cover_1000", "Diff_4000", "Reject_4000", "Cover_4000"))
ft_list[["Table2"]] <- flextable(t2) %>%
  set_header_labels(values = list(Scenario = "Scenario", Method = "Method",
                                  Diff_1000 = "Mean difference", Reject_1000 = "Reject (%)", Cover_1000 = "Cover (%)",
                                  Diff_4000 = "Mean difference", Reject_4000 = "Reject (%)", Cover_4000 = "Cover (%)")) %>%
  add_header_row(values = c("", "", "n = 1,000", "n = 4,000"), colwidths = c(1, 1, 3, 3)) %>%
  merge_v(j = "Scenario") %>% valign(j = 1, valign = "top") %>% align(j = 1:2, align = "left", part = "body") %>%
  align(j = 3:8, align = "center", part = "body") %>%
  set_caption("Table 2. Simulation Study 2: difference in nadir between two subgroups with different exposure distributions") %>%
  add_footer_lines(c(
    "Two equal groups with x ~ N(\u22120.75, 1) and x ~ N(0.75, 1); \u03bc = \u221a(h\u00b2 + s\u00b2(x \u2212 \u03c4)\u00b2) (straight arms) or h + 0.5(x \u2212 \u03c4)\u00b2 (quadratic arms) with floors h = 1 and 1.5 and speed s = \u221a2 in both groups, except in D (\u221a2 and \u221a2/2); in E, group 1 has the quadratic and group 2 the straight arms; Y ~ Gamma with coefficient of variation 0.5; 2000 replicates. True difference in nadir 0 (A, B, D, E) or 0.5 (C).",
    "Mean difference, mean of the estimated difference (group 2 \u2212 group 1). Reject, percentage of 95% intervals that exclude 0 (type I error in A, B, D, E; power in C). Cover, percentage of 95% intervals that contain the true difference.",
    "Parametric models fit group-specific link-scale quadratics; the common-speed MDLM shares the x\u00b2 coefficient and the MDLM with a common \u03bb shares \u03bb; the MDLM with \u03bb estimated in each group and the two least-squares smoothers (restricted cubic spline with knots at the 5th, 35th, 65th and 95th percentiles; second-degree fractional polynomial with powers selected by least squares) are fitted separately in each group. Intervals: delta method (joint (\u03b8, \u03bb) covariance when \u03bb is estimated; sum of the two variances for separate fits); percentiles of the differences of grid minimisers, from joint posterior draws (GAM with group-specific smooths, REML) or from independent draws from the normal approximation with HC3 covariance (spline and fractional polynomial). Sandwich covariance for the parametric models: observed-Hessian bread and HC3 residuals."))
## replicates left out: failed fits, and parametric fits without a minimum in either group
x2 <- s2[fail > 0 | nomin > 0]
if (nrow(x2)) ft_list[["Table2"]] <- add_footer_lines(ft_list[["Table2"]], paste0("Left out of the summaries: ",
  paste0(x2$scenario, ", n = ", formatC(x2$n, format = "d", big.mark = ","), ", ", meth2_lab[x2$method], ": ",
         fifelse(x2$fail > 0, paste0(x2$fail, " failed fit", fifelse(x2$fail > 1, "s", "")), ""),
         fifelse(x2$fail > 0 & x2$nomin > 0, " and ", ""),
         fifelse(x2$nomin > 0, paste0(fmt(x2$nomin, 1), "% of fits without a minimum in a group"), ""), collapse = "; "), "."))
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
    inside = c(nq$est, nm$est, nl$est, ng$est) >= r[1] & c(nq$est, nm$est, nl$est, ng$est) <= r[2])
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
  sh_q <- delta_fun(shift, fq2$theta, vcov_pq(fq2)); sh_l <- delta_fun(shift, fl2$theta, fl2$V)
  lift_q <- delta_fun(function(p) (floor_at(1)(p) - floor_at(-1)(p)) / 2, pq2, Vq2)
  lift_l <- delta_fun(function(p) (floor_at(1)(p) - floor_at(-1)(p)) / 2, pl2, fl2$V_joint)
  g2 <- gam(y ~ te(x, w, k = c(10, 5), bs = "cr"), data = data.frame(y = dd$y, x = x, w = w), method = "REML")
  r2 <- quantile(x, c(0.005, 0.995)); grid2 <- seq(r2[1], r2[2], length.out = 801)
  ng2 <- nadir_gam(g2, list(data.frame(x = grid2, w = -1), data.frame(x = grid2, w = 1)))
  sh_g <- (ng2[[2]]$draws - ng2[[1]]$draws) / 2 * sx
  age <- data.table(
    variable = v, method = c("QR", "MDLM-lambda", "GAM"),
    shift = c(sh_q[["est"]], sh_l[["est"]], (ng2[[2]]$est - ng2[[1]]$est) / 2 * sx),
    shift_lo = c(sh_q[["lo"]], sh_l[["lo"]], quantile(sh_g, .025)),
    shift_hi = c(sh_q[["hi"]], sh_l[["hi"]], quantile(sh_g, .975)),
    shift_p = c(2 * pnorm(-abs(sh_q[["est"]] / sh_q[["se"]])), 2 * pnorm(-abs(sh_l[["est"]] / sh_l[["se"]])), NA),
    lift = c(lift_q[["est"]], lift_l[["est"]], NA), lift_lo = c(lift_q[["lo"]], lift_l[["lo"]], NA),
    lift_hi = c(lift_q[["hi"]], lift_l[["hi"]], NA), lambda = c(1, fl2$lambda, NA))
  list(nadir = nadir, info = info, curve = curve, bins = bins, age = age, bench = bench, units = units, diag = diag)
})
sup_nadir <- rbindlist(lapply(sup_list, `[[`, "nadir")); sup_info <- rbindlist(lapply(sup_list, `[[`, "info"))
sup_curve <- rbindlist(lapply(sup_list, `[[`, "curve")); sup_bins <- rbindlist(lapply(sup_list, `[[`, "bins"))
sup_age <- rbindlist(lapply(sup_list, `[[`, "age"))
sup_bench <- rbindlist(lapply(sup_list, `[[`, "bench")); sup_units <- rbindlist(lapply(sup_list, `[[`, "units"))
print(rbindlist(lapply(sup_list, `[[`, "diag")))

t3 <- sup_nadir[, .(variable, method, txt = paste0(fmt_set(est, lo, hi, type, dig[variable], lower = fifelse(variable == "lwblc", 0, -Inf)), fifelse(inside, "", "\u2020")))] %>%
  dcast(variable ~ method, value.var = "txt")
t3 <- merge(sup_info[, .(variable, n = formatC(n, format = "d", big.mark = ","),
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
    "P, cubic test: heteroskedasticity-robust score test for a cubic term on the link scale at the fit with \u03bb estimated (lack of fit in the cubic direction, sensitive to asymmetry). \u2020 Estimate outside the central 99% of observed exposure values. \u2021 \u03bb at the boundary of the search interval.")) %>%
  ft_style()

sup_age[variable == "lwblc", `:=`(shift = exp(shift), shift_lo = exp(shift_lo), shift_hi = exp(shift_hi))]
t4 <- sup_age[, .(variable, method, txt = paste0(fmt_ci(shift, shift_lo, shift_hi, fcase(variable == "temp", 2, variable == "lwblc", 2, default = 1)),
                                                 fifelse(variable == "lwblc", "\u00a7", "")))] %>%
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
    "Model: \u03bc^\u03bb = quadratic form in (1, x, w) with w = (age \u2212 60)/10, that is \u03bc^\u03bb = \u03b8\u2080 + \u03b8\u2081x + \u03b8\u2082x\u00b2 + \u03b8\u2083xw + \u03b8\u2084w + \u03b8\u2085w\u00b2. Nadir shift per 10 years = \u2212\u03b8\u2083/(2\u03b8\u2082) in exposure units; P tests \u03b8\u2083 = 0 (no parallel component of age). Floor change = (floor at age 70 \u2212 floor at age 50)/2 on the log length-of-stay scale.",
    "Intervals: delta method (joint (\u03b8, \u03bb) covariance when \u03bb is estimated; sandwich covariance: observed-Hessian bread and HC3 residuals); for GAM (tensor-product smooth of exposure and age, REML), (nadir at age 70 \u2212 nadir at age 50)/2 with percentiles of 1000 posterior draws.",
    "\u00a7 White blood cell count analysed on the log scale: ratio of nadirs per 10 years.")) %>%
  ft_style()

## Table S4: least-squares smoothers; Table S5: outcome in log hours
tS4 <- sup_bench[, .(variable, method, txt = paste0(fmt_ci(est, lo, hi, dig[variable]), fifelse(edge, "\u2020", "")))] %>%
  dcast(variable ~ method, value.var = "txt")
tS4 <- merge(tS4, sup_bench[method == "FP", .(variable, powers)], by = "variable")
tS4 <- tS4[match(varlist$Exposure, variable)][, Exposure := sapply(variable, lab_of)][, .(Exposure, RCS, FP, powers)]
ft_list[["TableS4"]] <- flextable(tS4) %>%
  set_header_labels(values = list(Exposure = "Exposure", RCS = "Restricted cubic spline", FP = "Fractional polynomial",
                                  powers = "Fractional polynomial powers")) %>%
  add_header_row(values = c("", "Nadir (95% CI)", ""), colwidths = c(1, 2, 1)) %>%
  align(j = 1, align = "left", part = "body") %>% align(j = 2:4, align = "center", part = "body") %>%
  set_caption("Table S4. SUPPORT hospital survivors: nadirs from two least-squares smoothers") %>%
  add_footer_lines(c(
    "Outcome, exposures and scaling as in Table 3. Restricted cubic spline with knots at the 5th, 35th, 65th and 95th percentiles of the exposure; second-degree fractional polynomial with the pair of powers from {\u22122, \u22121, \u22120.5, 0, 0.5, 1, 2, 3} with the smallest residual sum of squares (power 0, logarithm; a repeated power p, x^p and x^p log x), on the standardised exposure shifted to be positive; both fitted by least squares.",
    "Nadir: minimiser over a grid of 801 points spanning the central 99% of the exposure. Intervals: 2.5th and 97.5th percentiles of the grid minimisers of 1000 draws from the normal approximation to the coefficients with HC3 covariance; for the fractional polynomial, conditional on the selected powers. \u2020 Minimiser at an end of the grid: the fitted curve has no interior minimum.")) %>%
  ft_style()
tS5 <- sup_units[, .(variable, scale, lam = paste0(fmt_ci(lambda, lam_lo, lam_hi, 1), fifelse(bnd, "\u2021", "")),
                     nad = fmt_ci(est, lo, hi, dig[variable]))] %>%
  dcast(variable ~ scale, value.var = c("lam", "nad"))
tS5 <- tS5[match(varlist$Exposure, variable)][, Exposure := sapply(variable, lab_of)][, .(Exposure, lam_days, lam_hours, nad_days, nad_hours)]
ft_list[["TableS5"]] <- flextable(tS5) %>%
  set_header_labels(values = list(Exposure = "Exposure", lam_days = "Log days", lam_hours = "Log hours",
                                  nad_days = "Log days", nad_hours = "Log hours")) %>%
  add_header_row(values = c("", "\u03bb (95% CI)", "Nadir (95% CI)"), colwidths = c(1, 2, 2)) %>%
  align(j = 1, align = "left", part = "body") %>% align(j = 2:5, align = "center", part = "body") %>%
  set_caption("Table S5. SUPPORT hospital survivors: the MDLM with \u03bb estimated, with length of stay in days or in hours") %>%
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
## common exponent and common speed q_xx (the restriction of Study 2, scenario D), with a Wald test of equal speeds
Xc <- cbind(F = 1 - male, M = male, "x:F" = xs_ * (1 - male), "x:M" = xs_ * male, "x^2" = xs_^2)
fc <- fit_lambda(ys_, Xc, int_cols = 1:2, x = xs_, groups = male)
pcF <- fieller(fc$theta, fc$V, c(0, 0, 1, 0, 0), c(0, 0, 0, 0, 2)); pcM <- fieller(fc$theta, fc$V, c(0, 0, 0, 1, 0), c(0, 0, 0, 0, 2))
gc <- pcM$grad - pcF$grad; dc <- pcM$est - pcF$est
ceq <- c(0, 0, 0, 0, 1, -1); zeq <- sum(ceq * slm$theta) / sqrt(drop(crossprod(ceq, slm$V %*% ceq)))
slid_D <- data.table(group = c("Female", "Male", "Difference"), lambda = fc$lambda,
                     est = c(40 + 10 * pcF$est, 40 + 10 * pcM$est, 10 * dc),
                     se = 10 * c(pcF$se, pcM$se, sqrt(drop(crossprod(gc, fc$V %*% gc)))),
                     p_equal_speed = 2 * pnorm(-abs(zeq)))[, `:=`(lo = est - 1.96 * se, hi = est + 1.96 * se)]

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
            formatC(nrow(sl), big.mark = ","), formatC(sum(male == 0), big.mark = ","), formatC(sum(male == 1), big.mark = ","),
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
scen2p <- data.table(scenario = c("A", "B", "C", "D", "E"), arms0 = c("s", "q", "s", "s", "q"), arms1 = c("s", "q", "s", "s", "s"),
                     tau0 = c(0, 0, -0.25, 0, 0), tau1 = c(0, 0, 0.25, 0, 0), sp1 = c(sqrt(2), sqrt(2), sqrt(2), sqrt(2) / 2, sqrt(2)))
mu2 <- function(sc, g) {                                       # true mean in group g (0 or 1) of scenario sc
  s <- scen2p[scenario == sc]; tau <- c(s$tau0, s$tau1)[g + 1]; h <- c(1, 1.5)[g + 1]; sp <- c(sqrt(2), s$sp1)[g + 1]
  if (c(s$arms0, s$arms1)[g + 1] == "s") function(x) sqrt(h^2 + sp^2 * (x - tau)^2) else function(x) h + 0.5 * (x - tau)^2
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
  d <- design(m, "normal"); y <- g(d$x); X <- cbind(1, d$x, d$x^2)
  crit <- function(th) { eta <- drop(X %*% th); if (any(eta <= 0)) return(Inf); sum(d$w * (eta^(1 / lambda) - y)^2) }
  th <- lm.wfit(X, y^lambda, d$w)$coefficients
  if (!is.finite(crit(th))) th <- c(sum(d$w * y)^lambda, 0, 0)
  for (it in 1:500) {
    eta <- drop(X %*% th); step <- lm.wfit(eta^(1 / lambda - 1) / lambda * X, y - eta^(1 / lambda), d$w)$coefficients
    f0 <- crit(th); s <- 1
    while (crit(th + s * step) > f0 && s > 1e-12) s <- s / 2
    th <- th + s * step
    if (f0 - crit(th) < 1e-15 * (1 + f0)) break
  }
  c(value = crit(th), tau = unname(-th[2] / (2 * th[3])))
}
lam_E <- optimize(function(l) pop_fit(l, -0.75, mu2("E", 0))[["value"]] + pop_fit(l, 0.75, mu2("E", 1))[["value"]],
                  c(1, 2), tol = 1e-10)$minimum
pop$scenE <- data.table(lambda = lam_E, t0 = pop_fit(lam_E, -0.75, mu2("E", 0))[["tau"]],
                        t1 = pop_fit(lam_E, 0.75, mu2("E", 1))[["tau"]])[, diff := t1 - t0]
print(pop)

t6 <- rbind(pop$rcs2[, .(Smoother = "Restricted cubic spline", Tuning = paste0(k, " knots, ", placement, " percentiles"), scenario, val = fmt(diff, 3))],
            pop$lq2[, .(Smoother = "Local quadratic regression", Tuning = paste0("Span ", span), scenario, val = fmt(diff, 3))])
t6 <- dcast(t6[, Smoother := factor(Smoother, levels = c("Restricted cubic spline", "Local quadratic regression"))],
            Smoother + Tuning ~ scenario, value.var = "val")[, Smoother := as.character(Smoother)]
ft_list[["TableS6"]] <- flextable(t6) %>%
  add_header_row(values = c("", "", "Scenario"), colwidths = c(1, 1, 5)) %>%
  merge_v(j = "Smoother") %>% valign(j = 1, valign = "top") %>% align(j = 1:2, align = "left", part = "body") %>%
  align(j = 3:7, align = "center", part = "body") %>%
  set_caption("Table S6. Simulation Study 2: limiting difference in nadirs (group 2 \u2212 group 1) from two least-squares smoothers with different tuning") %>%
  add_footer_lines(c(
    "Each smoother was fitted by least squares to the true mean of each group under that group's exposure distribution, x ~ N(\u22120.75, 1) or N(0.75, 1), without sampling, so that the values are limits as n \u2192 \u221e; nadir, minimiser of the fitted curve over the central 99% of the group's exposure. Scenarios as in Table 2: true difference in nadirs 0 in A, B, D and E and 0.5 in C.",
    paste0("Restricted cubic spline: k knots at the equally spaced percentiles from the 5th to the 95th (the defaults of Harrell 2015: 5, 35, 65, 95 for k = 4; 5, 27.5, 50, 72.5, 95 for k = 5; 5, 23, 41, 59, 77, 95 for k = 6) of each group's exposure distribution (group percentiles, as in the simulation) or of the equal mixture of the two (pooled percentiles), with the coefficients fitted separately in each group. With four knots at the group percentiles the limits were within ", fmt(pop$rcs_check, 3), " of the mean differences at n = 4000 in Table 2."),
    "Local quadratic regression: at each point, a quadratic fitted with tricube weights to the nearest fraction (span) of the group's exposure distribution, the limit of loess with degree 2.")) %>%
  ft_style() %>% hline(i = 1, j = 3:7, part = "header", border = fp_border_default(width = 0.75)) %>% fix_border_issues()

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
if (any(s7$nrep < 2000)) stop("Table S7: replicates are missing")                    # every fit gave a nadir in both groups
fmt7 <- function(x, d) fifelse(is.na(x), "\u2013", fmt(x, d))                       # local quadratic: no interval
t7 <- dcast(s7[, .(Scenario = scen_lab[scenario], Method = meth7_lab[method], n, Diff = fmt(mdiff, 3), SD = fmt(sdd, 3),
                   Reject = fmt7(rej, 1), Cover = fmt7(cover, 1))],
            Scenario + Method ~ n, value.var = c("Diff", "SD", "Reject", "Cover"))
t7[, Method := factor(Method, levels = meth7_lab)]; setorder(t7, Scenario, Method); t7[, Method := as.character(Method)]
setcolorder(t7, c("Scenario", "Method", paste0(c("Diff_", "SD_", "Reject_", "Cover_"), rep(c(1000, 4000), each = 4))))
ft_list[["TableS7"]] <- flextable(t7) %>%
  set_header_labels(values = setNames(as.list(c("Scenario", "Method", rep(c("Mean difference", "SD", "Reject (%)", "Cover (%)"), 2))),
                                      names(t7))) %>%
  add_header_row(values = c("", "", "n = 1,000", "n = 4,000"), colwidths = c(1, 1, 4, 4)) %>%
  merge_v(j = "Scenario") %>% valign(j = 1, valign = "top") %>% align(j = 1:2, align = "left", part = "body") %>%
  align(j = 3:10, align = "center", part = "body") %>%
  set_caption("Table S7. Simulation Study 2: difference in nadir from two smoothers with more flexibility, in finite samples") %>%
  add_footer_lines(c(
    "The data sets of Table 2: 2000 replicates for each scenario and sample size, with a true difference of 0.5 in C and 0 otherwise. The MDLM with \u03bb estimated in each group, the GAM and the restricted cubic spline with 4 knots are those of Table 2.",
    "Restricted cubic spline with 6 knots: knots at the 5th, 23rd, 41st, 59th, 77th and 95th percentiles of each group's exposure, fitted by least squares in each group; nadir and percentile interval for the difference as for 4 knots. Local quadratic regression: loess of degree 2 with span 0.5 and tricube weights, computed directly at each point of the grid, in each group; nadir, minimiser over a grid of 801 points spanning the central 99% of the group's exposure; no interval was computed (\u2013).",
    "Mean difference, mean of the estimated difference (group 2 \u2212 group 1); SD, its standard deviation across replicates (Monte Carlo standard error of a mean difference, SD/\u221a2000). Reject, percentage of 95% intervals that exclude 0 (type I error in A, B, D, E; power in C). Cover, percentage of 95% intervals that contain the true difference.")) %>%
  ft_style() %>% hline(i = 1, j = 3:10, part = "header", border = fp_border_default(width = 0.75)) %>% fix_border_issues()

## =======================================================================================
## 6. Figures
## =======================================================================================
plot_list <- list()
## Figure 1: the geometry -----------------------------------------------------------------
## path P(x) = b + a x with b = (0, h) and a = (s, 0): b is perpendicular to a, so tau = 0
pts <- data.table(x = -2:2)[, `:=`(p1 = x, p2 = 1)]
fA <- ggplot() +
  geom_segment(data = pts, aes(x = 0, y = 0, xend = p1, yend = p2), colour = "grey60",
               arrow = arrow(length = unit(0.1, "inches")), linewidth = 0.5) +
  geom_segment(aes(x = -2.7, y = 1, xend = 2.7, yend = 1), colour = "#0072B2", linewidth = 1.1) +
  geom_point(data = pts, aes(p1, p2), colour = "#0072B2", size = 2.4) +
  geom_text(data = pts, aes(p1, p2 + 0.22, label = paste0("x = ", gsub("-", "\u2212", x))), size = 3.6) +
  annotate("point", x = 0, y = 0, size = 2.5) + annotate("text", x = 0, y = -0.22, label = "O", size = 4.2) +
  annotate("text", x = 0.12, y = 0.5, label = "h", fontface = "italic", hjust = 0, size = 4.2) +
  annotate("text", x = 2.7, y = 0.78, label = "b + a x", hjust = 1, colour = "#0072B2", size = 4) +
  coord_equal(xlim = c(-2.8, 2.8), ylim = c(-0.35, 1.35)) +
  labs(x = "First axis", y = "Second axis", title = "A. A straight path b + a x")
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
fC <- ggplot() +
  geom_line(aes(u, 1 + sqrt(1 + u^2), colour = "Additive shift (not MDLM)"), linetype = "22") +
  geom_line(aes(u, sqrt(1 + u^2), colour = "Baseline")) +
  geom_line(aes(u, sqrt(1 + (u + 1)^2), colour = "w along the path: shift")) +
  geom_line(aes(u, sqrt(2^2 + u^2), colour = "w across the path: lift")) +
  scale_colour_manual(values = c("Baseline" = "#0072B2", "w along the path: shift" = "#D55E00",
                                 "w across the path: lift" = "#009E73", "Additive shift (not MDLM)" = "grey50"),
                      breaks = c("Baseline", "w along the path: shift", "w across the path: lift", "Additive shift (not MDLM)"), name = NULL) +
  coord_cartesian(ylim = c(0, 7.4)) + labs(x = "x", y = "Observed mean \u03bc(x)", title = "C. Shift and lift") +
  theme(aspect.ratio = 0.8, legend.position = "inside", legend.position.inside = c(0.5, 0.97), legend.justification.inside = c(0.5, 1),
        legend.background = element_blank(), legend.text = element_text(size = 10), legend.key.height = unit(0.9, "lines"))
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
plot_list[["fig2_signature"]] <- ggplot(shp, aes(u, mu)) + geom_line(colour = "#0072B2", linewidth = 1, na.rm = TRUE) +
  geom_text(data = unique(shp[, .(panel, eq)]), aes(x = 0, y = 3.4, label = eq), size = 4.5, inherit.aes = FALSE) +
  facet_wrap(~ panel, ncol = 2) + coord_cartesian(ylim = c(0, 3.6)) +
  labs(x = "x", y = "Observed mean \u03bc(x)") + theme(aspect.ratio = 0.7)

## Figure 3: Simulation Study 1 ----------------------------------------------------------------
f3d <- s1[n == 1000][, `:=`(Method = factor(meth1_lab[method], levels = meth1_lab[meth1]),
                             Arms = factor(shape_lab[shape], levels = shape_lab))]
BIAS_LIM <- c(-2.1, 0.6)
## off-scale biases are drawn at the edge of the panel and labelled with their value (points outside the clipping
## region also crash the rvg vector device)
f3d[, bias_c := pmin(pmax(bias, BIAS_LIM[1]), BIAS_LIM[2])]
f3o <- f3d[bias != bias_c][order(abs(bias))]
f3o[, y_lab := bias_c + sign(bias_c) * (0.14 + 0.17 * (seq_len(.N) - 1)), by = .(Arms, offset)]   # stacked beyond the edge
p3a <- ggplot(f3d, aes(offset, bias_c, colour = Method, shape = Method)) + geom_hline(yintercept = 0, colour = "grey60") +
  geom_line() + geom_point(size = 1.8) +
  geom_text(data = f3o, aes(offset + 0.04, y_lab, label = fmt(bias, 1)), size = 3, hjust = 1, show.legend = FALSE) +
  facet_wrap(~ Arms, nrow = 1) + scale_colour_manual(values = meth1_col) + scale_shape_manual(values = meth1_shp) +
  scale_x_continuous(breaks = mv, labels = c("0", "0.5", "1", "1.5")) +
  scale_y_continuous(expand = expansion(mult = c(0.2, 0.05))) + coord_cartesian(ylim = BIAS_LIM) +
  labs(x = NULL, y = "Median bias of the nadir") +
  theme(aspect.ratio = 0.9, legend.position = "none", panel.spacing.x = unit(0.9, "lines"))
p3b <- ggplot(f3d, aes(offset, cover, colour = Method, shape = Method)) + geom_hline(yintercept = 95, colour = "grey60") +
  geom_line() + geom_point(size = 1.8) + facet_wrap(~ Arms, nrow = 1) +
  scale_colour_manual(values = meth1_col, name = NULL) + scale_shape_manual(values = meth1_shp, name = NULL) +
  scale_x_continuous(breaks = mv, labels = c("0", "0.5", "1", "1.5")) + theme(panel.spacing.x = unit(0.9, "lines")) +
  labs(x = "Mean of the exposure distribution (true nadir at 0; \u22120.27 for asymmetric arms)", y = "Coverage of 95% intervals (%)") +
  theme(aspect.ratio = 0.9) + guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))
plot_list[["fig3_sim1"]] <- (p3a / p3b) & theme(strip.text = element_text(size = 10))

## Figure 4: Simulation Study 2 ----------------------------------------------------------------
f4d <- s2[, .(Scenario = factor(scen_lab[scenario], levels = scen_lab),
              Method = factor(meth2_lab[method], levels = rev(meth2_lab)), n = factor(formatC(n, big.mark = ",", format = "d")), rej)]
levels(f4d$Scenario) <- sub("^E\\. No shift, quadratic arms in group 1, straight arms in group 2$",
                            "E. No shift, quadratic and straight arms", levels(f4d$Scenario))
plot_list[["fig4_sim2"]] <- ggplot(f4d, aes(rej, Method, shape = n, colour = n)) +
  geom_vline(data = data.table(Scenario = factor(levels(f4d$Scenario)[c(1, 2, 4, 5)], levels = levels(f4d$Scenario)), v = 5),
             aes(xintercept = v), linetype = "22", colour = "grey50") +
  geom_point(size = 2.4) + facet_wrap(~ Scenario, ncol = 2) +
  scale_colour_manual(values = c("grey55", "black"), name = "n") + scale_shape_manual(values = c(1, 16), name = "n") +
  scale_x_continuous(limits = c(0, 100)) +
  labs(x = "95% intervals that exclude a zero difference (%):\ntype I error in A, B, D and E; power in C", y = NULL) +
  theme(aspect.ratio = 0.45, strip.text = element_text(size = 10), axis.text.y = element_text(size = 9))

## Figure 5: SUPPORT ----------------------------------------------------------------------------
sup_lab <- setNames(sapply(varlist$Exposure, lab_of), varlist$Exposure)
f5c <- sup_curve[, `:=`(Exposure = factor(sup_lab[variable], levels = sup_lab), Method = factor(meth_lab[method], levels = meth_lab))]
f5b <- sup_bins[, Exposure := factor(sup_lab[variable], levels = sup_lab)]
f5n <- sup_nadir[method == "MDLM-lambda"][, Exposure := factor(sup_lab[variable], levels = sup_lab)]
plot_list[["fig5_support"]] <- ggplot() +
  geom_point(data = f5b, aes(xr, y), colour = "grey55", size = 1.6) +
  geom_line(data = f5c, aes(xr, mu, colour = Method, linetype = Method), linewidth = 0.8) +
  geom_vline(data = f5n, aes(xintercept = est), colour = "#009E73", linetype = "dotted") +
  facet_wrap(~ Exposure, scales = "free_x", ncol = 3) +
  scale_colour_manual(values = meth_col, name = NULL) + scale_linetype_manual(values = meth_lty, name = NULL) +
  labs(x = NULL, y = "Mean log length of stay") + theme(aspect.ratio = 0.8)

## Figure 6: SLID -------------------------------------------------------------------------------
f6c <- slid_curve[, Method := factor(meth_lab[method], levels = meth_lab)]
f6p <- slid_peak[group != "Difference" & method == "MDLM-lambda", .(sex = group, est)]
plot_list[["fig6_slid"]] <- ggplot() +
  geom_point(data = slid_means, aes(age, wages, size = nb), colour = "grey55", alpha = 0.8) +
  geom_line(data = f6c, aes(age, mu, colour = Method, linetype = Method), linewidth = 0.8) +
  geom_vline(data = f6p, aes(xintercept = est), colour = "#009E73", linetype = "dotted") +
  facet_wrap(~ sex) + scale_size_area(max_size = 3, guide = "none") +
  scale_colour_manual(values = meth_col, name = NULL) + scale_linetype_manual(values = meth_lty, name = NULL) +
  coord_cartesian(ylim = c(0, 30)) +
  labs(x = "Age (years)", y = "Mean composite hourly wage (CAD)") + theme(aspect.ratio = 0.8) +
  guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))

## ---- save figures: PowerPoint (vector) and PNG at slide size --------------------------
dir.create("paper/figures", showWarnings = FALSE, recursive = TRUE)
doc <- read_pptx()
for (nm in names(plot_list)) {
  doc <- add_slide(doc, layout = "Blank", master = "Office Theme") %>%
    ph_with(dml(ggobj = plot_list[[nm]]), location = ph_location_fullsize())
  ggsave(file.path("paper/figures", paste0(nm, ".png")), plot_list[[nm]], width = 10, height = 7.5, dpi = 300)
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

saveRDS(list(ft_list = ft_list, s1 = s1, s1sym = s1sym, s2 = s2, sup_nadir = sup_nadir, sup_info = sup_info, zero_n = zero_n,
             sup_bench = sup_bench, sup_units = sup_units, pop = pop,
             sup_age = sup_age, dupont = dupont, slid_peak = slid_peak, slid_height = slid_height,
             slid_lambda = slid_lambda, slid_asym = slid_asym, slid_rss = slid_rss, slid_sep = slid_sep, slid_D = slid_D, s7 = s7,
             slid_n = c(all = nrow(sl), female = sum(male == 0), male = sum(male == 1)),
             support_n = nrow(out)),
        "results/paper_objects.rds")
cat("analysis done\n")
