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
fmt <- function(x, d = 1) gsub("-", "\u2212", sprintf("%.*f", as.integer(d), x))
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
                  legend.position = "bottom"))
ft_style <- function(ft) {
  ft %>% theme_booktabs() %>% fontsize(size = 9, part = "all") %>% font(fontname = "Arial", part = "all") %>%
    align(align = "center", part = "header") %>% autofit()
}

## =======================================================================================
## 1. Simulation Study 1: nadir of one profile
## =======================================================================================
sim1 <- readRDS("results/sim1_raw.rds"); sim2 <- readRDS("results/sim2_raw.rds")
sim1[, err := est - tau_true]
sim1[, cov := fifelse(method == "MDLM-lambda", lo_d <= tau_true & tau_true <= hi_d, cover)]
sim1[, wid_r := fifelse(type == "failed", NA_real_, fifelse(method == "MDLM-lambda", hi_d - lo_d, fifelse(type == "bounded", hi - lo, Inf)))]
s1 <- sim1[, .(bias = median(err, na.rm = TRUE), rsd = mad(est, na.rm = TRUE),
               cover = 100 * mean(cov, na.rm = TRUE),
               unb = 100 * mean(type[type != "failed"] %in% c("two rays", "ray", "whole line")),
               wid = median(wid_r, na.rm = TRUE),
               lam = median(lambda, na.rm = TRUE), fail = sum(type == "failed")),
           by = .(shape, offset, n, method)]
s1sym <- unique(sim1[, .(shape, offset, n, rep, p_sym)])[
  , .(rej = 100 * mean(p_sym < 0.05, na.rm = TRUE)), by = .(shape, offset, n)]
shape_lab <- c(linear = "Straight (\u03bb = 2)", quadratic = "Quadratic (\u03bb = 1)", asymmetric = "Asymmetric")

t1_long <- s1[, .(n, Arms = shape_lab[shape], offset = fmt(offset, 1), method,
                  Bias = fmt(bias, 3), SD = fmt(rsd, 3), Cover = fmt(cover, 1))]
t1_wide <- dcast(t1_long, n + Arms + offset ~ method, value.var = c("Bias", "SD", "Cover"))
mcols <- c("QR", "MDLM", "MDLM-lambda", "GAM")
t1_wide <- t1_wide[, c("n", "Arms", "offset", paste0(rep(c("Bias_", "SD_", "Cover_"), 4), rep(mcols, each = 3))), with = FALSE]
t1_wide[, Arms := factor(Arms, levels = shape_lab)]; setorder(t1_wide, n, Arms, offset)
t1_wide[, Arms := as.character(Arms)]

sim1_foot <- c(
  "Exposure x ~ N(m, 1); response Y ~ Gamma with mean \u03bc(x) and coefficient of variation 0.5; 2000 replicates per cell. Straight arms: \u03bc = \u221a(1 + 2x\u00b2); quadratic arms: \u03bc = 1 + 0.5x\u00b2 (both with nadir 0); asymmetric: \u03bc = \u221a(1 + 2x\u00b2) + 0.5x (nadir \u22121/\u221a14 = \u22120.267).",
  "Bias, median of (estimate \u2212 true nadir); SD, 1.4826 \u00d7 median absolute deviation of the estimates; both in units of the exposure SD. Cover, percentage of 95% intervals that contain the true nadir (Monte Carlo SE about 0.5 percentage points for coverage near 95% and at most 1.1).",
  "Intervals: Fieller (quadratic and MDLM with \u03bb = 2); delta method with the joint (\u03b8, \u03bb) covariance (MDLM with \u03bb estimated by profile least squares over [0.25, 64]); 2.5th and 97.5th percentiles of the grid minimizers of 1000 posterior draws (GAM, cubic regression spline with 10 knots, REML). Sandwich covariance: observed-Hessian bread and HC3 residuals."
)
make_t1 <- function(dt, cap, with_n = FALSE) {
  d <- copy(dt); if (!with_n) d[, n := NULL] else d[, n := formatC(n, format = "d", big.mark = ",")]
  nm <- names(d)
  ft <- flextable(d) %>%
    set_header_labels(values = setNames(as.list(c(if (with_n) "n", "True arms", "Exposure mean m",
                                                  rep(c("Bias", "SD", "Cover (%)"), 4))), nm)) %>%
    add_header_row(values = c(rep("", ifelse(with_n, 3, 2)), meth_lab), colwidths = c(rep(1, ifelse(with_n, 3, 2)), 3, 3, 3, 3)) %>%
    merge_v(j = if (with_n) c("n", "Arms") else "Arms") %>% valign(j = if (with_n) 1:2 else 1, valign = "top") %>%
    align(j = if (with_n) 1:2 else 1, align = "left", part = "body") %>%
    align(j = (ifelse(with_n, 3, 2) + 1):ncol(d), align = "center", part = "body") %>%
    set_caption(cap) %>% add_footer_lines(sim1_foot)
  fl <- s1[fail > 0 & n %in% dt$n]                                 # replicates dropped for non-convergence
  fit_lab <- c(QR = "quadratic regression", MDLM = "MDLM with \u03bb = 2", "MDLM-lambda" = "MDLM with \u03bb estimated", GAM = "GAM")
  if (nrow(fl)) ft <- add_footer_lines(ft, paste0("Not converged and excluded: ",
    paste0(fl$fail, " replicate", fifelse(fl$fail > 1, "s", ""), " of ", fit_lab[fl$method], " (",
           c(linear = "straight", quadratic = "quadratic", asymmetric = "asymmetric")[fl$shape],
           " arms, n = ", fl$n, ", m = ", fl$offset, ")", collapse = "; "), "."))
  ft_style(ft) %>% hline(i = 1, j = (ifelse(with_n, 3, 2) + 1):ncol(d), part = "header", border = fp_border_default(width = 0.75)) %>%
    fix_border_issues()
}
ft_list <- list()
ft_list[["Table1"]] <- make_t1(t1_wide[n == 1000], "Table 1. Simulation Study 1: estimation of the nadir with n = 1000")
ft_list[["TableS1"]] <- make_t1(t1_wide[n != 1000], "Table S1. Simulation Study 1: estimation of the nadir with n = 250 and n = 4000", with_n = TRUE)

tS2 <- dcast(s1sym[, .(Arms = factor(shape_lab[shape], levels = shape_lab), offset = fmt(offset, 1),
                       n = paste0("n = ", formatC(n, format = "d", big.mark = ",")), rej = fmt(rej, 1))],
             Arms + offset ~ n, value.var = "rej")[, Arms := as.character(Arms)]
setcolorder(tS2, c("Arms", "offset", "n = 250", "n = 1,000", "n = 4,000"))
ft_list[["TableS2"]] <- flextable(tS2) %>%
  set_header_labels(Arms = "True arms", offset = "Exposure mean m") %>%
  add_header_row(values = c("", "", "Rejection at the 5% level (%)"), colwidths = c(1, 1, 3)) %>%
  merge_v(j = "Arms") %>% valign(j = 1, valign = "top") %>% align(j = 1, align = "left", part = "body") %>%
  align(j = 2:5, align = "center", part = "body") %>%
  set_caption("Table S2. Simulation Study 1: rejection rate of the cubic score test, a check of symmetry about the nadir") %>%
  add_footer_lines(c("Heteroskedasticity-robust score (Lagrange multiplier) test for a cubic term on the link scale, computed at the symmetric fit with \u03bb estimated; rows with straight or quadratic arms give the type I error, rows with asymmetric arms the power.",
                     "Design as in Table 1; 2000 replicates per cell.")) %>% ft_style()

## =======================================================================================
## 2. Simulation Study 2: nadir difference between two subgroups
## =======================================================================================
scen_lab <- c(A = "A. No shift, straight arms", B = "B. No shift, quadratic arms",
              C = "C. Shift of 0.5, straight arms", D = "D. No shift, straight arms, unequal speeds")
meth2_lab <- c(QR = "Quadratic (\u03bb = 1)", "MDLM, separate speeds" = "MDLM (\u03bb = 2), separate speeds",
               "MDLM, common speed" = "MDLM (\u03bb = 2), common speed", "MDLM-lambda" = "MDLM (\u03bb estimated)", GAM = "GAM")
s2 <- sim2[, .(mdiff = mean(diff, na.rm = TRUE), rej = 100 * mean(!(lo <= 0 & 0 <= hi), na.rm = TRUE),
               cover = 100 * mean(lo <= true_diff & true_diff <= hi, na.rm = TRUE), fail = sum(is.na(diff))),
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
    "Two equal groups with x ~ N(\u22120.75, 1) and x ~ N(0.75, 1); \u03bc = \u221a(h\u00b2 + s\u00b2(x \u2212 \u03c4)\u00b2) (straight arms) or h + 0.5(x \u2212 \u03c4)\u00b2 (quadratic arms) with floors h = 1 and 1.5, speeds s = \u221a2 in both groups (A and C) or \u221a2 and \u221a2/2 (D); Y ~ Gamma with coefficient of variation 0.5; 2000 replicates. True difference in nadir 0 (A, B, D) or 0.5 (C).",
    "Mean difference, mean of the estimated difference (group 2 \u2212 group 1). Reject, percentage of 95% intervals that exclude 0 (type I error in A, B, D; power in C). Cover, percentage of 95% intervals that contain the true difference.",
    "Parametric models fit group-specific link-scale quadratics; the common-speed MDLM shares the x\u00b2 coefficient, and MDLM with \u03bb estimated shares \u03bb. Intervals: delta method (joint (\u03b8, \u03bb) covariance when \u03bb is estimated); joint posterior draws of the grid minimizers for GAM with group-specific smooths. Sandwich covariance: observed-Hessian bread and HC3 residuals.")) %>%
  ft_style()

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
  fq <- fit_pq(dd$y, X, 1); fm <- fit_pq(dd$y, X, 2); fl <- fit_lambda(dd$y, X)
  nq <- fieller(fq$theta, vcov_pq(fq), nv$a, nv$b); nm <- fieller(fm$theta, vcov_pq(fm), nv$a, nv$b)
  nl <- fieller(fl$theta, fl$V, nv$a, nv$b)
  g <- gam(y ~ s(x, k = 10, bs = "cr"), data = data.frame(y = dd$y, x = x), method = "REML")
  r <- quantile(x, c(0.005, 0.995))
  ng <- nadir_gam(g, list(data.frame(x = seq(r[1], r[2], length.out = 801))))[[1]]
  sl <- sqrt(fl$V_joint["lambda", "lambda"])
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
  list(nadir = nadir, info = info, curve = curve, bins = bins, age = age)
})
sup_nadir <- rbindlist(lapply(sup_list, `[[`, "nadir")); sup_info <- rbindlist(lapply(sup_list, `[[`, "info"))
sup_curve <- rbindlist(lapply(sup_list, `[[`, "curve")); sup_bins <- rbindlist(lapply(sup_list, `[[`, "bins"))
sup_age <- rbindlist(lapply(sup_list, `[[`, "age"))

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
    "Intervals: Fieller (quadratic, MDLM with \u03bb = 2; sets can be unbounded); delta method with the joint (\u03b8, \u03bb) covariance (MDLM with \u03bb estimated by profile least squares over [0.25, 64]; interval for \u03bb on the log scale); percentiles of the grid minimizers of 1000 posterior draws (GAM, cubic regression spline with 10 knots, REML). Sandwich covariance: observed-Hessian bread and HC3 residuals.",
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

## Kim (2018) example: 996-patient SUPPORT teaching subset (Dupont 2009)
dp <- out.dupont[!is.na(map)]
Xd <- cbind("(Intercept)" = 1, x = dp$map, "x^2" = dp$map^2); nvd <- nadir_vectors(Xd, "x")
fd_m <- fit_pq(dp$loglos, Xd, 2); fd_q <- fit_pq(dp$loglos, Xd, 1)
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
sq <- fit_pq(ys_, Xs, 1, int_cols = 1:2); sm <- fit_pq(ys_, Xs, 2, int_cols = 1:2); slm <- fit_lambda(ys_, Xs, int_cols = 1:2)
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
slid_asym <- asym_test(fit_lambda(ys_, Xs, int_cols = 1:2), xs_)   # pooled cubic direction, both sexes
slid_rss <- c(QR = sq$rss, MDLM = sm$rss, "MDLM-lambda" = slm$rss, GAM = sum(residuals(gs)^2))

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
    "Intervals: Fieller for each sex (quadratic, MDLM with \u03bb = 2); delta method for the difference and for MDLM with \u03bb estimated (joint (\u03b8, \u03bb) covariance); percentiles of 1000 posterior draws of the grid maximizers (GAM with sex-specific cubic regression splines, REML). Sandwich covariance: observed-Hessian bread and HC3 residuals.")) %>%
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
## 5. Figures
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
f3d <- s1[n == 1000][, `:=`(Method = factor(meth_lab[method], levels = meth_lab),
                             Arms = factor(shape_lab[shape], levels = shape_lab))]
p3a <- ggplot(f3d, aes(offset, bias, colour = Method)) + geom_hline(yintercept = 0, colour = "grey60") +
  geom_line() + geom_point(size = 2) + facet_wrap(~ Arms) +
  scale_colour_manual(values = meth_col) + coord_cartesian(ylim = c(-2.1, 0.45)) +
  labs(x = NULL, y = "Median bias of the nadir") + theme(aspect.ratio = 0.8, legend.position = "none")
p3b <- ggplot(f3d, aes(offset, cover, colour = Method)) + geom_hline(yintercept = 95, colour = "grey60") +
  geom_line() + geom_point(size = 2) + facet_wrap(~ Arms) +
  scale_colour_manual(values = meth_col, name = NULL) +
  labs(x = "Mean of the exposure distribution (true nadir at 0; \u22120.27 for asymmetric arms)", y = "Coverage of 95% intervals (%)") +
  theme(aspect.ratio = 0.8)
plot_list[["fig3_sim1"]] <- p3a / p3b

## Figure 4: Simulation Study 2 ----------------------------------------------------------------
f4d <- s2[, .(Scenario = factor(scen_lab[scenario], levels = scen_lab),
              Method = factor(meth2_lab[method], levels = rev(meth2_lab)), n = factor(formatC(n, big.mark = ",", format = "d")), rej)]
plot_list[["fig4_sim2"]] <- ggplot(f4d, aes(rej, Method, shape = n, colour = n)) +
  geom_vline(data = data.table(Scenario = factor(scen_lab[c("A", "B", "D")], levels = scen_lab), v = 5),
             aes(xintercept = v), linetype = "22", colour = "grey50") +
  geom_point(size = 3) + facet_wrap(~ Scenario, ncol = 2) +
  scale_colour_manual(values = c("grey55", "black"), name = "n") + scale_shape_manual(values = c(1, 16), name = "n") +
  scale_x_continuous(limits = c(0, 100)) +
  labs(x = "Intervals excluding no difference (%): type I error in A, B, D; power in C", y = NULL) +
  theme(aspect.ratio = 0.6)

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
             sup_age = sup_age, dupont = dupont, slid_peak = slid_peak, slid_height = slid_height,
             slid_lambda = slid_lambda, slid_asym = slid_asym, slid_rss = slid_rss,
             slid_n = c(all = nrow(sl), female = sum(male == 0), male = sum(male == 1)),
             support_n = nrow(out)),
        "results/paper_objects.rds")
cat("analysis done\n")
