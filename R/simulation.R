## Monte Carlo studies (Section 4 of the paper)
##   Study 1: nadir of one U-shaped profile; arm shape x design asymmetry x sample size
##   Study 2: nadir difference between two subgroups whose exposure distributions differ
## Run from the project root:  Rscript R/simulation.R
## Output: results/sim1_raw.rds, results/sim2_raw.rds (one row per replicate and method)
## SIM_REPS sets the number of replicates (quick test), SIM_OUT the output folder and SIM_CORES the number of
## worker processes (results do not depend on it: every replicate sets its own seed).

source("R/functions.R")
library(mgcv); library(parallel)
RNGkind("L'Ecuyer-CMRG")
NCORE  <- as.integer(Sys.getenv("SIM_CORES", min(72, detectCores() - 4)))
REPS   <- as.integer(Sys.getenv("SIM_REPS", "2000"))
OUT    <- Sys.getenv("SIM_OUT", "results")
SEED   <- 20181108
GRID_N <- 801                                    # grid for the nadir of the GAM, spline and fractional polynomial
LAMBDA_RANGE <- c(0.25, 64)

## ---- Study 1 -------------------------------------------------------------------------
## Exposure x ~ N(offset, 1); true nadir at 0 except for the asymmetric curve.
## Response Y ~ Gamma with mean mu(x) and coefficient of variation 0.5.
## New shapes are appended at the end, so the cells (and seeds) of the others do not change.
shape_fun <- list(
  linear     = function(x) sqrt(1 + 2 * x^2),             # lambda = 2: straight arms (MDLM)
  quadratic  = function(x) 1 + 0.5 * x^2,                 # lambda = 1: quadratic arms
  asymmetric = function(x) sqrt(1 + 2 * x^2) + 0.5 * x,   # unequal arm slopes, outside the family
  log16      = function(x) (1 + 16 * x^2)^(1 / 16)        # lambda = 16: near-logarithmic arms, same floor and
)                                                          # curvature at the nadir as the straight arms
tau_true <- c(linear = 0, quadratic = 0, asymmetric = -1 / sqrt(14), log16 = 0)

grid1 <- CJ(shape = names(shape_fun), offset = c(0, 0.5, 1, 1.5), n = c(250, 1000, 4000),
            sorted = FALSE)[, cell := .I]

## Both intervals are stored: Fieller (lo, hi; set type) and delta method (lo_d, hi_d).
## With lambda estimated, the scale of theta moves with lambda while the nadir does not,
## so the delta method is the interval used for MDLM-lambda (see Section 3.3).
## curv: link-scale curvature b' theta; floor: link-scale value at the vertex, theta0 - (a' theta)^2 / (2 b' theta).
## The vertex is a minimum (a nadir) only when curv > 0 and, for lambda != 1, floor >= 0: with a negative floor the
## mean is not defined at the vertex (an imaginary floor, two separate branches); a zero floor is the V.
par_row <- function(method, fit, V, nv, t0) {
  f <- fieller(fit$theta, V, nv$a, nv$b); th <- fit$theta
  data.table(method = method, est = f$est, se = f$se, lo = f$lo, hi = f$hi, type = f$type,
             cover = fieller_covers(f, t0),
             lo_d = f$est - qnorm(.975) * f$se, hi_d = f$est + qnorm(.975) * f$se,
             lambda = fit$lambda, boundary = isTRUE(fit$at_boundary), curv = sum(nv$b * th),
             floor = th[["(Intercept)"]] - sum(nv$a * th)^2 / (2 * sum(nv$b * th)), edge = NA_integer_)
}
na_row <- function(method) data.table(method = method, est = NA_real_, se = NA_real_, lo = NA_real_,
                                      hi = NA_real_, type = "failed", cover = NA, lo_d = NA_real_,
                                      hi_d = NA_real_, lambda = NA_real_, boundary = NA, curv = NA_real_,
                                      floor = NA_real_, edge = NA_integer_)
## smoothers (GAM, spline, fractional polynomial): grid minimiser and percentile interval of the draws;
## edge: -1 or 1 when the minimiser is the lower or upper end of the grid gx, 0 otherwise
draw_row <- function(method, ng, t0, gx) {
  ci <- quantile(ng$draws, c(.025, .975), names = FALSE)
  data.table(method = method, est = ng$est, se = sd(ng$draws), lo = ci[1], hi = ci[2], type = "bounded",
             cover = ci[1] <= t0 & t0 <= ci[2], lo_d = NA_real_, hi_d = NA_real_, lambda = NA_real_, boundary = NA,
             curv = NA_real_, floor = NA_real_,
             edge = if (ng$est <= gx[1]) -1L else if (ng$est >= gx[length(gx)]) 1L else 0L)
}

sim1_one <- function(cell, rep) {
  g <- grid1[cell]
  set.seed(SEED + 1e5 * cell + rep)
  x <- rnorm(g$n, g$offset, 1)
  y <- rgamma(g$n, shape = 4, scale = shape_fun[[g$shape]](x) / 4)
  t0 <- tau_true[[g$shape]]
  X <- cbind("(Intercept)" = 1, x = x, "x^2" = x^2)
  nv <- nadir_vectors(X, "x")
  r <- quantile(x, c(.005, .995)); gx <- seq(r[1], r[2], length.out = GRID_N)
  fl <- tryCatch(fit_lambda(y, X, LAMBDA_RANGE, x = x), error = function(e) NULL)
  ## order of the random draws: GAM, then spline, then fractional polynomial
  out <- list(
    tryCatch({ f <- fit_pq(y, X, 1); par_row("QR", f, vcov_pq(f), nv, t0) }, error = function(e) na_row("QR")),
    tryCatch({ f <- fit_pq(y, X, 2, x = x); par_row("MDLM", f, vcov_pq(f), nv, t0) }, error = function(e) na_row("MDLM")),
    if (is.null(fl)) na_row("MDLM-lambda") else par_row("MDLM-lambda", fl, fl$V, nv, t0),
    tryCatch({
      gm <- gam(y ~ s(x, k = 10, bs = "cr"), method = "REML")
      draw_row("GAM", nadir_gam(gm, list(data.frame(x = gx)))[[1]], t0, gx)
    }, error = function(e) na_row("GAM")),
    tryCatch({
      kn <- quantile(x, RCS_Q, names = FALSE)
      draw_row("RCS", nadir_lm(y, rcs_basis(x, kn), rcs_basis(gx, kn), gx), t0, gx)
    }, error = function(e) na_row("RCS")),
    tryCatch({
      sh <- fp_shift(x); pw <- fp2_select(x, y, sh)
      draw_row("FP", nadir_lm(y, fp_basis(x, pw, sh), fp_basis(gx, pw, sh), gx), t0, gx)
    }, error = function(e) na_row("FP"))
  )
  ## symmetry diagnostic: robust score test for a cubic term on the link scale, at the fit with lambda estimated
  p_sym <- if (is.null(fl)) NA_real_ else tryCatch(asym_test(fl, x)[["p"]], error = function(e) NA_real_)
  rbindlist(out)[, `:=`(cell = cell, rep = rep, p_sym = p_sym)]
}

## ---- Study 2 -------------------------------------------------------------------------
## Two subgroups of equal size; x | group 0 ~ N(-0.75, 1), x | group 1 ~ N(0.75, 1).
## Target: difference in nadirs tau1 - tau0.
## E: group 0 has quadratic arms and group 1 straight arms (the first group of B and the second of A).
## F: both groups have the asymmetric curve of Study 1, outside the family, so their nadirs are equal (-1 / sqrt(14)).
## New scenarios are appended at the end, so the cells (and seeds) of the others do not change.
scen2 <- data.table(
  scenario = c("A", "B", "C", "D", "E", "F"),
  arms0 = c("straight", "quadratic", "straight", "straight", "quadratic", "asymmetric"),
  arms1 = c("straight", "quadratic", "straight", "straight", "straight", "asymmetric"),
  tau0 = c(0, 0, -0.25, 0, 0, 0), tau1 = c(0, 0, 0.25, 0, 0, 0),
  h0 = 1, h1 = c(1.5, 1.5, 1.5, 1.5, 1.5, 1),
  s0 = sqrt(2), s1 = c(sqrt(2), sqrt(2), sqrt(2), sqrt(2) / 2, sqrt(2), sqrt(2))
)
grid2 <- CJ(scenario = scen2$scenario, n = c(1000, 4000), sorted = FALSE)[, cell := .I]

diff_row <- function(method, fit, V, common) {
  nm <- colnames(fit$X)
  a0 <- b0 <- a1 <- b1 <- setNames(rep(0, length(nm)), nm)
  a0["x:g0"] <- 1; a1["x:g1"] <- 1
  if (common) { b0["x^2"] <- 2; b1["x^2"] <- 2 } else { b0["x^2:g0"] <- 2; b1["x^2:g1"] <- 2 }
  f0 <- fieller(fit$theta, V, a0, b0); f1 <- fieller(fit$theta, V, a1, b1)
  gd <- f1$grad - f0$grad
  d <- f1$est - f0$est; se <- sqrt(drop(crossprod(gd, V %*% gd)))
  th <- fit$theta
  data.table(method = method, tau0 = f0$est, tau1 = f1$est, diff = d,
             lo = d - qnorm(.975) * se, hi = d + qnorm(.975) * se, lambda = fit$lambda,
             curv0 = sum(b0 * th), curv1 = sum(b1 * th),
             floor0 = th[["g0"]] - sum(a0 * th)^2 / (2 * sum(b0 * th)), floor1 = th[["g1"]] - sum(a1 * th)^2 / (2 * sum(b1 * th)))
}
na_row2 <- function(method) data.table(method = method, tau0 = NA_real_, tau1 = NA_real_, diff = NA_real_,
                                       lo = NA_real_, hi = NA_real_, lambda = NA_real_, curv0 = NA_real_, curv1 = NA_real_,
                                       floor0 = NA_real_, floor1 = NA_real_)
## separate fits in the two groups: independent draws (smoothers) or independent estimates (MDLM-lambda)
sep_draw_row <- function(method, nd) {
  dd <- nd[[2]]$draws - nd[[1]]$draws
  ci <- quantile(dd, c(.025, .975), names = FALSE)
  data.table(method = method, tau0 = nd[[1]]$est, tau1 = nd[[2]]$est, diff = nd[[2]]$est - nd[[1]]$est,
             lo = ci[1], hi = ci[2], lambda = NA_real_, curv0 = NA_real_, curv1 = NA_real_, floor0 = NA_real_, floor1 = NA_real_)
}

sim2_one <- function(cell, rep) {
  g <- grid2[cell]; sc <- scen2[scenario == g$scenario]
  set.seed(SEED + 7e5 + 1e5 * cell + rep)
  grp <- rep(0:1, each = g$n / 2)
  x <- rnorm(g$n, ifelse(grp == 1, 0.75, -0.75), 1)
  tau <- ifelse(grp == 1, sc$tau1, sc$tau0); h <- ifelse(grp == 1, sc$h1, sc$h0)
  s <- ifelse(grp == 1, sc$s1, sc$s0); arms <- ifelse(grp == 1, sc$arms1, sc$arms0)
  mu <- ifelse(arms == "straight", sqrt(h^2 + s^2 * (x - tau)^2),
               ifelse(arms == "quadratic", h + 0.5 * (x - tau)^2, sqrt(h^2 + s^2 * (x - tau)^2) + 0.5 * (x - tau)))
  y <- rgamma(g$n, shape = 4, scale = mu / 4)
  Xs <- cbind(g0 = 1 - grp, g1 = grp, "x:g0" = x * (1 - grp), "x:g1" = x * grp,
              "x^2:g0" = x^2 * (1 - grp), "x^2:g1" = x^2 * grp)
  Xc <- cbind(Xs[, 1:4], "x^2" = x^2)
  ig <- lapply(0:1, function(k) which(grp == k))
  gx <- lapply(ig, function(i) { r <- quantile(x[i], c(.005, .995)); seq(r[1], r[2], length.out = GRID_N) })
  ## order of the random draws: GAM, then spline, then fractional polynomial
  out <- list(
    tryCatch({ f <- fit_pq(y, Xs, 1, int_cols = 1:2); diff_row("QR", f, vcov_pq(f), FALSE) },
             error = function(e) na_row2("QR")),
    tryCatch({ f <- fit_pq(y, Xs, 2, int_cols = 1:2, x = x, groups = grp)
               diff_row("MDLM, separate speeds", f, vcov_pq(f), FALSE) },
             error = function(e) na_row2("MDLM, separate speeds")),
    tryCatch({ f <- fit_pq(y, Xc, 2, int_cols = 1:2, x = x, groups = grp)
               diff_row("MDLM, common speed", f, vcov_pq(f), TRUE) },
             error = function(e) na_row2("MDLM, common speed")),
    tryCatch({ f <- fit_lambda(y, Xs, LAMBDA_RANGE, int_cols = 1:2, x = x, groups = grp)
               diff_row("MDLM-lambda", f, f$V, FALSE) },
             error = function(e) na_row2("MDLM-lambda")),
    tryCatch({
      fg <- factor(grp)
      gm <- gam(y ~ fg + s(x, by = fg, k = 10, bs = "cr"), method = "REML")
      nd <- lapply(0:1, function(k) data.frame(x = gx[[k + 1]], fg = factor(k, levels = 0:1)))
      sep_draw_row("GAM", nadir_gam(gm, nd))       # one set of posterior draws: joint for the two groups
    }, error = function(e) na_row2("GAM")),
    tryCatch({
      nd <- lapply(1:2, function(k) { i <- ig[[k]]; kn <- quantile(x[i], RCS_Q, names = FALSE)
        nadir_lm(y[i], rcs_basis(x[i], kn), rcs_basis(gx[[k]], kn), gx[[k]]) })
      sep_draw_row("RCS", nd)
    }, error = function(e) na_row2("RCS")),
    tryCatch({
      nd <- lapply(1:2, function(k) { i <- ig[[k]]; sh <- fp_shift(x[i]); pw <- fp2_select(x[i], y[i], sh)
        nadir_lm(y[i], fp_basis(x[i], pw, sh), fp_basis(gx[[k]], pw, sh), gx[[k]]) })
      sep_draw_row("FP", nd)
    }, error = function(e) na_row2("FP")),
    tryCatch({                                      # lambda estimated separately in each group
      nd <- lapply(ig, function(i) {
        Xk <- cbind("(Intercept)" = 1, x = x[i], "x^2" = x[i]^2); nv <- nadir_vectors(Xk, "x")
        f <- fit_lambda(y[i], Xk, LAMBDA_RANGE, x = x[i]); ff <- fieller(f$theta, f$V, nv$a, nv$b)
        c(est = ff$est, se = ff$se, curv = sum(nv$b * f$theta),
          floor = f$theta[["(Intercept)"]] - sum(nv$a * f$theta)^2 / (2 * sum(nv$b * f$theta)),
          lambda = f$lambda, bnd = as.numeric(f$at_boundary),                  # lambda within 0.1% of an end of its range
          p_sym = tryCatch(asym_test(f, x[i])[["p"]], error = function(e) NA_real_)) })   # cubic score test in the group
      d <- nd[[2]][["est"]] - nd[[1]][["est"]]; se <- sqrt(nd[[1]][["se"]]^2 + nd[[2]][["se"]]^2)
      data.table(method = "MDLM-lambda, separate", tau0 = nd[[1]][["est"]], tau1 = nd[[2]][["est"]], diff = d,
                 lo = d - qnorm(.975) * se, hi = d + qnorm(.975) * se, lambda = NA_real_,
                 curv0 = nd[[1]][["curv"]], curv1 = nd[[2]][["curv"]], floor0 = nd[[1]][["floor"]], floor1 = nd[[2]][["floor"]],
                 lambda0 = nd[[1]][["lambda"]], lambda1 = nd[[2]][["lambda"]], bnd0 = nd[[1]][["bnd"]] == 1, bnd1 = nd[[2]][["bnd"]] == 1,
                 p_sym0 = nd[[1]][["p_sym"]], p_sym1 = nd[[2]][["p_sym"]])
    }, error = function(e) na_row2("MDLM-lambda, separate"))
  )
  rbindlist(out, fill = TRUE)[, `:=`(cell = cell, rep = rep)]   # the separate fits add lambda, boundary and score test per group
}

## ---- run -----------------------------------------------------------------------------
t1 <- Sys.time()
tasks1 <- CJ(cell = grid1$cell, rep = seq_len(REPS))
sim1 <- mclapply(seq_len(nrow(tasks1)), function(i) sim1_one(tasks1$cell[i], tasks1$rep[i]),
                 mc.cores = NCORE, mc.preschedule = TRUE) %>% rbindlist
sim1 <- merge(grid1, sim1, by = "cell")[, tau_true := tau_true[shape]]
saveRDS(sim1, file.path(OUT, "sim1_raw.rds"))
cat("Study 1 done:", format(Sys.time() - t1), "\n")

t2 <- Sys.time()
tasks2 <- CJ(cell = grid2$cell, rep = seq_len(REPS))
sim2 <- mclapply(seq_len(nrow(tasks2)), function(i) sim2_one(tasks2$cell[i], tasks2$rep[i]),
                 mc.cores = NCORE, mc.preschedule = TRUE) %>% rbindlist(fill = TRUE)   # a failed separate fit has no per-group columns
sim2 <- merge(grid2, sim2, by = "cell") %>% merge(scen2[, .(scenario, true_diff = tau1 - tau0)], by = "scenario")
saveRDS(sim2, file.path(OUT, "sim2_raw.rds"))
cat("Study 2 done:", format(Sys.time() - t2), "\n")
