## Monte Carlo studies (Section 4 of the paper)
##   Study 1: nadir of one U-shaped profile; arm shape x design asymmetry x sample size
##   Study 2: nadir difference between two subgroups whose exposure distributions differ
## Run from the project root:  Rscript R/simulation.R
## Output: results/sim1_raw.rds, results/sim2_raw.rds (one row per replicate and method)

source("R/functions.R")
library(mgcv); library(parallel)
RNGkind("L'Ecuyer-CMRG")
NCORE  <- min(72, detectCores() - 4)
REPS   <- as.integer(Sys.getenv("SIM_REPS", "2000"))   # set SIM_REPS for a quick test
SEED   <- 20181108
GRID_N <- 801                                    # grid for the GAM nadir
LAMBDA_RANGE <- c(0.25, 64)

## ---- Study 1 -------------------------------------------------------------------------
## Exposure x ~ N(offset, 1); true nadir at 0 except for the asymmetric curve.
## Response Y ~ Gamma with mean mu(x) and coefficient of variation 0.5.
shape_fun <- list(
  linear     = function(x) sqrt(1 + 2 * x^2),             # lambda = 2: straight arms (MDLM)
  quadratic  = function(x) 1 + 0.5 * x^2,                 # lambda = 1: quadratic arms
  asymmetric = function(x) sqrt(1 + 2 * x^2) + 0.5 * x    # unequal arm slopes, outside the family
)
tau_true <- c(linear = 0, quadratic = 0, asymmetric = -1 / sqrt(14))

grid1 <- CJ(shape = names(shape_fun), offset = c(0, 0.5, 1, 1.5), n = c(250, 1000, 4000),
            sorted = FALSE)[, cell := .I]

## Both intervals are stored: Fieller (lo, hi; set type) and delta method (lo_d, hi_d).
## With lambda estimated, the scale of theta moves with lambda while the nadir does not,
## so the delta method is the interval used for MDLM-lambda (see Section 3.3).
par_row <- function(method, fit, V, nv, t0) {
  f <- fieller(fit$theta, V, nv$a, nv$b)
  data.table(method = method, est = f$est, se = f$se, lo = f$lo, hi = f$hi, type = f$type,
             cover = fieller_covers(f, t0),
             lo_d = f$est - qnorm(.975) * f$se, hi_d = f$est + qnorm(.975) * f$se,
             lambda = fit$lambda, boundary = isTRUE(fit$at_boundary))
}
na_row <- function(method) data.table(method = method, est = NA_real_, se = NA_real_, lo = NA_real_,
                                      hi = NA_real_, type = "failed", cover = NA, lo_d = NA_real_,
                                      hi_d = NA_real_, lambda = NA_real_, boundary = NA)

sim1_one <- function(cell, rep) {
  g <- grid1[cell]
  set.seed(SEED + 1e5 * cell + rep)
  x <- rnorm(g$n, g$offset, 1)
  y <- rgamma(g$n, shape = 4, scale = shape_fun[[g$shape]](x) / 4)
  t0 <- tau_true[[g$shape]]
  X <- cbind("(Intercept)" = 1, x = x, "x^2" = x^2)
  nv <- nadir_vectors(X, "x")
  out <- list(
    tryCatch({ f <- fit_pq(y, X, 1); par_row("QR", f, vcov_pq(f), nv, t0) }, error = function(e) na_row("QR")),
    tryCatch({ f <- fit_pq(y, X, 2); par_row("MDLM", f, vcov_pq(f), nv, t0) }, error = function(e) na_row("MDLM")),
    tryCatch({ f <- fit_lambda(y, X, LAMBDA_RANGE); par_row("MDLM-lambda", f, f$V, nv, t0) },
             error = function(e) na_row("MDLM-lambda")),
    tryCatch({
      gm <- gam(y ~ s(x, k = 10, bs = "cr"), method = "REML")
      r <- quantile(x, c(.005, .995))
      ng <- nadir_gam(gm, list(data.frame(x = seq(r[1], r[2], length.out = GRID_N))))[[1]]
      ci <- quantile(ng$draws, c(.025, .975), names = FALSE)
      data.table(method = "GAM", est = ng$est, se = sd(ng$draws), lo = ci[1], hi = ci[2], type = "bounded",
                 cover = ci[1] <= t0 & t0 <= ci[2], lo_d = NA_real_, hi_d = NA_real_,
                 lambda = NA_real_, boundary = NA)
    }, error = function(e) na_row("GAM"))
  )
  ## symmetry diagnostic: robust score test for a cubic term on the link scale, lambda estimated
  p_sym <- tryCatch(asym_test(fit_lambda(y, X, LAMBDA_RANGE), x)[["p"]], error = function(e) NA_real_)
  rbindlist(out)[, `:=`(cell = cell, rep = rep, p_sym = p_sym)]
}

## ---- Study 2 -------------------------------------------------------------------------
## Two subgroups of equal size; x | group 0 ~ N(-0.75, 1), x | group 1 ~ N(0.75, 1).
## Target: difference in nadirs tau1 - tau0.
scen2 <- data.table(
  scenario = c("A", "B", "C", "D"),
  arms = c("straight", "quadratic", "straight", "straight"),
  tau0 = c(0, 0, -0.25, 0), tau1 = c(0, 0, 0.25, 0),
  h0 = 1, h1 = 1.5,
  s0 = sqrt(2), s1 = c(sqrt(2), sqrt(2), sqrt(2), sqrt(2) / 2)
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
  data.table(method = method, tau0 = f0$est, tau1 = f1$est, diff = d,
             lo = d - qnorm(.975) * se, hi = d + qnorm(.975) * se, lambda = fit$lambda)
}
na_row2 <- function(method) data.table(method = method, tau0 = NA_real_, tau1 = NA_real_, diff = NA_real_,
                                       lo = NA_real_, hi = NA_real_, lambda = NA_real_)

sim2_one <- function(cell, rep) {
  g <- grid2[cell]; sc <- scen2[scenario == g$scenario]
  set.seed(SEED + 7e5 + 1e5 * cell + rep)
  grp <- rep(0:1, each = g$n / 2)
  x <- rnorm(g$n, ifelse(grp == 1, 0.75, -0.75), 1)
  tau <- ifelse(grp == 1, sc$tau1, sc$tau0); h <- ifelse(grp == 1, sc$h1, sc$h0)
  s <- ifelse(grp == 1, sc$s1, sc$s0)
  mu <- if (sc$arms == "straight") sqrt(h^2 + s^2 * (x - tau)^2) else h + 0.5 * (x - tau)^2
  y <- rgamma(g$n, shape = 4, scale = mu / 4)
  Xs <- cbind(g0 = 1 - grp, g1 = grp, "x:g0" = x * (1 - grp), "x:g1" = x * grp,
              "x^2:g0" = x^2 * (1 - grp), "x^2:g1" = x^2 * grp)
  Xc <- cbind(Xs[, 1:4], "x^2" = x^2)
  out <- list(
    tryCatch({ f <- fit_pq(y, Xs, 1, int_cols = 1:2); diff_row("QR", f, vcov_pq(f), FALSE) },
             error = function(e) na_row2("QR")),
    tryCatch({ f <- fit_pq(y, Xs, 2, int_cols = 1:2); diff_row("MDLM, separate speeds", f, vcov_pq(f), FALSE) },
             error = function(e) na_row2("MDLM, separate speeds")),
    tryCatch({ f <- fit_pq(y, Xc, 2, int_cols = 1:2); diff_row("MDLM, common speed", f, vcov_pq(f), TRUE) },
             error = function(e) na_row2("MDLM, common speed")),
    tryCatch({ f <- fit_lambda(y, Xs, LAMBDA_RANGE, int_cols = 1:2); diff_row("MDLM-lambda", f, f$V, FALSE) },
             error = function(e) na_row2("MDLM-lambda")),
    tryCatch({
      fg <- factor(grp)
      gm <- gam(y ~ fg + s(x, by = fg, k = 10, bs = "cr"), method = "REML")
      nd <- lapply(0:1, function(k) {
        r <- quantile(x[grp == k], c(.005, .995))
        data.frame(x = seq(r[1], r[2], length.out = GRID_N), fg = factor(k, levels = 0:1))
      })
      ng <- nadir_gam(gm, nd)
      dd <- ng[[2]]$draws - ng[[1]]$draws
      ci <- quantile(dd, c(.025, .975), names = FALSE)
      data.table(method = "GAM", tau0 = ng[[1]]$est, tau1 = ng[[2]]$est, diff = ng[[2]]$est - ng[[1]]$est,
                 lo = ci[1], hi = ci[2], lambda = NA_real_)
    }, error = function(e) na_row2("GAM"))
  )
  rbindlist(out)[, `:=`(cell = cell, rep = rep)]
}

## ---- run -----------------------------------------------------------------------------
t1 <- Sys.time()
tasks1 <- CJ(cell = grid1$cell, rep = seq_len(REPS))
sim1 <- mclapply(seq_len(nrow(tasks1)), function(i) sim1_one(tasks1$cell[i], tasks1$rep[i]),
                 mc.cores = NCORE, mc.preschedule = TRUE) %>% rbindlist
sim1 <- merge(grid1, sim1, by = "cell")[, tau_true := tau_true[shape]]
saveRDS(sim1, "results/sim1_raw.rds")
cat("Study 1 done:", format(Sys.time() - t1), "\n")

t2 <- Sys.time()
tasks2 <- CJ(cell = grid2$cell, rep = seq_len(REPS))
sim2 <- mclapply(seq_len(nrow(tasks2)), function(i) sim2_one(tasks2$cell[i], tasks2$rep[i]),
                 mc.cores = NCORE, mc.preschedule = TRUE) %>% rbindlist
sim2 <- merge(grid2, sim2, by = "cell") %>% merge(scen2[, .(scenario, true_diff = tau1 - tau0)], by = "scenario")
saveRDS(sim2, "results/sim2_raw.rds")
cat("Study 2 done:", format(Sys.time() - t2), "\n")
