## Study 2, finite samples: the two least-squares smoothers that are nearly unbiased in the limit (Table S6)
##   restricted cubic spline with six knots at the percentiles of each subgroup's exposure
##   local quadratic regression (loess, degree 2, span 0.5) in each subgroup
## The data sets are those of Study 2 in R/simulation.R: same cells, replicates and seeds, so the results can be set
## beside Table 2 replicate by replicate.
## Run from the project root after R/simulation.R:   Rscript R/simulation_smoothers.R
## Output: results/sim2_smooth_raw.rds (one row per replicate and method)

source("R/functions.R")
library(parallel)
RNGkind("L'Ecuyer-CMRG")
NCORE  <- as.integer(Sys.getenv("SIM_CORES", min(32, detectCores() - 4)))
REPS   <- as.integer(Sys.getenv("SIM_REPS", "2000"))
OUT    <- Sys.getenv("SIM_OUT", "results")
SEED   <- 20181108
GRID_N <- 801

## the design of Study 2 (as in R/simulation.R)
scen2 <- data.table(
  scenario = c("A", "B", "C", "D", "E", "F"),
  arms0 = c("straight", "quadratic", "straight", "straight", "quadratic", "asymmetric"),
  arms1 = c("straight", "quadratic", "straight", "straight", "straight", "asymmetric"),
  tau0 = c(0, 0, -0.25, 0, 0, 0), tau1 = c(0, 0, 0.25, 0, 0, 0),
  h0 = 1, h1 = c(1.5, 1.5, 1.5, 1.5, 1.5, 1),
  s0 = sqrt(2), s1 = c(sqrt(2), sqrt(2), sqrt(2), sqrt(2) / 2, sqrt(2), sqrt(2))
)
grid2 <- CJ(scenario = scen2$scenario, n = c(1000, 4000), sorted = FALSE)[, cell := .I]
RCS6_Q <- seq(0.05, 0.95, length.out = 6)            # Harrell's default percentiles for six knots

smooth2_one <- function(cell, rep) {
  g <- grid2[cell]; sc <- scen2[scenario == g$scenario]
  set.seed(SEED + 7e5 + 1e5 * cell + rep)            # the seed of the same replicate in Study 2
  grp <- rep(0:1, each = g$n / 2)
  x <- rnorm(g$n, ifelse(grp == 1, 0.75, -0.75), 1)
  tau <- ifelse(grp == 1, sc$tau1, sc$tau0); h <- ifelse(grp == 1, sc$h1, sc$h0)
  s <- ifelse(grp == 1, sc$s1, sc$s0); arms <- ifelse(grp == 1, sc$arms1, sc$arms0)
  mu <- ifelse(arms == "straight", sqrt(h^2 + s^2 * (x - tau)^2),
               ifelse(arms == "quadratic", h + 0.5 * (x - tau)^2, sqrt(h^2 + s^2 * (x - tau)^2) + 0.5 * (x - tau)))
  y <- rgamma(g$n, shape = 4, scale = mu / 4)
  ig <- lapply(0:1, function(k) which(grp == k))
  gx <- lapply(ig, function(i) { r <- quantile(x[i], c(.005, .995)); seq(r[1], r[2], length.out = GRID_N) })
  rcs <- tryCatch({
    nd <- lapply(1:2, function(k) { i <- ig[[k]]; kn <- quantile(x[i], RCS6_Q, names = FALSE)
      nadir_lm(y[i], rcs_basis(x[i], kn), rcs_basis(gx[[k]], kn), gx[[k]]) })
    ci <- quantile(nd[[2]]$draws - nd[[1]]$draws, c(.025, .975), names = FALSE)
    data.table(method = "RCS, 6 knots", tau0 = nd[[1]]$est, tau1 = nd[[2]]$est, lo = ci[1], hi = ci[2])
  }, error = function(e) data.table(method = "RCS, 6 knots", tau0 = NA_real_, tau1 = NA_real_, lo = NA_real_, hi = NA_real_))
  lq <- tryCatch({
    t <- sapply(1:2, function(k) { i <- ig[[k]]
      f <- loess(y ~ x, data.frame(x = x[i], y = y[i]), span = 0.5, degree = 2, family = "gaussian",
                 control = loess.control(surface = "direct"))
      gx[[k]][which.min(predict(f, data.frame(x = gx[[k]])))] })
    data.table(method = "Local quadratic, span 0.5", tau0 = t[1], tau1 = t[2], lo = NA_real_, hi = NA_real_)
  }, error = function(e) data.table(method = "Local quadratic, span 0.5", tau0 = NA_real_, tau1 = NA_real_, lo = NA_real_, hi = NA_real_))
  rbind(rcs, lq)[, `:=`(diff = tau1 - tau0, cell = cell, rep = rep)]
}

t0 <- Sys.time()
tasks <- CJ(cell = grid2$cell, rep = seq_len(REPS))
sm2 <- mclapply(seq_len(nrow(tasks)), function(i) smooth2_one(tasks$cell[i], tasks$rep[i]),
                mc.cores = NCORE, mc.preschedule = TRUE) %>% rbindlist
sm2 <- merge(grid2, sm2, by = "cell") %>% merge(scen2[, .(scenario, true_diff = tau1 - tau0)], by = "scenario")
saveRDS(sm2, file.path(OUT, "sim2_smooth_raw.rds"))
cat("Study 2 smoothers done:", format(Sys.time() - t0), "\n")
