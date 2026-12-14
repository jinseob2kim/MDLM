## Curves and binned means for the figures of the lecture deck (slide/MDLM_lecture_20261213.qmd)
## Run from the project root: Rscript slide/make_slide_data.R  ->  slide/slide_data.rds
## Numbers quoted in the deck come from results/paper_objects.rds (R/analysis.R); this file only adds what the figures draw.
source("R/functions.R"); source("R/global.R")
library(mgcv)

## 1. Which way the nadir moves (Theorem 2): population fits under x ~ N(1, 1), approximated by a large noise-free sample
set.seed(20261213)
xp <- rnorm(2e5, 1, 1); Xp <- cbind("(Intercept)" = 1, x = xp, "x^2" = xp^2)
truth <- list(linear = function(x) sqrt(1 + 2 * x^2), quadratic = function(x) 1 + 0.5 * x^2)
xs <- seq(-2.5, 3.5, length.out = 301); Xg <- cbind(1, xs, xs^2)
dir_list <- lapply(names(truth), function(k) {
  y <- truth[[k]](xp); fq <- fit_pq(y, Xp, 1); fm <- fit_pq(y, Xp, 2, x = xp)
  list(nadir = data.table(truth = k, method = c("QR", "MDLM"),
                          nadir = c(-fq$theta[[2]] / (2 * fq$theta[[3]]), -fm$theta[[2]] / (2 * fm$theta[[3]]))),
       curve = data.table(truth = k, x = xs, true = truth[[k]](xs), QR = drop(Xg %*% fq$theta),
                          MDLM = sqrt(pmax(drop(Xg %*% fm$theta), 0))))
})
dir_nadir <- rbindlist(lapply(dir_list, `[[`, "nadir")); dir_curve <- rbindlist(lapply(dir_list, `[[`, "curve"))
ok <- function(x, k) length(x) == k && !anyNA(x) && all(x)   # checks the number of rows too, so a missing row fails
stopifnot(ok(dir_nadir[truth == "linear" & method == "QR", nadir] < 0, 1),                    # too steep: away from the data
          ok(dir_nadir[truth == "quadratic" & method == "MDLM", nadir > 0 & nadir < 1], 1),    # too flat: towards the data, not past the mean
          ok(abs(dir_nadir[truth == "linear" & method == "MDLM", nadir]) < 0.01, 1),
          ok(abs(dir_nadir[truth == "quadratic" & method == "QR", nadir]) < 0.01, 1))

## 2. One sample with straight arms and most of the data on the right arm (the opening example)
set.seed(1)
nt <- 4000; xt <- rnorm(nt, 1, 1); yt <- rgamma(nt, shape = 4, scale = sqrt(1 + 2 * xt^2) / 4)   # gamma, coefficient of variation 0.5
Xt <- cbind("(Intercept)" = 1, x = xt, "x^2" = xt^2); nvt <- nadir_vectors(Xt, "x")
ftq <- fit_pq(yt, Xt, 1); ftm <- fit_pq(yt, Xt, 2, x = xt); ftl <- fit_lambda(yt, Xt, x = xt)
pq <- fieller(ftq$theta, vcov_pq(ftq), nvt$a, nvt$b); pm <- fieller(ftm$theta, vcov_pq(ftm), nvt$a, nvt$b)
pl <- fieller(ftl$theta, ftl$V, nvt$a, nvt$b)
xg2 <- seq(quantile(xt, 0.005), quantile(xt, 0.995), length.out = 301); Xg2 <- cbind(1, xg2, xg2^2)
teaser <- list(
  points = data.table(x = xt, y = yt),
  curve = data.table(x = xg2, true = sqrt(1 + 2 * xg2^2), QR = drop(Xg2 %*% ftq$theta), MDLM = drop(Xg2 %*% ftm$theta)^(1 / 2),
                     "MDLM-lambda" = drop(Xg2 %*% ftl$theta)^(1 / ftl$lambda)),
  nadir = data.table(method = c("QR", "MDLM", "MDLM-lambda"), est = c(pq$est, pm$est, pl$est),
                     lo = c(pq$lo, pm$lo, pl$est - qnorm(.975) * pl$se), hi = c(pq$hi, pm$hi, pl$est + qnorm(.975) * pl$se),
                     type = c(pq$type, pm$type, "bounded")),
  lambda = ftl$lambda)
stopifnot(ok(teaser$nadir$type == "bounded", 3))

## 3. SUPPORT: curves and binned means for three exposures (the fits of R/analysis.R, Section 3)
sup_v <- c("meanbp", "temp", "hrt")
sup_list <- lapply(sup_v, function(v) {
  dd <- out[!is.na(get(v)), .(y = loglos, xr = get(v))]
  m <- median(dd$xr); sx <- sd(dd$xr); x <- (dd$xr - m) / sx
  X <- cbind("(Intercept)" = 1, x = x, "x^2" = x^2)
  fq <- fit_pq(dd$y, X, 1); fm <- fit_pq(dd$y, X, 2, x = x); fl <- fit_lambda(dd$y, X, x = x)
  g <- gam(y ~ s(x, k = 10, bs = "cr"), data = data.frame(y = dd$y, x = x), method = "REML")
  xg <- seq(quantile(x, 0.01), quantile(x, 0.99), length.out = 300); Xg <- cbind(1, xg, xg^2)
  curve <- data.table(variable = v, xr = m + sx * xg, QR = drop(Xg %*% fq$theta), MDLM = drop(Xg %*% fm$theta)^(1 / 2),
                      "MDLM-lambda" = drop(Xg %*% fl$theta)^(1 / fl$lambda), GAM = predict(g, data.frame(x = xg)))
  bins <- dd[xr >= quantile(xr, 0.01) & xr <= quantile(xr, 0.99)][
    , bin := cut(xr, unique(quantile(xr, seq(0, 1, length.out = 26))), include.lowest = TRUE)][
    , .(xr = mean(xr), y = mean(y), nb = .N), by = bin][, variable := v][, bin := NULL]
  list(curve = curve, bins = bins)
})
sup_curve <- melt(rbindlist(lapply(sup_list, `[[`, "curve")), id.vars = c("variable", "xr"), variable.name = "method",
                  value.name = "mu", variable.factor = FALSE)
sup_bins <- rbindlist(lapply(sup_list, `[[`, "bins"))

## 4. SLID: wage profiles by sex (the fits of R/analysis.R, Section 4)
sl <- out.slid[!is.na(age) & !is.na(wages)]
xs_ <- (sl$age - 40) / 10; ys_ <- sl$wages; male <- as.numeric(sl$sex == "Male")
Xs <- cbind(F = 1 - male, M = male, "x:F" = xs_ * (1 - male), "x:M" = xs_ * male, "x^2:F" = xs_^2 * (1 - male), "x^2:M" = xs_^2 * male)
sq <- fit_pq(ys_, Xs, 1, int_cols = 1:2); slm <- fit_lambda(ys_, Xs, int_cols = 1:2, x = xs_, groups = male)
slid_curve <- rbindlist(lapply(c("Female", "Male"), function(k) {
  r <- range(sl$age[sl$sex == k]); a <- seq(r[1], r[2], length.out = 300); x0 <- (a - 40) / 10; isM <- as.numeric(k == "Male")
  Xg <- cbind(1 - isM, isM, x0 * (1 - isM), x0 * isM, x0^2 * (1 - isM), x0^2 * isM)
  data.table(sex = k, age = a, QR = drop(Xg %*% sq$theta), "MDLM-lambda" = pmax(drop(Xg %*% slm$theta), 0)^(1 / slm$lambda))
}))
slid_means <- sl[, .(wages = mean(wages), nb = .N), by = .(sex, age)]

saveRDS(list(dir_nadir = dir_nadir, dir_curve = dir_curve, dir_x = xp[1:20000], teaser = teaser,
             sup_curve = sup_curve, sup_bins = sup_bins, slid_curve = slid_curve, slid_means = slid_means, slid_lambda = slm$lambda),
        "slide/slide_data.rds")
print(dir_nadir); print(teaser$nadir); print(teaser$lambda)
