## Model fitting and inference for the multidimensional linear model (MDLM)
##
## Power family for a nonnegative mean:  E(Y | z)^lambda = f(z)' theta
##   lambda = 2 : MDLM (the observer records the length of a linearly moving vector)
##   lambda = 1 : quadratic regression (the observer records the squared length)
## f(z) holds the distinct entries of the quadratic form z' Q z, z = (1, x, w).
## All functions take a numeric response y and a design matrix X = f(z).

library(data.table); library(magrittr)

## Gauss-Newton least squares for mu^lambda = X theta, keeping X theta > 0 at the data.
## For lambda in [1, 2] and y >= 0 the criterion is convex in theta (Proposition 3),
## so the stationary point reached here is the global minimizer; outside that range it is a local one.
## Convergence is declared only when the residual is orthogonal to the tangent plane
## (relative offset criterion of Bates and Watts), never because step halving stalled.
## int_cols: columns that act as intercepts (used only to build a valid start).
## strict = TRUE stops with an error when there is no convergence.
fit_pq <- function(y, X, lambda, start = NULL, int_cols = 1, maxit = 500, tol = 1e-8, strict = TRUE) {
  if (abs(lambda - 1) < 1e-12) {             # quadratic regression: mu = X theta is defined for either sign,
                                             # so it is fitted by ordinary least squares without the positivity constraint
    theta <- qr.coef(qr(X), y)
    eta <- drop(X %*% theta)
    return(list(theta = theta, eta = eta, mu = eta, rss = sum((y - eta)^2),
                lambda = 1, X = X, y = y, converged = TRUE, iter = 0L, offset = 0))
  }
  y_orig <- y; sc <- mean(abs(y)); y <- y / sc  # work on y / mean(y): keeps y^lambda moderate for large lambda
  if (!is.null(start)) start <- start / sc^lambda
  ok_start <- function(th) { e <- drop(X %*% th); all(is.finite(e)) && all(e > 0) }
  if (is.null(start)) start <- qr.coef(qr(X), y^lambda)
  start[is.na(start)] <- 0
  if (!ok_start(start)) {                    # flat start: every fitted value equals mean(y)
    start <- rep(0, ncol(X)); start[int_cols] <- mean(y)^lambda
  }
  theta <- start
  eta <- drop(X %*% theta); mu <- eta^(1 / lambda); rss <- sum((y - mu)^2)
  conv <- FALSE; it <- 0L; offset <- NA_real_
  for (it in seq_len(maxit)) {
    J <- X * (mu / (lambda * eta))           # d mu / d theta
    qj <- qr(J); r <- y - mu
    step <- qr.coef(qj, r); step[is.na(step)] <- 0
    offset <- sqrt(sum(qr.fitted(qj, r)^2) / max(sum(r^2), 1e-300))   # cosine of residual and tangent plane
    if (offset < tol || sum(r^2) <= 1e-24 * sum(y^2)) { conv <- TRUE; break }   # second test: exact fit
    k <- 1; accepted <- FALSE
    while (k > 1e-10) {
      th1 <- theta + k * step; eta1 <- drop(X %*% th1)
      if (all(eta1 > 0)) {
        mu1 <- eta1^(1 / lambda); rss1 <- sum((y - mu1)^2)
        if (rss1 <= rss) { accepted <- TRUE; break }
      }
      k <- k / 2
    }
    if (!accepted) break                     # stalled (for example at the positivity boundary): not converged
    theta <- th1; eta <- eta1; mu <- mu1; rss <- rss1
  }
  if (!conv && strict) stop(sprintf("fit_pq did not converge (lambda = %.3g, relative offset = %.2g)", lambda, offset))
  list(theta = theta * sc^lambda, eta = eta * sc^lambda, mu = mu * sc, rss = rss * sc^2, lambda = lambda,
       X = X, y = y_orig, converged = conv, iter = it, offset = offset)
}

## Sandwich covariance of theta-hat (and lambda-hat when lambda_free = TRUE).
## Bread: observed Hessian of the least-squares criterion, including the residual times
## second-derivative term, so the covariance stays valid when the mean model is misspecified (White 1981).
## Meat: HC3 residuals, with leverages from the Gauss-Newton hat matrix (MacKinnon and White 1985).
vcov_pq <- function(fit, lambda_free = FALSE, type = "HC3") {
  X <- fit$X; mu <- fit$mu; eta <- fit$eta; lam <- fit$lambda
  r <- fit$y - mu
  lin <- abs(lam - 1) < 1e-12                                     # quadratic regression: mu = eta, linear in theta
  J <- if (lin) X else X * (mu / (lam * eta))                     # d mu / d theta
  H <- crossprod(J)
  if (!lin) H <- H - crossprod(X, X * (r * mu * (1 - lam) / (lam * eta)^2))
  if (lambda_free) {
    le <- log(eta)
    gl <- -mu * le / lam^2                                         # d mu / d lambda
    htl <- crossprod(J, gl) + crossprod(X, r * mu * (le + lam) / (lam^3 * eta))
    hll <- sum(gl^2) - sum(r * mu * le * (le + 2 * lam) / lam^4)
    J <- cbind(J, lambda = gl)
    H <- rbind(cbind(H, htl), c(htl, hll))
  }
  if (type == "HC3") r <- r / (1 - rowSums((J %*% chol2inv(chol(crossprod(J)))) * J))
  d <- 1 / sqrt(abs(diag(H)))                                     # equilibrate: theta and lambda differ in scale
  Hi <- solve(H * outer(d, d)) * outer(d, d)
  V <- Hi %*% crossprod(J * r) %*% Hi
  V <- (V + t(V)) / 2
  dimnames(V) <- list(colnames(J), colnames(J))
  V
}

## Profile least squares over lambda (Gaussian working likelihood), searched on the log scale,
## then the joint sandwich of (theta, lambda) at the profile optimum.
fit_lambda <- function(y, X, interval = c(0.25, 64), int_cols = 1) {
  o <- optimize(function(ll) fit_pq(y, X, exp(ll), int_cols = int_cols, strict = FALSE)$rss, log(interval), tol = 1e-4)
  fit <- fit_pq(y, X, exp(o$minimum), int_cols = int_cols)     # stops if the fit at lambda-hat did not converge
  fit$V_joint <- vcov_pq(fit, lambda_free = TRUE)
  fit$V <- fit$V_joint[seq_len(ncol(X)), seq_len(ncol(X)), drop = FALSE]
  fit$at_boundary <- min(abs(o$minimum - log(interval))) < 1e-3
  fit
}

## Fieller-type confidence set for a ratio  tau = -(a' theta) / (b' theta):
## an interval ("bounded"), the complement of one ("two rays"), a half-line ("ray", only when A = 0),
## the whole line, or the empty set (only in the degenerate case b' theta = 0 with zero variance).
## For a nadir of mu^lambda = t0 + t1 x + t2 x^2:  a = (0, 1, 0), b = (0, 0, 2).
## The set is {t : (a'theta + t b'theta)^2 <= c Var(a'theta + t b'theta)} = {t : A t^2 + B t + C <= 0}.
fieller <- function(theta, V, a, b, level = 0.95) {
  cc <- qchisq(level, 1)
  na <- sum(a * theta); nb <- sum(b * theta)
  Vaa <- drop(crossprod(a, V %*% a)); Vab <- drop(crossprod(a, V %*% b)); Vbb <- drop(crossprod(b, V %*% b))
  A <- nb^2 - cc * Vbb; B <- 2 * (na * nb - cc * Vab); C <- na^2 - cc * Vaa
  disc <- B^2 - 4 * A * C
  if (abs(A) <= 1e-10 * max(nb^2, cc * Vbb)) {   # A = 0: the inequality is linear, B t + C <= 0
    if (B > 0) { type <- "ray"; lo <- -Inf; hi <- -C / B }
    else if (B < 0) { type <- "ray"; lo <- -C / B; hi <- Inf }
    else if (C <= 0) { type <- "whole line"; lo <- -Inf; hi <- Inf }
    else { type <- "empty"; lo <- NA_real_; hi <- NA_real_ }
  } else if (A > 0) {
    r <- (-B + c(-1, 1) * sqrt(max(disc, 0))) / (2 * A)
    type <- "bounded"; lo <- min(r); hi <- max(r)
  } else if (disc > 0) {                     # (-Inf, lo] U [hi, Inf)
    r <- sort((-B + c(-1, 1) * sqrt(disc)) / (2 * A))
    type <- "two rays"; lo <- r[1]; hi <- r[2]
  } else {
    type <- "whole line"; lo <- -Inf; hi <- Inf
  }
  g <- -a / nb + (na / nb^2) * b             # gradient of tau for the delta method
  list(est = -na / nb, se = sqrt(drop(crossprod(g, V %*% g))), type = type,
       lo = lo, hi = hi, A = A, B = B, C = C, grad = g)
}
fieller_covers <- function(f, t0) f$A * t0^2 + f$B * t0 + f$C <= 0

## Contrast vectors for the nadir of the exposure column named xname, at covariate values w.
## Design columns must be named; the quadratic term is named paste0(xname, "^2") and products
## with covariates paste0(xname, ":", w).
nadir_vectors <- function(X, xname, w = NULL) {
  a <- setNames(rep(0, ncol(X)), colnames(X)); b <- a
  a[xname] <- 1
  if (!is.null(w)) for (v in names(w)) a[paste0(xname, ":", v)] <- w[[v]]
  b[paste0(xname, "^2")] <- 2
  list(a = a, b = b)
}

## Shape summaries of a one-exposure profile mu^lambda = d + 2 b x + a x^2 (theta = (d, 2b, a)):
## vertex tau, floor (or peak) height h = mu(tau), its link-scale value h^lambda, arm parameter a
## (the squared speed when lambda = 2). When h^lambda < 0 (imaginary floor) mu(tau) does not exist and floor is NA,
## except for lambda = 1, where mu = eta is defined for either sign.
shape_pq <- function(theta, lambda) {
  d <- theta[1]; b <- theta[2] / 2; a <- theta[3]
  tau <- -b / a; floor_q <- d - b^2 / a
  fl <- if (abs(lambda - 1) < 1e-12) floor_q else if (floor_q >= 0) floor_q^(1 / lambda) else NA_real_
  c(tau = unname(tau), floor = unname(fl),
    floor_link = unname(floor_q), a = unname(a))
}

## GAM benchmark: nadir (or peak) by grid search over newdata$x;
## interval from B draws of the Bayesian posterior of the coefficients (Vp).
## The same draws are used for every element of newdata_list, so differences are joint.
nadir_gam <- function(g, newdata_list, B = 1000, peak = FALSE) {
  pick <- if (peak) which.max else which.min
  b <- coef(g); bs <- mgcv::rmvn(B, b, g$Vp)
  lapply(newdata_list, function(nd) {
    Xp <- predict(g, nd, type = "lpmatrix")
    grid <- nd$x
    list(est = grid[pick(Xp %*% b)], draws = grid[apply(Xp %*% t(bs), 2, pick)])
  })
}

## Heteroskedasticity-robust score (LM) test for a cubic departure (Wooldridge 1990), used as a check of
## symmetry about the nadir: mu^lambda = theta' f(x) + gamma x^3, tested at gamma = 0 from the symmetric fit alone
## (lambda among the nuisance parameters if fit came from fit_lambda). It is a lack-of-fit test in the cubic
## direction: with an unbalanced design a symmetric curve outside the family can also make it reject.
asym_test <- function(fit, x) {
  d <- if (abs(fit$lambda - 1) < 1e-12) 1 else fit$mu / (fit$lambda * fit$eta)   # d mu / d eta
  J <- fit$X * d
  if (!is.null(fit$V_joint)) J <- cbind(J, -fit$mu * log(fit$eta) / fit$lambda^2)
  g <- x^3 * d
  gt <- g - J %*% qr.coef(qr(J), g)          # part of the departure not absorbed by the model
  r <- fit$y - fit$mu
  stat <- sum(gt * r)^2 / sum((gt * r)^2)
  c(stat = stat, p = pchisq(stat, 1, lower.tail = FALSE))
}

## Delta-method interval for a smooth scalar function of a parameter vector (central differences).
delta_fun <- function(fun, par, V, level = 0.95) {
  g <- sapply(seq_along(par), function(j) {
    e <- replace(numeric(length(par)), j, 1e-6 * max(1, abs(par[j])))
    unname(fun(par + e) - fun(par - e)) / (2 * e[j])
  })
  est <- unname(fun(par)); se <- sqrt(drop(crossprod(g, V %*% g))); z <- qnorm(1 - (1 - level) / 2)
  c(est = est, se = se, lo = est - z * se, hi = est + z * se)
}
