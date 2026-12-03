# Beta posteriors at a fixed threshold, written without the module's code. Base R only.
#
# Counts TP, FN, TN, FP and a Beta(a, b) prior on each proportion:
#   se ~ Beta(TP + a, FN + b), fnr = 1 - se ~ Beta(FN + b, TP + a),
#   sp ~ Beta(TN + a, FP + b), fpr = 1 - sp ~ Beta(FP + b, TN + a), independent.
# Sensitivity and specificity: qbeta, and a second route by integrate of dbeta and uniroot.
# The other statistics have no closed form. Their posterior CDF is a one-dimensional
# integral over fpr, written through its inverse CDF, fpr = qbeta(u, FP + b, TN + a), so
# the integrand is bounded on (0, 1) even when a shape is below 1:
#   PPV <= t  iff  se <= c fpr,          c  = t (1 - pi) / (pi (1 - t))
#   NPV <= t  iff  fnr >= c' sp,         c' = (1 - pi)(1 - t) / (t pi)
#   LR+ <= t  iff  se <= t fpr
#   LR- <= t  iff  fnr <= t sp
#   J   <= t  iff  se <= t + fpr
# (from PPV = pi se / (pi se + (1 - pi) fpr), NPV = (1 - pi) sp / ((1 - pi) sp + pi fnr),
# LR+ = se / fpr, LR- = fnr / sp, J = se - fpr). With the sample prevalence,
# pi ~ Beta(nPositive + a, nNegative + b) and the CDF of PPV and NPV gets an outer
# integral over pi, again through its inverse CDF.

btShapes <- function(TP, FN, TN, FP, a, b)
  list(se = c(TP + a, FN + b), sp = c(TN + a, FP + b), prev = c(TP + FN + a, TN + FP + b))

btSeSpQuantiles <- function(sh, alphas) {
  rbind(se = qbeta(alphas, sh$se[1], sh$se[2]), sp = qbeta(alphas, sh$sp[1], sh$sp[2]))
}

# Second route for se and sp: CDF by integrate of dbeta, then uniroot.
btQuantileByIntegration <- function(s1, s2, alpha) {
  cdf <- function(t) {
    if (t <= 0) return(0); if (t >= 1) return(1)
    # integrate the tail on the side of t. Below 1/2, x = t y^(1 / s1): the density times
    # dx / dy is exp((s2 - 1) log(1 - t y^(1 / s1)) + s1 log t - lbeta - log s1), smooth in y
    # (the powers of y cancel). Above 1/2 the mirror, with w = 1 - t and x = 1 - w y^(1 / s2).
    lb <- lbeta(s1, s2)
    if (t < 0.5) {
      integrate(function(y) exp((s2 - 1) * log1p(-t * y^(1 / s1)) + s1 * log(t) - lb - log(s1)), 0, 1,
                rel.tol = 1e-12, abs.tol = 0, subdivisions = 1000L)$value
    } else {
      w <- 1 - t
      1 - integrate(function(y) exp((s1 - 1) * log1p(-w * y^(1 / s2)) + s2 * log(w) - lb - log(s2)), 0, 1,
                    rel.tol = 1e-12, abs.tol = 0, subdivisions = 1000L)$value
    }
  }
  uniroot(function(t) cdf(t) - alpha, c(0, 1), tol = 1e-14)$root
}

# Conditional probability of {statistic <= t} given fpr (and sp = 1 - fpr, kept apart
# as spU so that it is exact near 1), for prevalence pi.
btCond <- function(stat, t, fpr, sp, sh, pi) {
  se1 <- sh$se[1]; se2 <- sh$se[2]
  switch(stat,
    PPV = { if (t <= 0) return(0 * fpr); if (t >= 1) return(1 + 0 * fpr)
            cc <- t * (1 - pi) / (pi * (1 - t)); pbeta(pmin(1, cc * fpr), se1, se2) },
    NPV = { if (t <= 0) return(0 * fpr); if (t >= 1) return(1 + 0 * fpr)
            cc <- (1 - pi) * (1 - t) / (t * pi); pbeta(pmin(1, cc * sp), se2, se1, lower.tail = FALSE) },
    LRplus = { if (t <= 0) return(0 * fpr); pbeta(pmin(1, t * fpr), se1, se2) },
    LRminus = { if (t <= 0) return(0 * fpr); pbeta(pmin(1, t * sp), se2, se1) },
    J = pbeta(pmin(1, pmax(0, t + fpr)), se1, se2))
}

# Integral over (0, 1) of a bounded integrand: the sum over a fixed grid, logit-spaced
# (step 0.5 from -30 to 30), so a steep part never falls inside one wide piece; a piece
# that integrate cannot do is split in eight (where a roundoff message only means the
# precision is reached).
btGrid01 <- c(0, plogis(seq(-30, 30, by = 0.5)), 1)
btIntegrate01 <- function(f) {
  tot <- 0
  for (i in seq_len(length(btGrid01) - 1)) {
    a <- btGrid01[i]; b <- btGrid01[i + 1]
    v <- tryCatch(integrate(f, a, b, rel.tol = 1e-10, abs.tol = 1e-14, subdivisions = 500L)$value,
                  error = function(e) sum(vapply(seq(a, b, length.out = 9)[-9], function(x0) {
                    integrate(f, x0, x0 + (b - a) / 8, rel.tol = 1e-10, abs.tol = 1e-14, subdivisions = 2000L, stop.on.error = FALSE)$value
                  }, numeric(1))))
    tot <- tot + v
  }
  tot
}

# Gauss-Legendre nodes and weights on (0, 1) (Golub-Welsch).
btGaussLegendre <- function(n) {
  k <- 1:(n - 1); b <- k / sqrt(4 * k^2 - 1)
  J <- matrix(0, n, n); J[cbind(k, k + 1)] <- b; J[cbind(k + 1, k)] <- b
  e <- eigen(J, symmetric = TRUE)
  list(x = (e$values + 1) / 2, w = e$vectors[1, ]^2)
}
btGL <- btGaussLegendre(48)

# Posterior CDF of a statistic at t; pi a number (fixed prevalence) or "sample". With the
# sample prevalence the outer integral over v (pi = qbeta(v, ...)) is smooth and uses the
# 48-point Gauss-Legendre rule.
btCdf <- function(stat, t, sh, pi) {
  inner <- function(p) btIntegrate01(function(u) {
    fpr <- qbeta(u, sh$sp[2], sh$sp[1]); sp <- qbeta(u, sh$sp[1], sh$sp[2], lower.tail = FALSE)
    btCond(stat, t, fpr, sp, sh, p)
  })
  if (is.numeric(pi)) return(inner(pi))
  sum(btGL$w * vapply(qbeta(btGL$x, sh$prev[1], sh$prev[2]), inner, numeric(1)))
}

# Quantile by uniroot on a scale that keeps relative precision: logit for PPV and NPV,
# log for LR+ and LR-, atanh for J. start: a first guess (the draws' quantile).
btQuantile <- function(stat, alpha, sh, pi, start) {
  tr <- switch(stat, PPV = , NPV = list(f = plogis, g = qlogis), LRplus = , LRminus = list(f = exp, g = log),
               J = list(f = tanh, g = atanh))
  s0 <- tr$g(start)
  uniroot(function(s) btCdf(stat, tr$f(s), sh, pi) - alpha, s0 + c(-0.02, 0.02) * max(1, abs(s0)),
          tol = 1e-10, extendInt = "upX")$root -> sr
  tr$f(sr)
}

# Simulation from scratch: B draws. The error rates are drawn directly (fnr, fpr), so a
# rate near 0 keeps its relative precision; se and sp are 1 minus them.
btDraws <- function(sh, pi, B) {
  fnr <- rbeta(B, sh$se[2], sh$se[1]); se <- 1 - fnr
  fpr <- rbeta(B, sh$sp[2], sh$sp[1]); sp <- 1 - fpr
  p <- if (is.numeric(pi)) rep(pi, B) else rbeta(B, sh$prev[1], sh$prev[2])
  list(PPV = p * se / (p * se + (1 - p) * fpr), NPV = (1 - p) * sp / ((1 - p) * sp + p * fnr),
       LRplus = se / fpr, LRminus = fnr / sp, J = se - fpr)
}
