# Exact rank likelihood of the latent normal rank-sum model, by quadrature, and the
# exact Bayes factors and posterior of delta under a Cauchy(0, r) prior.
# Base R only. Written from dev/interface.md ("Validation (Bayesian)", "The model"),
# without the module's code.
#
# Model: a case has latent z ~ N(delta / 2, 1), a control z ~ N(-delta / 2, 1).
# The observed values are an increasing function of z; tied values form a tie group,
# whose latent values are unordered among themselves but lie above every latent value
# of the next lower group and below every value of the next higher group.
# L(delta) = P(latent values follow the observed weak order | delta).
#
# Recursion over the tie groups T_1 < ... < T_K on the group maximum:
#   H_1(z) = d/dz prod_{i in T_1} F_i(z)
#   H_k(z) = int_{a < z} H_{k-1}(a) d/dz prod_{i in T_k} (F_i(z) - F_i(a)) da
#   L      = int H_K(z) dz.
# A group of size 1 gives the tie-free step H_k(z) = f(z) int_{-Inf}^{z} H_{k-1}(a) da.
# Everything is on the log scale; the tie-free step is done on a rescaled linear scale.
# Integration rule in z and in a: trapezoid with the first Euler-Maclaurin end
# correction, -h^2 / 12 (g'(end) - g'(start)), with g' from second-order differences,
# so the rule is O(h^4).

bxLse <- function(v) {
  mx <- max(v)
  if (!is.finite(mx)) return(mx)
  mx + log(sum(exp(v - mx)))
}

# Tie groups in increasing order of the observed values: cases m_k and controls n_k.
bxGroups <- function(marker, isCase) {
  v <- sort(unique(marker))
  list(m = tabulate(match(marker[isCase], v), length(v)),
       n = tabulate(match(marker[!isCase], v), length(v)))
}

# Groups from a label string in increasing order, for hand cases: "x" a case, "o" a
# control, and parentheses around a tie group, e.g. "o(xo)x".
bxGroupsFromString <- function(s) {
  ch <- strsplit(gsub(" ", "", s), "")[[1]]
  m <- integer(0); n <- integer(0); inGroup <- FALSE
  for (c in ch) {
    if (c == "(") { inGroup <- TRUE; m <- c(m, 0L); n <- c(n, 0L); next }
    if (c == ")") { inGroup <- FALSE; next }
    if (!inGroup) { m <- c(m, 0L); n <- c(n, 0L) }
    k <- length(m)
    if (c == "x") m[k] <- m[k] + 1L else if (c == "o") n[k] <- n[k] + 1L else stop("bad label ", c)
  }
  list(m = m, n = n)
}

# Cumulative integral from the left end of the grid, O(h^4).
bxCumInt <- function(G, h) {
  nG <- length(G)
  dG <- numeric(nG)
  dG[1] <- (-3 * G[1] + 4 * G[2] - G[3]) / (2 * h)
  dG[nG] <- (3 * G[nG] - 4 * G[nG - 1] + G[nG - 2]) / (2 * h)
  dG[2:(nG - 1)] <- (G[3:nG] - G[1:(nG - 2)]) / (2 * h)
  out <- c(0, cumsum((G[-1] + G[-nG]) * h / 2)) - h^2 / 12 * (dG - dG[1])
  pmax(out, 0)
}

# log(F(z_j) - F(z_i)) for z_j in cols (matrix rows) and a = z_i in 1:(j1 - 1) (matrix
# columns), keeping relative precision: lower-tail logs when both points lie below the
# mean, upper-tail logs when both lie above it, the plain difference when they straddle
# it. -Inf where a >= z. The grid is increasing, so each case is a rectangle.
bxLogDiffF <- function(z, mu, cols, nr, lF, lFb, pF) {
  nc <- length(cols)
  out <- matrix(-Inf, nc, nr)
  rows <- seq_len(nr)
  cLow <- cols[z[cols] <= mu]; cHigh <- cols[z[cols] > mu]
  rHigh <- rows[z[rows] >= mu]; rLow <- rows[z[rows] < mu]
  iLow <- seq_along(cLow); iHigh <- length(cLow) + seq_along(cHigh)
  if (length(cLow))
    out[iLow, ] <- lF[cLow] + log1p(-exp(pmin(matrix(lF[rows], length(cLow), nr, byrow = TRUE) - lF[cLow], 0)))
  if (length(cHigh) && length(rHigh))
    out[iHigh, rHigh] <- matrix(lFb[rHigh], length(cHigh), length(rHigh), byrow = TRUE) +
      log1p(-exp(pmin(lFb[cHigh] - matrix(lFb[rHigh], length(cHigh), length(rHigh), byrow = TRUE), 0)))
  if (length(cHigh) && length(rLow))
    out[iHigh, rLow] <- log(pF[cHigh] - matrix(pF[rLow], length(cHigh), length(rLow), byrow = TRUE))
  # a >= z: no mass (the formulas above give log(0) or NaN there)
  out[outer(cols, rows, "<=")] <- -Inf
  out
}

# log L(delta) for tie groups g (list of m and n), grid spacing h, half-width pad.
# blockEntries bounds the size of the matrices of one block of grid points z.
bxLogLik1 <- function(delta, g, h = 0.004, pad = 8, blockEntries = 4e6, cacheEntries = 8e7) {
  m <- g$m; n <- g$n; K <- length(m)
  z <- seq(-abs(delta) / 2 - pad, abs(delta) / 2 + pad, by = h)
  ng <- length(z)
  mu1 <- delta / 2; mu0 <- -delta / 2
  lf1 <- dnorm(z, mu1, 1, log = TRUE); lf0 <- dnorm(z, mu0, 1, log = TRUE)
  lF1 <- pnorm(z, mu1, 1, log.p = TRUE); lF0 <- pnorm(z, mu0, 1, log.p = TRUE)
  lFb1 <- pnorm(z, mu1, 1, lower.tail = FALSE, log.p = TRUE)
  lFb0 <- pnorm(z, mu0, 1, lower.tail = FALSE, log.p = TRUE)
  pF1 <- pnorm(z, mu1, 1); pF0 <- pnorm(z, mu0, 1)
  # A term of the analytic derivative, on the log scale: log(count) + log f(z) plus the
  # powers of the other factors; a power with exponent 0 is left out of the sum, and a
  # term whose count is 0 is dropped (returned as NULL).
  term <- function(cnt, lf, p1, x1, p0, x0) {
    if (cnt == 0) return(NULL)
    out <- lf + log(cnt)
    if (p1 > 0) out <- out + p1 * x1
    if (p0 > 0) out <- out + p0 * x0
    out
  }
  lae <- function(a, b) {               # log(exp(a) + exp(b)), either may be NULL
    if (is.null(a)) return(b)
    if (is.null(b)) return(a)
    mx <- pmax(a, b)
    r <- mx + log1p(exp(pmin(a, b) - mx))
    r[!is.finite(mx)] <- -Inf
    r
  }
  # group 1: H_1 = d/dz F1^m1 F0^n1
  lH <- lae(term(m[1], lf1, m[1] - 1, lF1, n[1], lF0), term(n[1], lf0, m[1], lF1, n[1] - 1, lF0))
  if (K == 1) stop("one tie group: the likelihood is constant")
  lsc <- max(lH); G <- exp(lH - lsc)   # state: G (linear, max 1) times exp(lsc)
  # blocks of grid points z; the log differences are kept across groups when they fit
  bw <- max(1L, floor(blockEntries / ng))
  starts <- seq(4L, ng, by = bw)
  blocks <- lapply(starts, function(j0) j0:min(ng, j0 + bw - 1L))
  nTie <- sum(m[-1] + n[-1] > 1)
  useCache <- nTie > 1 && (ng^2 / 2 + bw * ng) * (any(m[-1] > 0) + any(n[-1] > 0)) <= cacheEntries
  cache <- vector("list", length(blocks))
  for (k in 2:K) {
    mk <- m[k]; nk <- n[k]
    if (mk + nk == 1) {
      C <- bxCumInt(G, h)
      G <- (if (mk == 1) exp(lf1) else exp(lf0)) * C
      s <- max(G); G <- G / s; lsc <- lsc + log(s)
      next
    }
    lHprev <- log(G) + lsc
    lHnew <- rep(-Inf, ng)
    # H_{k-1} is exactly 0 left of a0 (it underflowed when it was rescaled), so those
    # points add nothing and are skipped; this does not change the result.
    a0 <- which(G > 0)[1]
    for (b in seq_along(blocks)) {
      cols <- blocks[[b]]; nr <- max(cols) - 1L
      if (nr < a0) next
      if (useCache && !is.null(cache[[b]])) {
        L1 <- cache[[b]]$L1; L0 <- cache[[b]]$L0
      } else {
        L1 <- if (any(m[-1] > 0)) bxLogDiffF(z, mu1, cols, nr, lF1, lFb1, pF1) else NULL
        L0 <- if (any(n[-1] > 0)) bxLogDiffF(z, mu0, cols, nr, lF0, lFb0, pF0) else NULL
        if (useCache) cache[[b]] <- list(L1 = L1, L0 = L0)
      }
      keepC <- cols > a0
      if (!any(keepC)) next
      ar <- a0:nr
      if (a0 > 1L || !all(keepC)) {
        if (!is.null(L1)) L1 <- L1[keepC, ar, drop = FALSE]
        if (!is.null(L0)) L0 <- L0[keepC, ar, drop = FALSE]
      }
      cols <- cols[keepC]; nc <- length(cols)
      base <- matrix(lHprev[ar], nc, length(ar), byrow = TRUE)
      T1 <- if (mk > 0) {
        t1 <- base + (log(mk) + lf1[cols])
        if (mk > 1) t1 <- t1 + (mk - 1) * L1
        if (nk > 0) t1 <- t1 + nk * L0
        t1
      } else NULL
      T0 <- if (nk > 0) {
        t0 <- base + (log(nk) + lf0[cols])
        if (mk > 0) t0 <- t0 + mk * L1
        if (nk > 1) t0 <- t0 + (nk - 1) * L0
        t0
      } else NULL
      Tt <- if (is.null(T1)) T0 else if (is.null(T0)) T1 else {
        mx <- pmax(T1, T0)
        r <- mx + log1p(exp(pmin(T1, T0) - mx)); r[!is.finite(mx)] <- -Inf; r
      }
      Tt[is.nan(Tt)] <- -Inf
      # the largest log term of each grid point z ("row max"), put back after the sum
      cm <- Tt[cbind(seq_len(nc), max.col(Tt, ties.method = "first"))]
      ok <- is.finite(cm)
      E <- exp(Tt - ifelse(ok, cm, 0))
      E[!ok, ] <- 0
      # weights in a: h inside, h / 2 at the first point; g(a = z) = 0 for a group of
      # size >= 2; end correction at a = z: + h (4 g(z - h) - g(z - 2h)) / 24
      # (column index of a in E is a - a0 + 1; the half weight applies only at a = 1)
      e1 <- E[cbind(seq_len(nc), cols - a0)]
      e2 <- ifelse(cols - a0 - 1L >= 1L, E[cbind(seq_len(nc), pmax(cols - a0 - 1L, 1L))], 0)
      S <- rowSums(E) - (if (a0 == 1L) E[, 1] / 2 else 0) + (4 * e1 - e2) / 24
      lHnew[cols] <- ifelse(ok & S > 0, cm + log(h * pmax(S, 0)), -Inf)
    }
    lsc <- max(lHnew); G <- exp(lHnew - lsc)
  }
  # L = int H_K dz with the same end-corrected rule
  lsc + log(bxCumInt(G, h)[ng])
}

bxLogLik <- function(deltas, g, ...) vapply(deltas, bxLogLik1, numeric(1), g = g, ...)

# Exact values that the recursion must reproduce.
bxLogL0 <- function(g) sum(lfactorial(g$m + g$n)) - lfactorial(sum(g$m) + sum(g$n))
bxLogLinf <- function(g) sum(lfactorial(g$m)) - lfactorial(sum(g$m)) + sum(lfactorial(g$n)) - lfactorial(sum(g$n))
# separation: no case strictly below a control ("up"), or no control strictly below a case ("down")
bxSeparation <- function(g) {
  hasM <- which(g$m > 0); hasN <- which(g$n > 0)
  c(up = min(hasM) >= max(hasN), down = min(hasN) >= max(hasM))
}

# ---------------------------------------------------------------- log L(delta) as a function
# log L(delta) is smooth (L is log-concave in delta, by Prekopa's theorem, since the order
# region is convex and the latent mean is linear in delta). It is evaluated at the
# Chebyshev points of the second kind on pieces of the delta range and interpolated by
# the barycentric formula. A piece is accepted when its last three Chebyshev coefficients
# are below tol; else the number of points is doubled (the points nest) and then the
# piece is halved. The error of the interpolant is also measured directly at test points
# (see bxExact).

bxChebPts <- function(a, b, n) {
  x <- (a + b) / 2 + (b - a) / 2 * cos(pi * (0:(n - 1)) / (n - 1))
  x[1] <- b; x[n] <- a                      # exact end points, no rounding outside [a, b]
  x
}
bxChebCoef <- function(f) {               # coefficients from values at bxChebPts
  n <- length(f); N1 <- n - 1
  w <- rep(1, n); w[c(1, n)] <- 1 / 2
  k <- 0:N1
  cc <- vapply(k, function(kk) sum(w * f * cos(pi * kk * (0:N1) / N1)), numeric(1)) * 2 / N1
  cc[c(1, n)] <- cc[c(1, n)] / 2
  cc
}
bxBary <- function(x, xs, fs) {
  n <- length(xs)
  w <- (-1)^(0:(n - 1)); w[c(1, n)] <- w[c(1, n)] / 2
  D <- outer(x, xs, "-")
  hit <- D == 0
  D[hit] <- 1
  out <- drop((1 / D) %*% (w * fs)) / drop((1 / D) %*% w)
  if (any(hit)) { i <- which(hit, arr.ind = TRUE); out[i[, 1]] <- fs[i[, 2]] }
  out
}

bxFitPieces <- function(fun, breaks, n0 = 13, nMax = 49, tol = 1e-9, minWidth = 0.05) {
  todo <- lapply(seq_len(length(breaks) - 1), function(i) breaks[i + c(0, 1)])
  pieces <- list(); nEval <- 0
  while (length(todo)) {
    ab <- todo[[1]]; todo <- todo[-1]
    n <- n0; xs <- bxChebPts(ab[1], ab[2], n); fs <- fun(xs); nEval <- nEval + n
    repeat {
      cc <- bxChebCoef(fs)
      if (max(abs(tail(cc, 3))) < tol) break
      if (2 * n - 1 <= nMax) {
        n2 <- 2 * n - 1; xs2 <- bxChebPts(ab[1], ab[2], n2)
        f2 <- numeric(n2); f2[seq(1, n2, by = 2)] <- fs
        new <- seq(2, n2, by = 2); f2[new] <- fun(xs2[new]); nEval <- nEval + length(new)
        n <- n2; xs <- xs2; fs <- f2
      } else break
    }
    if (max(abs(tail(cc, 3))) >= tol && diff(ab) > minWidth) {
      mid <- mean(ab); todo <- c(list(c(ab[1], mid), c(mid, ab[2])), todo); next
    }
    pieces[[length(pieces) + 1]] <- list(a = ab[1], b = ab[2], xs = xs, fs = fs, tail = max(abs(tail(cc, 3))))
  }
  ord <- order(vapply(pieces, `[[`, numeric(1), "a"))
  list(pieces = pieces[ord], nEval = nEval)
}

bxEvalPieces <- function(fit, x) {
  lo <- fit$pieces[[1]]$a; hi <- fit$pieces[[length(fit$pieces)]]$b
  if (any(x < lo - 1e-9 * (1 + abs(lo)) | x > hi + 1e-9 * (1 + abs(hi)))) stop("outside the fitted range")
  x <- pmin(pmax(x, lo), hi)
  out <- rep(NA_real_, length(x))
  for (p in fit$pieces) {
    i <- which(x >= p$a & x <= p$b & is.na(out))
    if (length(i)) out[i] <- bxBary(x[i], p$xs, p$fs)
  }
  out
}

# ---------------------------------------------------------------- grid spacing
# The spec's grid (spacing 0.004, half-width 8) is used when it is fine enough. The error
# of the tie-free step is O(h^4) per step but adds up over the steps: in log L(0) it is
# about 8e-8 at N = 20, 4e-4 at N = 100 and 0.105 at N = 300 (tie-free, h = 0.004), and
# it falls by 16 when h is halved. A tie step over a large group is far more accurate,
# because its integrand in a vanishes to high order at a = z. So the spacing is set by
# the number of groups K: 0.004 up to K = 120, 0.002 up to 200, 0.001 above. The coarse
# spacing only places the delta range and the search for the data sets.
bxDefaultH <- function(g) { K <- length(g$m); if (K <= 120) 0.004 else if (K <= 200) 0.002 else 0.001 }
bxCoarseH <- function(g) { K <- length(g$m); if (K <= 50) 0.02 else if (K <= 150) 0.01 else 0.004 }

# ---------------------------------------------------------------- range of delta
# Coarse log L (bxCoarseH) only to place the range; every number reported comes from the
# fine grid. On a side with separation the range ends at delta* where
# m n Phi(-delta* / sqrt(2)) = 1e-12, and L is replaced by L(Inf) beyond it (the
# integral of the Cauchy density there is closed form). On a side without separation it
# ends where log L is at least 40 below its largest value on that side of 0 (at 0 or at
# the mode), which is further out than the spec's 1e-15 of the maximum (34.5) and also
# covers the posterior restricted to that side; beyond it L keeps falling
# (log-concavity), so the mass left out is at most L(end) times the Cauchy tail mass,
# which is reported as a bound.
bxRange <- function(g, drop = 40) {
  sep <- bxSeparation(g)
  m <- sum(g$m); n <- sum(g$n)
  coarse <- function(d) bxLogLik(d, g, h = bxCoarseH(g), pad = 7)
  dStar <- -sqrt(2) * qnorm(1e-12 / (as.double(m) * n))
  mode <- if (sep[["up"]]) Inf else if (sep[["down"]]) -Inf else
    optimize(coarse, c(-15, 15), maximum = TRUE, tol = 1e-4)$maximum
  # each end lies at least `drop` below the largest log L on its side of 0 (log L(0) or
  # the mode), so the restricted posteriors under H+ and H- are covered as well
  walk <- function(from, dir) {
    top <- coarse(from)
    x <- from + dir * 0.25; step <- 0.25
    while (coarse(x) > top - drop) { step <- step * 1.5; x <- x + dir * step }
    x
  }
  hi <- if (sep[["up"]]) dStar else walk(max(mode, 0), +1)
  lo <- if (sep[["down"]]) -dStar else walk(min(mode, 0), -1)
  list(lo = lo, hi = hi, mode = mode, sep = sep, dStar = dStar)
}

# ---------------------------------------------------------------- integrals over delta
bxCauchy <- function(d, r) r / (pi * (r^2 + d^2))

# integrate with rel.tol 1e-12. A roundoff message with a small error estimate means the
# precision is reached; otherwise the piece is split in 16 and done again, and an error
# there stops the run.
bxInt <- function(f, a, b) {
  r <- integrate(f, a, b, rel.tol = 1e-12, abs.tol = 0, subdivisions = 1000L, stop.on.error = FALSE)
  if (r$message == "OK" || (is.finite(r$value) && r$abs.error <= 1e-8 * abs(r$value))) return(r$value)
  x <- seq(a, b, length.out = 17)
  sum(vapply(1:16, function(i) integrate(f, x[i], x[i + 1], rel.tol = 1e-10, abs.tol = 0, subdivisions = 2000L)$value, numeric(1)))
}

# Subintervals for integrate: piece ends, 0, the mode, +-r 2^j near 0 (the Cauchy peak
# at small r) and a uniform grid of spacing at most 0.05 (and at most range / 100).
bxSubBreaks <- function(fit, rg, r) {
  lo <- rg$lo; hi <- rg$hi
  sp <- min(0.05, (hi - lo) / 100)
  near0 <- r * 2^(-3:20); near0 <- near0[near0 < 0.1]
  b <- c(lo, hi, 0, vapply(fit$pieces, `[[`, numeric(1), "a"), seq(lo, hi, by = sp), near0, -near0)
  if (is.finite(rg$mode)) b <- c(b, rg$mode)
  b <- sort(unique(b[b >= lo & b <= hi]))
  b[c(TRUE, diff(b) > 1e-12)]
}

# One posterior: masses (log) of the subintervals of [lo, hi] under width r, plus the
# tails. u(delta) = log L(delta) - log L(0).
bxMasses <- function(fit, rg, r, l0, lInf) {
  b <- bxSubBreaks(fit, rg, r)
  ub <- bxEvalPieces(fit, b) - l0
  shift <- max(ub)
  f <- function(d) exp(bxEvalPieces(fit, d) - l0 - shift) * bxCauchy(d, r)
  lm <- vapply(seq_len(length(b) - 1), function(i) {
    v <- bxInt(f, b[i], b[i + 1])
    log(v) + shift
  }, numeric(1))
  # tails beyond the range
  tailHi <- if (rg$sep[["up"]]) lInf - l0 + pcauchy(rg$hi, 0, r, lower.tail = FALSE, log.p = TRUE) else -Inf
  tailLo <- if (rg$sep[["down"]]) lInf - l0 + pcauchy(rg$lo, 0, r, log.p = TRUE) else -Inf
  boundHi <- if (!rg$sep[["up"]]) ub[length(ub)] + pcauchy(rg$hi, 0, r, lower.tail = FALSE, log.p = TRUE) else -Inf
  boundLo <- if (!rg$sep[["down"]]) ub[1] + pcauchy(rg$lo, 0, r, log.p = TRUE) else -Inf
  list(b = b, lm = lm, shift = shift, f = f, r = r, tailHi = tailHi, tailLo = tailLo,
       boundHi = boundHi, boundLo = boundLo, l0 = l0, lInf = lInf, rg = rg, fit = fit)
}

# log of the posterior mass (times the normalising constant) of [a, z], within the range.
bxLogBetween <- function(M, a, z) {
  b <- M$b
  if (z <= a) return(-Inf)
  part <- function(x, y) {
    if (y <= x) return(-Inf)
    v <- bxInt(M$f, x, y)
    if (v <= 0) -Inf else log(v) + M$shift
  }
  i <- findInterval(a, b, rightmost.closed = TRUE); j <- findInterval(z, b, rightmost.closed = TRUE)
  if (i == j) return(part(a, z))
  bxLse(c(part(a, b[i + 1]), if (j > i + 1) M$lm[(i + 1):(j - 1)], part(b[j], z)))
}

# log mass of (-Inf, t] ("lower") or (t, Inf) ("upper"), tails included.
bxLogMass <- function(M, t, side = c("lower", "upper")) {
  side <- match.arg(side)
  lo <- M$rg$lo; hi <- M$rg$hi; cInf <- M$lInf - M$l0
  if (side == "lower") {
    if (t <= lo) return(if (M$rg$sep[["down"]]) cInf + pcauchy(t, 0, M$r, log.p = TRUE) else -Inf)
    if (t > hi) {
      ex <- if (M$rg$sep[["up"]]) cInf + log(pcauchy(t, 0, M$r) - pcauchy(hi, 0, M$r)) else -Inf
      return(bxLse(c(M$tailLo, M$lm, ex)))
    }
    bxLse(c(M$tailLo, bxLogBetween(M, lo, t)))
  } else {
    if (t >= hi) return(if (M$rg$sep[["up"]]) cInf + pcauchy(t, 0, M$r, lower.tail = FALSE, log.p = TRUE) else -Inf)
    if (t < lo) {
      ex <- if (M$rg$sep[["down"]]) cInf + log(pcauchy(lo, 0, M$r) - pcauchy(t, 0, M$r)) else -Inf
      return(bxLse(c(ex, M$lm, M$tailHi)))
    }
    bxLse(c(bxLogBetween(M, t, hi), M$tailHi))
  }
}

# log BF10 = log int L c / L(0); BF+0 = 2 int_{delta > 0}; BF-0 = 2 int_{delta < 0}.
# Each side is integrated on its own (0 is a subinterval end), never as 1 minus the other.
bxLogBF <- function(M) {
  lZ <- bxLse(c(M$tailLo, M$lm, M$tailHi))
  lPos <- bxLogMass(M, 0, "upper"); lNeg <- bxLogMass(M, 0, "lower")
  c(logBF10 = lZ, logBFplus0 = log(2) + lPos, logBFmin0 = log(2) + lNeg,
    logPpos = lPos - lZ, logPneg = lNeg - lZ,
    logTailBound = max(M$boundLo - lNeg, M$boundHi - lPos))   # relative to each side's own mass
}

# The log mass on the side of alpha (below t if alpha < 1/2, above t otherwise) under
# "two" (H1), "plus" (H+, delta > 0) or "minus" (H-, delta < 0), tails included.
bxLogSide <- function(M, t, alpha, hyp) {
  low <- alpha < 0.5
  if (hyp == "plus" && t <= 0) return(if (low) -Inf else bxLogMass(M, 0, "upper"))
  if (hyp == "minus" && t >= 0) return(if (low) bxLogMass(M, 0, "lower") else -Inf)
  if (hyp == "plus" && low) return(if (t <= M$rg$hi) bxLogBetween(M, 0, t) else
    bxLse(c(bxLogBetween(M, 0, M$rg$hi), M$lInf - M$l0 + log(pcauchy(t, 0, M$r) - pcauchy(M$rg$hi, 0, M$r)))))
  if (hyp == "minus" && !low) return(if (t >= M$rg$lo) bxLogBetween(M, t, 0) else
    bxLse(c(bxLogBetween(M, M$rg$lo, 0), M$lInf - M$l0 + log(pcauchy(M$rg$lo, 0, M$r) - pcauchy(t, 0, M$r)))))
  bxLogMass(M, t, if (low) "lower" else "upper")
}

bxLogZ <- function(lbf, hyp) switch(hyp, two = lbf[["logBF10"]], plus = lbf[["logBFplus0"]] - log(2),
                                    minus = lbf[["logBFmin0"]] - log(2))

# Quantile of delta at level alpha. Levels below 1/2 solve the lower mass, levels above
# 1/2 the upper mass, on the log scale, so a tail keeps its relative precision.
bxQuantile <- function(M, alpha, hyp = c("two", "plus", "minus"), lbf = bxLogBF(M)) {
  hyp <- match.arg(hyp)
  lZ <- bxLogZ(lbf, hyp)
  low <- alpha < 0.5
  target <- if (low) log(alpha) + lZ else log1p(-alpha) + lZ
  g <- function(t) bxLogSide(M, t, alpha, hyp) - target   # increasing in t if low, else decreasing
  lo <- M$rg$lo; hi <- M$rg$hi
  if (hyp == "plus") lo <- 0
  if (hyp == "minus") hi <- 0
  cInf <- M$lInf - M$l0
  # beyond the range on a separated side: closed form in the Cauchy tail
  if (!low && hi == M$rg$hi && M$rg$sep[["up"]] && g(hi) >= 0)
    return(qcauchy(target - cInf, 0, M$r, lower.tail = FALSE, log.p = TRUE))
  if (low && lo == M$rg$lo && M$rg$sep[["down"]] && g(lo) >= 0)
    return(qcauchy(target - cInf, 0, M$r, log.p = TRUE))
  b <- sort(unique(c(lo, M$b[M$b > lo & M$b < hi], hi)))
  # walk the subinterval ends inwards from the tail of alpha until g changes sign
  nb <- length(b)
  if (low) {
    prev <- g(b[1]); if (prev >= 0) stop("quantile not bracketed")
    for (k in 2:nb) { v <- g(b[k]); if (v >= 0) break; prev <- v }
    if (v < 0) stop("quantile not bracketed")
    uniroot(g, b[c(k - 1, k)], f.lower = prev, f.upper = v, tol = 1e-13)$root
  } else {
    prev <- g(b[nb]); if (prev >= 0) stop("quantile not bracketed")
    for (k in (nb - 1):1) { v <- g(b[k]); if (v >= 0) break; prev <- v }
    if (v < 0) stop("quantile not bracketed")
    uniroot(g, b[c(k, k + 1)], f.lower = v, f.upper = prev, tol = 1e-13)$root
  }
}

# Posterior CDF (two-sided, or within H+ / H-) at t, from the side that keeps precision.
bxCdf <- function(M, t, hyp = "two", lbf = bxLogBF(M)) {
  lZ <- bxLogZ(lbf, hyp)
  lower <- bxLogSide(M, t, 0.25, hyp) - lZ
  if (lower < log(0.5)) return(exp(lower))
  -expm1(bxLogSide(M, t, 0.75, hyp) - lZ)
}

bxDensity <- function(M, t, lZ) {
  inR <- t >= M$rg$lo & t <= M$rg$hi
  lu <- ifelse(inR, bxEvalPieces(M$fit, pmin(pmax(t, M$rg$lo), M$rg$hi)) - M$l0, M$lInf - M$l0)
  exp(lu + log(bxCauchy(t, M$r)) - lZ)
}

# ---------------------------------------------------------------- one marker
bxAlphas <- c(0.0005, 0.025, 0.05, 0.25, 0.5, 0.75, 0.95, 0.975, 0.9995)

# A variant of a fit on another z grid, at the same Chebyshev points. With nDelta = NULL
# every point is evaluated again; otherwise the difference to the base fit is evaluated
# at nDelta Chebyshev points over the range and interpolated (for tied data, where one
# evaluation on the halved grid takes seconds).
bxVariantFit <- function(fit, rg, funVar, nDelta = NULL) {
  if (is.null(nDelta)) {
    for (i in seq_along(fit$pieces)) fit$pieces[[i]]$fs <- funVar(fit$pieces[[i]]$xs)
    return(fit)
  }
  xd <- bxChebPts(rg$lo, rg$hi, nDelta)
  dd <- funVar(xd) - bxEvalPieces(fit, xd)
  for (i in seq_along(fit$pieces)) fit$pieces[[i]]$fs <- fit$pieces[[i]]$fs + bxBary(fit$pieces[[i]]$xs, xd, dd)
  fit$delta <- list(x = xd, d = dd)
  fit
}

bxSummary <- function(fit, rg, r, lInf, alphas, quantiles = TRUE) {
  l0 <- bxEvalPieces(fit, 0)
  M <- bxMasses(fit, rg, r, l0, lInf)
  lbf <- bxLogBF(M)
  out <- list(M = M, lbf = lbf, l0 = l0)
  if (quantiles) {
    out$q <- sapply(c("two", "plus", "minus"), function(hyp)
      vapply(alphas, function(a) bxQuantile(M, a, hyp, lbf), numeric(1)))
    rownames(out$q) <- alphas
  }
  out
}

# Exact reference for one marker (tie groups g) at prior width r0. Returns the numbers
# and the checks. widths: other prior widths for the Bayes factors only.
bxExact <- function(g, r0 = 0.707, alphas = bxAlphas, widths = numeric(0), h = bxDefaultH(g), pad = 8,
                    conv = TRUE, nDelta = if (any(g$m + g$n > 1)) 5 else 9, verbose = TRUE) {
  t0 <- proc.time()[["elapsed"]]
  rg <- bxRange(g)
  fun <- function(d) bxLogLik(d, g, h = h, pad = pad)
  br <- c(rg$lo, 0, rg$hi)
  if (is.finite(rg$mode) && rg$mode > rg$lo + 0.05 && rg$mode < rg$hi - 0.05 && abs(rg$mode) > 0.05) br <- c(br, rg$mode)
  fit <- bxFitPieces(fun, sort(br))
  lInf <- bxLogLinf(g)
  base <- bxSummary(fit, rg, r0, lInf, alphas)
  lZ <- sapply(c("two", "plus", "minus"), function(hyp) bxLogZ(base$lbf, hyp))
  dens <- sapply(c("two", "plus", "minus"), function(hyp) bxDensity(base$M, base$q[, hyp], lZ[[hyp]]))
  # interpolation error, measured directly at the two-sided median and 95% limits and
  # at the middle of each piece
  tp <- c(base$q[c("0.025", "0.5", "0.975"), "two"], vapply(fit$pieces, function(p) (p$a + p$b) / 2, numeric(1)))
  tp <- tp[tp > rg$lo & tp < rg$hi]
  interpErr <- max(abs(fun(tp) - bxEvalPieces(fit, tp)))
  checks <- c(logL0 = base$l0 - bxLogL0(g),
              logLinf = if (rg$sep[["up"]]) bxEvalPieces(fit, rg$hi) - lInf else if (rg$sep[["down"]]) bxEvalPieces(fit, rg$lo) - lInf else NA,
              interp = interpErr, chebTail = max(vapply(fit$pieces, `[[`, numeric(1), "tail")),
              tailBound = exp(base$lbf[["logTailBound"]]))
  # robustness widths
  wbf <- if (length(widths)) t(vapply(widths, function(r) {
    s <- bxSummary(fit, rg, r, lInf, alphas, quantiles = FALSE); s$lbf[1:3]
  }, numeric(3))) else NULL
  if (!is.null(wbf)) rownames(wbf) <- format(widths, digits = 15)
  # grid convergence: wider interval and halved spacing
  convOut <- NULL
  if (conv) {
    convOut <- lapply(list(pad = list(h = h, pad = pad + 2), h = list(h = h / 2, pad = pad)), function(v) {
      fv <- bxVariantFit(fit, rg, function(d) bxLogLik(d, g, h = v$h, pad = v$pad), nDelta)
      sv <- bxSummary(fv, rg, r0, lInf, alphas, quantiles = FALSE)
      dCdf <- sapply(c("two", "plus", "minus"), function(hyp)
        vapply(seq_along(alphas), function(i) bxCdf(sv$M, base$q[i, hyp], hyp, sv$lbf) - alphas[i], numeric(1)))
      list(dLogBF = sv$lbf[1:3] - base$lbf[1:3], dCdf = dCdf,
           dLogL = max(abs(c(fv$pieces[[1]]$fs - fit$pieces[[1]]$fs, sv$l0 - base$l0))),
           dLogL0 = sv$l0 - base$l0)
    })
  }
  quadErr <- if (conv) abs(convOut$pad$dLogBF) + abs(convOut$h$dLogBF) + interpErr + checks[["tailBound"]] else NULL
  quadErrCdf <- if (conv) apply(abs(convOut$pad$dCdf) + abs(convOut$h$dCdf), 2, max) else NULL
  el <- proc.time()[["elapsed"]] - t0
  if (verbose) cat(sprintf("  exact: range [%.3f, %.3f], %d pieces, %d evaluations, log BF10 %.6f, %.1f s\n",
                           rg$lo, rg$hi, length(fit$pieces), fit$nEval, base$lbf[["logBF10"]], el))
  list(g = g, rg = rg, fit = fit, h = h, lbf = base$lbf, q = base$q, dens = dens, alphas = alphas, r0 = r0,
       checks = checks, widths = wbf, conv = convOut, quadErr = quadErr, quadErrCdf = quadErrCdf,
       M = base$M, seconds = el, nEval = fit$nEval)
}

# Quick log BF10 for the search that builds the data sets: one Chebyshev piece of 25
# points on the coarse grid, over a range from the normal approximation. Not reported.
bxQuickLogBF <- function(g, r = 0.707) {
  sep <- bxSeparation(g)
  m <- sum(g$m); n <- sum(g$n)
  # half-count AUC from the groups
  below <- cumsum(g$n) - g$n
  A <- sum(g$m * (below + g$n / 2)) / (as.double(m) * n)
  sd0 <- sqrt(1 / m + 1 / n) * 1.3
  dh <- sqrt(2) * qnorm(min(max(A, 1e-3), 1 - 1e-3))
  lo <- min(0, dh) - 9 * sd0; hi <- max(0, dh) + 9 * sd0
  dStar <- -sqrt(2) * qnorm(1e-12 / (as.double(m) * n))
  if (sep[["up"]]) hi <- dStar
  if (sep[["down"]]) lo <- -dStar
  xs <- bxChebPts(lo, hi, 25)
  fs <- bxLogLik(xs, g, h = bxCoarseH(g), pad = 7)
  l0 <- bxLogLik1(0, g, h = bxCoarseH(g), pad = 7)
  fit <- list(pieces = list(list(a = lo, b = hi, xs = xs, fs = fs)))
  rg <- list(lo = lo, hi = hi, mode = NA, sep = sep)
  M <- bxMasses(fit, rg, r, l0, bxLogLinf(g))
  bxLogBF(M)[["logBF10"]]
}

# ---------------------------------------------------------------- cross-check for ties
# A second, independent route for tied data: L(tied) = prod_k m_k! n_k! times the sum
# of the tie-free L over the distinct label orders within each group. The sum over the
# orders of a group is a lattice recursion: P(i, j) = f0 C[P(i - 1, j)] + f1 C[P(i, j - 1)],
# with i controls and j cases of the group placed, C the cumulative integral. It uses
# only the tie-free step, not the tie kernel, and costs sum_k (m_k + 1)(n_k + 1) steps.
# Richardson extrapolation over h and h / 2 removes the O(h^4) term.
bxLogLikLattice1 <- function(delta, g, h = 0.004, pad = 8) {
  z <- seq(-abs(delta) / 2 - pad, abs(delta) / 2 + pad, by = h)
  f1 <- dnorm(z, delta / 2, 1); f0 <- dnorm(z, -delta / 2, 1)
  G <- NULL; lsc <- 0
  for (k in seq_along(g$m)) {
    mk <- g$m[k]; nk <- g$n[k]
    C0 <- if (is.null(G)) rep(1, length(z)) else NULL       # first group: nothing below
    P <- matrix(list(), nk + 1, mk + 1); if (!is.null(G)) P[[1, 1]] <- G
    for (d in 1:(mk + nk)) {
      idx <- which(outer(0:nk, 0:mk, "+") == d, arr.ind = TRUE)
      for (r in seq_len(nrow(idx))) {
        i <- idx[r, 1] - 1; j <- idx[r, 2] - 1; v <- 0
        # P(0, 0) is the previous group's state; NULL before the first group (C = 1)
        cum <- function(Q) if (is.null(Q)) C0 else bxCumInt(Q, h)
        if (i > 0) v <- v + f0 * cum(P[[i, j + 1]])
        if (j > 0) v <- v + f1 * cum(P[[i + 1, j]])
        P[[i + 1, j + 1]] <- v
      }
      s <- max(vapply(seq_len(nrow(idx)), function(r) max(P[[idx[r, 1], idx[r, 2]]]), numeric(1)))
      for (r in seq_len(nrow(idx))) P[[idx[r, 1], idx[r, 2]]] <- P[[idx[r, 1], idx[r, 2]]] / s
      lsc <- lsc + log(s)
    }
    G <- P[[nk + 1, mk + 1]]; lsc <- lsc + lfactorial(mk) + lfactorial(nk)
  }
  lsc + log(bxCumInt(G, h)[length(z)])
}
bxLogLikLattice <- function(delta, g) {
  N <- sum(g$m) + sum(g$n); h <- if (N <= 120) 0.004 else if (N <= 200) 0.002 else 0.001
  a <- bxLogLikLattice1(delta, g, h); b <- bxLogLikLattice1(delta, g, h / 2)
  (16 * b - a) / 15
}
