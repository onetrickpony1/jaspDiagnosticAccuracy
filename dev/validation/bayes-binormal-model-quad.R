# Exact posterior of the binormal model with unequal variances (dev/interface.md, "Assumption checks (opt-in)",
# "Quadrature reference"), by quadrature on the probability scale of the pooled latent mixture. Base R only, written
# from the spec without the module's code. Sourced by dev/validation/bayes-binormal-model.R.
#
# Model: a control has latent z ~ N(-mu / 2, 1), a case z ~ N(mu / 2, sigma^2), mu = delta kappa,
# kappa = sqrt((1 + sigma^2) / 2). Priors: delta ~ Cauchy(0, r), vartheta = sigma^2 / (1 + sigma^2) ~ Beta(1, 1).
# L(delta, vartheta) = P(latent values follow the observed weak order). b = 1 / sigma.
#
# Inner integral. With G(z) = pi1 Phi((z - mu / 2) / sigma) + pi0 Phi(z + mu / 2), pi1 = m / N, and u = G(z), the class
# densities in u are r1(u) = f1(z) / g(z) and r0(u) = f0(z) / g(z). Over the tie groups T_1 < ... < T_K (cases m_k,
# controls n_k), on the group maximum:
#   H_1(u) = d/du [F1(u)^m1 F0(u)^n1]
#   H_k(u) = int_{a < u} H_(k-1)(a) d/du [(F1(u) - F1(a))^mk (F0(u) - F0(a))^nk] da
#   L      = int_0^1 H_K(u) du,
# where F_c(u) is the class CDF at z(u). A group of one person gives H_k(u) = r(u) int_0^u H_(k-1). z_j by vectorised
# bisection (60 steps, from the bracket of the two class quantiles, between which the mixture quantile lies); H
# rescaled at every step. Two grids:
# - "s" (the reference since 2026-12-03, build decision 11): u = Phi(s), s_j equally spaced on [-S, S] (S = 10, so
#   the cut mass is 2 Phi(-10) = 1.5e-23), du = phi(s) ds. The grid is graded towards both ends of u, where the class
#   density ratios change over a tiny range of u when sigma != 1. The cumulative integral of a one-person step is the
#   trapezoid rule in s with Gregory's end correction -h^2 / 12 (f'(s_j) - f'(s_0)) (f' by second-order differences;
#   fourth order, clamped at 0 where the correction exceeds a value near 0); the tie step is the trapezoid rule in s,
#   whose kernel vanishes to high order at a = u. Measured: fourth-order convergence in K without ties (the change
#   falls 16-fold per doubling), and changes below 1e-9 from K = 2,000 to 4,000 with ties.
# - "u" (the first build): u_j = j / K, j = 0..K, with the end nodes at 1e-300 and 1 - 1e-16; trapezoid rule. It
#   converges only at about first order where sigma < 1 (the class density ratios change sharply near u = 0 and 1),
#   so 64 x 64 nodes at K = 4,000 moved the CDF by up to 7.8e-4 against 96 x 96 at K = 8,000. Kept for the class swap
#   row and as a cross-check.
#
# Outer integral: Gauss-Legendre on (0, 1) in v = Cauchy CDF of delta and in vartheta (uniform under Beta(1, 1)), so
# the posterior is proportional to L on the unit square. The marginal posterior densities of vartheta and of v at the
# nodes give the marginal CDFs by the Legendre interpolant through the nodes, integrated exactly (the same
# polynomial the Gauss-Legendre rule integrates).

bqLse <- function(x) {
  mx <- max(x)
  if (!is.finite(mx)) return(mx)
  mx + log(sum(exp(x - mx)))
}

# Gauss-Legendre nodes and weights on (0, 1) (Golub-Welsch).
bqGaussLegendre <- function(n) {
  k <- seq_len(n - 1)
  beta <- k / sqrt(4 * k^2 - 1)
  J <- matrix(0, n, n)
  J[cbind(k, k + 1)] <- beta
  J[cbind(k + 1, k)] <- beta
  e <- eigen(J, symmetric = TRUE)
  x <- e$values
  w <- 2 * e$vectors[1, ]^2
  o <- order(x)
  list(x = (x[o] + 1) / 2, w = w[o] / 2)
}

# Tie groups in increasing order of the observed values.
bqGroups <- function(cases, controls) {
  v <- sort(unique(c(cases, controls)))
  list(m = tabulate(match(cases, v), length(v)), n = tabulate(match(controls, v), length(v)))
}

# The mixture quantiles z(u) on the grid, by bisection between the class quantiles. The comparison is made on the
# lower tail below u = 1/2 and on the upper tail above it.
# ub is the upper tail 1 - u, given separately on the s grid so that it keeps its precision near u = 1.
bqNodes <- function(u, mu, sigma, pi1, steps = 60L, ub = 1 - u) {
  pi0 <- 1 - pi1
  upperSide <- u > 0.5
  q1 <- ifelse(upperSide, mu / 2 + sigma * stats::qnorm(ub, lower.tail = FALSE), mu / 2 + sigma * stats::qnorm(u))
  q0 <- ifelse(upperSide, -mu / 2 + stats::qnorm(ub, lower.tail = FALSE), -mu / 2 + stats::qnorm(u))
  lo <- pmin(q0, q1)
  hi <- pmax(q0, q1)
  target <- ifelse(upperSide, ub, u)
  for (s in seq_len(steps)) {
    mid <- (lo + hi) / 2
    lower <- pi1 * stats::pnorm((mid - mu / 2) / sigma) + pi0 * stats::pnorm(mid + mu / 2)
    upper <- pi1 * stats::pnorm((mid - mu / 2) / sigma, lower.tail = FALSE) + pi0 * stats::pnorm(mid + mu / 2, lower.tail = FALSE)
    below <- ifelse(upperSide, upper > target, lower < target)
    lo <- ifelse(below, mid, lo)
    hi <- ifelse(below, hi, mid)
  }
  (lo + hi) / 2
}

# log of (F(u) - F(a)) for a class CDF given on both tails in logs (lF, lFbar), for the pairs (a index i, u index j):
# the difference from the side where both values are small.
bqLogDiff <- function(lFu, lFa, lBu, lBa) {
  # lower side: log F(u) + log1p(-exp(lF(a) - lF(u))); upper side: log Fbar(a) + log1p(-exp(lFbar(u) - lFbar(a)))
  low <- lFu + log1p(-exp(pmin(0, lFa - lFu)))
  up  <- lBa + log1p(-exp(pmin(0, lBu - lBa)))
  ifelse(lFu < log(0.5), low, up)
}

# log L(delta, vartheta) for the tie groups. K grid intervals. block: rows per block of the tie step. grid: "u" or
# "s" (see the header); S: the half-width of the s grid.
bqLogLik <- function(delta, vartheta, groups, K = 4000L, block = 256L, logTie = FALSE, grid = c("u", "s"), S = 10) {
  grid <- match.arg(grid)
  if (logTie && grid == "s") stop("the log-scale tie step is for the u grid only")
  m <- sum(groups$m)
  n <- sum(groups$n)
  N <- m + n
  pi1 <- m / N
  pi0 <- n / N
  sigma <- sqrt(vartheta / (1 - vartheta))
  kappa <- sqrt((1 + sigma^2) / 2)
  mu <- delta * kappa
  if (grid == "u") {
    u <- (0:K) / K
    u[1] <- 1e-300
    u[K + 1] <- 1 - 1e-16
    ub <- 1 - u
    h <- 1 / K
    dw <- rep(h, K + 1L)   # du per node
  } else {
    sNodes <- seq(-S, S, length.out = K + 1L)
    h <- 2 * S / K
    u <- stats::pnorm(sNodes)
    ub <- stats::pnorm(sNodes, lower.tail = FALSE)
    dw <- h * stats::dnorm(sNodes)
  }
  z <- bqNodes(u, mu, sigma, pi1, ub = ub)
  lf1 <- stats::dnorm(z, mu / 2, sigma, log = TRUE)
  lf0 <- stats::dnorm(z, -mu / 2, 1, log = TRUE)
  a1 <- log(pi1) + lf1
  a0 <- log(pi0) + lf0
  mx <- pmax(a1, a0)
  lg <- mx + log(exp(a1 - mx) + exp(a0 - mx))
  lr1 <- lf1 - lg
  lr0 <- lf0 - lg
  lF1 <- stats::pnorm((z - mu / 2) / sigma, log.p = TRUE)
  lB1 <- stats::pnorm((z - mu / 2) / sigma, lower.tail = FALSE, log.p = TRUE)
  lF0 <- stats::pnorm(z + mu / 2, log.p = TRUE)
  lB0 <- stats::pnorm(z + mu / 2, lower.tail = FALSE, log.p = TRUE)
  J <- K + 1L

  # Cumulative trapezoid rule; on the s grid with Gregory's end correction (header).
  cumTrap <- function(H) {
    G <- H * dw
    tr <- c(0, cumsum((G[-1] + G[-J]) / 2))
    if (grid == "u") return(tr)
    dG <- c((-3 * G[1] + 4 * G[2] - G[3]) / 2, (G[-(1:2)] - G[1:(J - 2)]) / 2, (3 * G[J] - 4 * G[J - 1] + G[J - 2]) / 2) / h
    pmax(tr - h / 12 * (dG - dG[1]), 0)
  }
  logS <- 0
  G <- length(groups$m)
  for (k in seq_len(G)) {
    mk <- groups$m[k]
    nk <- groups$n[k]
    if (k == 1L) {
      # d/du F1^m1 F0^n1, in logs.
      terms <- list()
      if (mk > 0) terms[[length(terms) + 1]] <- log(mk) + (mk - 1) * lF1 + nk * lF0 + lr1
      if (nk > 0) terms[[length(terms) + 1]] <- log(nk) + mk * lF1 + (nk - 1) * lF0 + lr0
      lH <- if (length(terms) == 1) terms[[1]] else pmax(terms[[1]], terms[[2]]) + log(exp(terms[[1]] - pmax(terms[[1]], terms[[2]])) + exp(terms[[2]] - pmax(terms[[1]], terms[[2]])))
      sc <- max(lH)
      H <- exp(lH - sc)
      logS <- logS + sc
      next
    }
    if (mk + nk == 1L) {
      # In logs, so that a class density ratio of exp(-10^6) far out does not turn every value into 0.
      lH <- log(cumTrap(H)) + (if (mk == 1L) lr1 else lr0)
      sc <- max(lH)
      if (!is.finite(sc)) return(-Inf)
      H <- exp(lH - sc)
      logS <- logS + sc
      next
    } else {
      # The ratios are scaled by their largest value (added back to the log scale factor), so they cannot all underflow.
      lrMax <- max(lr1, lr0)
      H <- if (logTie) bqTieStepLog(H, lF1, lB1, lF0, lB0, lr1 - lrMax, lr0 - lrMax, mk, nk, h, block)
           else bqTieStep(H, lF1, lB1, lF0, lB0, lr1 - lrMax, lr0 - lrMax, mk, nk, dw, block)
      logS <- logS + lrMax
    }
    sc <- max(H)
    if (!(is.finite(sc) && sc > 0)) return(-Inf)
    H <- H / sc
    logS <- logS + log(sc)
  }
  G <- H * dw
  total <- sum((G[-1] + G[-J]) / 2)
  log(total) + logS
}

# The tie step H_k(u_j) = sum_{i < j} w_i dw_i H(a_i) kernel(a_i, u_j), trapezoid weights w_i (1/2 at a = 0; at a = u the
# kernel is 0 for a group of two or more), dw_i = du at node i (h on the u grid, h phi(s_i) on the s grid), kernel = d/du [(F1(u) - F1(a))^mk (F0(u) - F0(a))^nk]
# = mk D1^(mk - 1) D0^nk r1(u) + nk D1^mk D0^(nk - 1) r0(u). On the linear scale, by row blocks, as a matrix-vector
# product. Every term has a positive power of a difference, and the differences are set to 0 for a >= u, so no
# mask is needed. Each difference D = F(u) - F(a) is taken from the lower tails when F(u) < 1/2 and as Fbar(a) - Fbar(u) from
# the upper tails otherwise, so it is never 1 minus a number near 1. The differences enter only through positive
# powers, and terms that underflow are below 1e-308 of the largest, so the linear scale loses nothing that matters.
bqTieStep <- function(H, lF1, lB1, lF0, lB0, lr1, lr0, mk, nk, dw, block) {
  J <- length(H)
  F1 <- exp(lF1); B1 <- exp(lB1); F0 <- exp(lF0); B0 <- exp(lB0)
  r1 <- exp(lr1); r0 <- exp(lr0)
  wH <- H * dw
  wH[1] <- wH[1] / 2
  out <- numeric(J)
  diffMat <- function(Fv, Bv, rows, cols) {
    low <- Fv[rows] < 0.5
    D <- matrix(0, length(rows), length(cols))
    if (any(low)) D[low, ] <- outer(Fv[rows[low]], Fv[cols], "-")
    if (any(!low)) D[!low, ] <- -outer(Bv[rows[!low]], Bv[cols], "-")
    D[D < 0] <- 0
    D
  }
  for (from in seq(2L, J, by = block)) {
    rows <- from:min(J, from + block - 1L)
    cols <- seq_len(max(rows) - 1L)
    Kmat <- 0
    if (mk > 0) D1 <- diffMat(F1, B1, rows, cols)
    if (nk > 0) D0 <- diffMat(F0, B0, rows, cols)
    if (mk > 0) Kmat <- Kmat + mk * (if (mk > 1) D1^(mk - 1) else 1) * (if (nk > 0) D0^nk else 1) * r1[rows]
    if (nk > 0) Kmat <- Kmat + nk * (if (mk > 0) D1^mk else 1) * (if (nk > 1) D0^(nk - 1) else 1) * r0[rows]
    out[rows] <- as.vector(Kmat %*% wH[cols])
  }
  out
}

# The same step on the log scale, pair by pair (slow; kept as a cross-check of bqTieStep).
bqTieStepLog <- function(H, lF1, lB1, lF0, lB0, lr1, lr0, mk, nk, h, block) {
  J <- length(H)
  Hnew <- numeric(J)
  lHprev <- log(H)
  for (from in seq(1L, J, by = block)) {
    rows <- from:min(J, from + block - 1L)
    cols <- seq_len(max(rows))
    ii <- rep(cols, times = length(rows))
    jj <- rep(rows, each = length(cols))
    keep <- ii < jj
    ii <- ii[keep]
    jj <- jj[keep]
    lt <- list()
    if (mk > 0) lD1 <- bqLogDiff(lF1[jj], lF1[ii], lB1[jj], lB1[ii])
    if (nk > 0) lD0 <- bqLogDiff(lF0[jj], lF0[ii], lB0[jj], lB0[ii])
    if (mk > 0) lt[[length(lt) + 1]] <- log(mk) + (mk - 1) * lD1 + (if (nk > 0) nk * lD0 else 0) + lr1[jj]
    if (nk > 0) lt[[length(lt) + 1]] <- log(nk) + (if (mk > 0) mk * lD1 else 0) + (nk - 1) * lD0 + lr0[jj]
    lk <- if (length(lt) == 1) lt[[1]] else {
      mxx <- pmax(lt[[1]], lt[[2]])
      mxx + log(exp(lt[[1]] - mxx) + exp(lt[[2]] - mxx))
    }
    wt <- ifelse(ii == 1L, 0.5, 1)
    val <- wt * exp(lHprev[ii] + lk)
    val[!is.finite(val)] <- 0
    if (length(val) > 0) {
      sums <- rowsum(val, jj, reorder = TRUE)
      Hnew[as.integer(rownames(sums))] <- h * sums[, 1]
    }
  }
  Hnew
}

# The 2-D grid of log L at Gauss-Legendre nodes in (v, vartheta). parallel: number of forked workers.
bqGridLogLik <- function(groups, r, nNodes = 64L, K = 4000L, cores = 1L, grid = "u") {
  gl <- bqGaussLegendre(nNodes)
  delta <- stats::qcauchy(gl$x, 0, r)
  pts <- expand.grid(i = seq_len(nNodes), j = seq_len(nNodes))
  f <- function(k) bqLogLik(delta[pts$i[k]], gl$x[pts$j[k]], groups, K = K, grid = grid)
  vals <- if (cores > 1L) unlist(parallel::mclapply(seq_len(nrow(pts)), f, mc.cores = cores)) else vapply(seq_len(nrow(pts)), f, 0)
  list(gl = gl, delta = delta, logL = matrix(vals, nNodes, nNodes))  # rows: v (delta), columns: vartheta
}

# Legendre interpolation of values at the Gauss-Legendre nodes on (0, 1), integrated from 0 to x.
bqLegendreCdf <- function(gl, dens) {
  n <- length(gl$x)
  t <- 2 * gl$x - 1
  P <- matrix(0, n, n)
  P[, 1] <- 1
  if (n > 1) P[, 2] <- t
  for (k in 2:(n - 1)) P[, k + 1] <- ((2 * k - 1) * t * P[, k] - (k - 1) * P[, k - 1]) / k
  # coefficients by the discrete orthogonality of the Gauss rule: c_k = (2k + 1)/2 sum w2 P_k f, w2 = 2 w
  coef <- vapply(0:(n - 1), function(k) (2 * k + 1) / 2 * sum(2 * gl$w * P[, k + 1] * dens), 0)
  function(x) {
    s <- 2 * x - 1
    vapply(s, function(ss) {
      # int_{-1}^{s} P_k = (P_{k+1}(s) - P_{k-1}(s)) / (2k + 1) for k >= 1; int P_0 = s + 1
      Pk <- numeric(n + 1)
      Pk[1] <- 1
      Pk[2] <- ss
      for (k in 2:n) Pk[k + 1] <- ((2 * k - 1) * ss * Pk[k] - (k - 1) * Pk[k - 1]) / k
      ints <- c(ss + 1, vapply(1:(n - 1), function(k) (Pk[k + 2] - Pk[k]) / (2 * k + 1), 0))
      sum(coef * ints) / 2
    }, 0)
  }
}

# Exact posterior summaries from a grid: the marginal CDFs of vartheta and v, and the quantiles of b and delta at the
# levels. b = 1 / sigma = sqrt((1 - vartheta) / vartheta), decreasing in vartheta; delta increasing in v.
bqPosterior <- function(grid, r, levels = c(0.025, 0.5, 0.975)) {
  gl <- grid$gl
  L <- exp(grid$logL - max(grid$logL))
  Z <- sum(outer(gl$w, gl$w) * L)
  densTheta <- colSums(gl$w * L) / Z   # marginal density of vartheta at its nodes
  densV <- as.vector(L %*% gl$w) / Z   # marginal density of v at its nodes
  cdfTheta <- bqLegendreCdf(gl, densTheta)
  cdfV <- bqLegendreCdf(gl, densV)
  inv <- function(cdf, p) stats::uniroot(function(x) cdf(x) - p, c(1e-12, 1 - 1e-12), tol = 1e-14)$root
  # P(b <= q) = P(vartheta >= 1 / (1 + q^2)) = 1 - cdfTheta(1 / (1 + q^2))
  bQ <- vapply(levels, function(p) { th <- inv(cdfTheta, 1 - p); sqrt((1 - th) / th) }, 0)
  dQ <- vapply(levels, function(p) stats::qcauchy(inv(cdfV, p), 0, r), 0)
  list(bQuantiles = bQ, deltaQuantiles = dQ, levels = levels,
       cdfB = function(q) 1 - cdfTheta(1 / (1 + q^2)), cdfDelta = function(q) cdfV(stats::pcauchy(q, 0, r)),
       logZ = log(Z) + max(grid$logL))
}
