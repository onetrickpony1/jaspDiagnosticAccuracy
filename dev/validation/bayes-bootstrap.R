# Bayesian bootstrap of the half-count AUC: exact posterior mean and variance, and
# independent checks. Base R only, written without the module's code.
#
# Cases x_1..x_m get weights p ~ Dirichlet(1, ..., 1), controls y_1..y_n get
# q ~ Dirichlet(1, ..., 1), independent. AUC = sum_ij p_i q_j K_ij with the kernel
# K_ij = 1 if x_i > y_j, 1/2 if x_i = y_j, 0 otherwise ("higher").
#
# Derivation. Dirichlet(1, ..., 1) of size m: E[p_i] = 1/m, E[p_i p_k] = (1 + [i = k]) / (m (m + 1)).
# So E[AUC] = (1 / (m n)) sum_ij K_ij = A, and
#   E[AUC^2] = sum_ijkl E[p_i p_k] E[q_j q_l] K_ij K_kl
#            = sum_ijkl (1 + [i = k])(1 + [j = l]) K_ij K_kl / (m (m + 1) n (n + 1))
#            = (U^2 + sum_i R_i^2 + sum_j C_j^2 + sum_ij K_ij^2) / (m (m + 1) n (n + 1)),
# with U = sum K = m n A, R_i = sum_j K_ij = n V10_i, C_j = sum_i K_ij = m V01_j.
# With s10 = mean((V10 - A)^2), s01 = mean((V01 - A)^2) and kappa = mean(K^2):
#   sum R_i^2 = n^2 m (s10 + A^2), sum C_j^2 = m^2 n (s01 + A^2), sum K^2 = m n kappa, so
#   E[AUC^2] = (m n A^2 + n (s10 + A^2) + m (s01 + A^2) + kappa) / ((m + 1)(n + 1)), and
#   Var = E[AUC^2] - A^2 = (n s10 + m s01 + kappa - A^2) / ((m + 1)(n + 1)),
# since (m + 1)(n + 1) = m n + m + n + 1. This is the formula of dev/interface.md.

bbKernel <- function(x, y) outer(x, y, ">") + 0.5 * outer(x, y, "==")

# The spec's closed form.
bbMoments <- function(x, y) {
  K <- bbKernel(x, y); m <- length(x); n <- length(y)
  A <- mean(K); V10 <- rowMeans(K); V01 <- colMeans(K)
  s10 <- mean((V10 - A)^2); s01 <- mean((V01 - A)^2); kappa <- mean(K^2)
  v <- (n * s10 + m * s01 + kappa - A^2) / ((m + 1) * (n + 1))
  c(mean = A, sd = sqrt(max(v, 0)), var = v)
}

# The four sums of E[AUC^2], before the algebra above.
bbMomentsSums <- function(x, y) {
  K <- bbKernel(x, y); m <- as.double(length(x)); n <- as.double(length(y))
  U <- sum(K)
  e2 <- (U^2 + sum(rowSums(K)^2) + sum(colSums(K)^2) + sum(K^2)) / (m * (m + 1) * n * (n + 1))
  A <- U / (m * n)
  c(mean = A, var = e2 - A^2)
}

# Brute force: the m x n x m x n sum of E[p_i p_k] E[q_j q_l] K_ij K_kl, in loops.
bbBrute <- function(x, y) {
  K <- bbKernel(x, y); m <- length(x); n <- length(y)
  e2 <- 0; e1 <- 0
  for (i in 1:m) for (j in 1:n) {
    e1 <- e1 + K[i, j] / (m * n)
    for (k in 1:m) for (l in 1:n)
      e2 <- e2 + (1 + (i == k)) / (m * (m + 1)) * (1 + (j == l)) / (n * (n + 1)) * K[i, j] * K[k, l]
  }
  c(mean = e1, var = e2 - e1^2)
}

# Monte Carlo: B draws of the weights, normalised from rgamma(shape = 1), in chunks.
bbDraws <- function(x, y, B, chunk = 1e5) {
  K <- bbKernel(x, y); m <- length(x); n <- length(y)
  out <- numeric(0)
  while (length(out) < B) {
    b <- min(chunk, B - length(out))
    P <- matrix(rgamma(b * m, shape = 1), b, m); P <- P / rowSums(P)
    Q <- matrix(rgamma(b * n, shape = 1), b, n); Q <- Q / rowSums(Q)
    out <- c(out, rowSums((P %*% K) * Q))
  }
  out
}

# Gates for the Monte Carlo check: mean within 4 SD / sqrt(B); SD within
# 4 SE, SE = SD sqrt((kurtosis - 1) / (4 B)) (delta method for the sample SD).
bbMcCheck <- function(draws, exact) {
  B <- length(draws); mu <- mean(draws); s <- sd(draws)
  kurt <- mean((draws - mu)^4) / mean((draws - mu)^2)^2
  seMean <- exact[["sd"]] / sqrt(B); seSd <- exact[["sd"]] * sqrt((kurt - 1) / (4 * B))
  c(mcMean = mu, mcSd = s, zMean = (mu - exact[["mean"]]) / seMean, zSd = (s - exact[["sd"]]) / seSd, kurtosis = kurt)
}
