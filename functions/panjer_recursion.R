# Function for Panjer Recursion

# pmf of I_t given S_t, k = 0..kmax (Panjer recursion)
panjer_pmf <- function(Lambda, R, xi_c, xi_i, kmax) {
  mu <- R*Lambda
  if (mu == 0) return(c(1, rep(0, kmax)))
  r  <- mu / xi_i
  Lc <- log1p(xi_c); pc <- xi_c / (1 + xi_c)
  q  <- 1 / (1 + xi_i * Lc / xi_c)
  a  <- 1 - q; b <- (r - 1) * (1 - q)
  f  <- pc^(1:kmax) / ((1:kmax) * Lc)          # Log(pc) pmf
  g  <- numeric(kmax + 1); g[1] <- q^r
  for (k in 1:kmax) {
    j <- 1:k
    g[k + 1] <- sum((a + b * j / k) * f[j] * g[k - j + 1])
  }
  g
}


kmax_for <- function(Lambda, R, xi_c, xi_i, eps = 1e-10) {
  mu <- R * Lambda
  v  <- mu * (1 + xi_c + xi_i)
  kmax <- ceiling(mu + 12 * sqrt(v) + 20)        # starting guess
  repeat {
    pmf <- panjer_pmf(Lambda, R, xi_c, xi_i, kmax)
    nb  <- dnbinom(0:kmax, mu = mu, size = mu / (xi_c + xi_i))
    if (1 - sum(pmf) < eps && 1 - sum(nb) < eps) break
    kmax <- 2 * kmax
  }
  list(kmax = kmax, pmf = pmf, nb = nb)
}