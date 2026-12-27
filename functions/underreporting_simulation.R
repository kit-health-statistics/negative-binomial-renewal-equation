# Functions for the underreporting simulation studies
# Figures S1-S3 and S5-S7

# Total variation distance

total_variation_distance <- function(f, g) {
  0.5 * sum(abs(f - g))
}


# Component quantiles

component_quantile <- function(mu, xi, alpha, lower.tail = TRUE) {
  
  if (mu == 0) {
    return(0)
  }
  
  if (xi == 0) {
    return(qpois(alpha, lambda = mu, lower.tail = lower.tail))
  }
  
  qnbinom(
    alpha,
    size = mu / xi,
    prob = 1 / (1 + xi),
    lower.tail = lower.tail
  )
}


# Common evaluation range for two mixtures

get_eval_range <- function(mu_ref, mu_nb, xi_ref, xi_nb,
                           tol = 1e-10) {
  
  alpha <- tol / 2
  
  lo <- max(
    0,
    min(
      component_quantile(min(mu_ref), xi_ref, alpha),
      component_quantile(min(mu_nb), xi_nb, alpha)
    )
  )
  
  hi <- max(
    component_quantile(max(mu_ref), xi_ref, alpha, FALSE),
    component_quantile(max(mu_nb), xi_nb, alpha, FALSE)
  )
  
  stopifnot(is.finite(lo), is.finite(hi), hi >= lo)
  
  seq.int(lo, hi)
}

# Component probability mass function

component_pmf <- function(mu, x_vals, xi = 0) {
  
  lo <- min(x_vals)
  hi <- max(x_vals)
  
  # A distribution with mean zero has all its probability at zero
  if (mu == 0) {
    return(c(as.numeric(lo > 0), as.numeric(x_vals == 0), 0))
  }
  
  # Poisson distribution
  if (xi == 0) {
    
    probabilities <- dpois(x_vals, lambda = mu)
    
    lower_tail <- ppois(lo - 1, lambda = mu)
    upper_tail <- ppois(hi, lambda = mu, lower.tail = FALSE)
    
  } else {
    
    # Negative binomial distribution
    size <- mu / xi
    prob <- 1 / (1 + xi)
    
    probabilities <- dnbinom(x_vals, size = size, prob = prob)
    
    lower_tail <- pnbinom(lo - 1, size = size, prob = prob)
    upper_tail <- pnbinom(hi, size = size, prob = prob,
                          lower.tail = FALSE)
  }
  
  return(c(lower_tail, probabilities, upper_tail))
}

# Mixture probability mass function (sequential)

sequential_pmf <- function(means, x_vals, xi = NULL) {
  
  if (is.null(xi)) {
    xi <- 0
  }
  
  # Evaluate equal means only once
  unique_means <- unique(means)
  mean_id <- match(means, unique_means)
  
  # Weight each component by its relative frequency
  counts <- tabulate(mean_id, nbins = length(unique_means))
  weights <- counts / length(means)
  
  # Calculate mixture distribution
  mixture <- numeric(length(x_vals) + 2)
  
  for (j in seq_along(unique_means)) {
    
    probabilities <- component_pmf(unique_means[j], x_vals, xi)
    
    mixture <- mixture + weights[j] * probabilities
  }
  
  return(mixture)
}

# Calculate infectiousness across trajectories

infectivity_at <- function(mat, idx, w) {
  
  stopifnot(
    min(idx) > length(w),
    max(idx) <= nrow(mat)
  )
  
  ans <- matrix(0, nrow = length(idx), ncol = ncol(mat))
  
  for (d in seq_along(w)) {
    
    if (w[d] != 0) {
      ans <- ans + w[d] * mat[idx - d, , drop = FALSE]
    }
  }
  
  return(ans)
}

# Random draws from the NegBin-L distribution

rnegbin_L <- function(mu, xi) {
  
  ans <- numeric(length(mu))
  pos <- mu > 0
  
  if (any(pos)) {
    
    m <- mu[pos]
    
    if (xi == 0) {
      
      ans[pos] <- rpois(length(m), lambda = m)
      
    } else {
      
      ans[pos] <- rnbinom(
        length(m),
        mu = m,
        size = m / xi
      )
    }
  }
  
  return(ans)
}

mixture_pmf <- function(means, x_vals, xi = 0, chunk_cells = 2e6,
                        half = NULL) {
  stopifnot(length(means) > 0, all(is.finite(means)), all(means >= 0),
            length(x_vals) > 0, is.finite(xi), xi >= 0)
  nx <- length(x_vals)
  lo <- x_vals[1L]
  hi <- x_vals[nx]
  u <- unique(means)
  ids <- match(means, u)
  counts <- tabulate(ids, nbins = length(u))
  weights <- matrix(counts / length(means), ncol = 1L)
  
  split_ok <- !is.null(half) && any(half == 0L) && any(half == 1L)
  if (split_ok) {
    stopifnot(length(half) == length(means), all(half %in% c(0L, 1L)))
    n0 <- sum(half == 0L)
    n1 <- sum(half == 1L)
    weights <- cbind(weights,
                     tabulate(ids[half == 0L], nbins = length(u)) / n0,
                     tabulate(ids[half == 1L], nbins = length(u)) / n1)
  }
  
  acc <- matrix(0, nrow = nx + 2L, ncol = ncol(weights))
  chunk <- max(1L, floor(chunk_cells / nx))
  for (s0 in seq.int(1L, length(u), by = chunk)) {
    jj <- s0:min(s0 + chunk - 1L, length(u))
    m <- u[jj]
    wt <- weights[jj, , drop = FALSE]
    P <- matrix(0, nrow = nx, ncol = length(m))
    lower_probs <- upper_probs <- numeric(length(m))
    pos <- m > 0
    
    if (any(pos)) {
      z <- m[pos]
      xx <- rep(x_vals, times = length(z))
      if (xi == 0) {
        P[, pos] <- matrix(dpois(xx, lambda = rep(z, each = nx)),
                           nrow = nx)
        lower_probs[pos] <- ppois(lo - 1, lambda = z)
        upper_probs[pos] <- ppois(hi, lambda = z, lower.tail = FALSE)
      } else {
        prob <- 1 / (1 + xi)
        P[, pos] <- matrix(dnbinom(xx, size = rep(z / xi, each = nx),
                                   prob = prob), nrow = nx)
        lower_probs[pos] <- pnbinom(lo - 1, size = z / xi, prob = prob)
        upper_probs[pos] <- pnbinom(hi, size = z / xi, prob = prob,
                                    lower.tail = FALSE)
      }
    }
    if (any(!pos)) {
      if (lo == 0) P[1L, !pos] <- 1 else lower_probs[!pos] <- 1
    }
    
    acc[1L, ] <- acc[1L, ] + as.vector(crossprod(lower_probs, wt))
    acc[seq_len(nx) + 1L, ] <- acc[seq_len(nx) + 1L, , drop = FALSE] + P %*% wt
    acc[nx + 2L, ] <- acc[nx + 2L, ] + as.vector(crossprod(upper_probs, wt))
  }
  
  # Split-half TV/2 is a heuristic noise diagnostic, not a rigorous bound.
  floor_val <- if (split_ok) total_variation_distance(acc[, 2L], acc[, 3L]) / 2 else NA_real_
  list(pmf = acc[, 1L], floor = floor_val)
}