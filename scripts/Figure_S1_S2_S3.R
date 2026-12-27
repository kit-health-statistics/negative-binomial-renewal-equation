# Figures S1-S3: Underreporting of Poisson incidence

# Load packages

library(EpiEstim)
library(mgcv)

# Load functions

source("functions/underreporting_simulation.R")

# Load data

data("Flu1918", package = "EpiEstim")

# Simulation parameters

set.seed(123)

R              <- 1.5
ps             <- c(0.1, 0.3, 0.5)
n_rep          <- 10000
n_burnin_total <- 50
last_n         <- 15
n_bins         <- 499
min_count      <- 10
tail_tol       <- 1e-10

# Generation time distributions

gtds <- list(
  Flu1918$si_distr,           # Realistic GTD
  c(0, 0.2, 0, 0, 0, 0, 0.8) # Antagonistic GTD
)

# Scenarios for the detailed PMF comparisons in Figures S2 and S3
keep_scen <- c("p0.5_i1", "p0.1_i2")

# Initialize results

results <- list()
scen <- list()

# Main computation

for (i in seq_along(gtds)) {
  si <- gtds[[i]]
  w <- si[-1]                  # remove lag zero
  lw <- length(w)
  
  # Sum of squared generation-time weights.
  W <- 0
  for (j in seq_along(w)) {
    W <- W + w[j]^2
  }
  
  # 1. Simulate one initial history, shared by all trajectories.
  I <- 10
  for (t in seq_len(lw)) {
    Lambda <- 0
    for (s in seq_len(t)) {
      Lambda <- Lambda + I[s] * w[t - s + 1]
    }
    new_cases <- 0
    if (Lambda > 0) {
      new_cases <- rpois(1, R * Lambda)
    }
    I <- c(I, new_cases)
  }
  
  # 2. Simulate the latent incidence trajectories.
  # Keep the original trajectory-first order of random draws.
  L0 <- length(I)
  nrow_sim <- lw + 1 + n_burnin_total
  idx <- (nrow_sim - last_n + 1):nrow_sim
  sim <- matrix(0, nrow = nrow_sim, ncol = n_rep)
  
  for (n in seq_len(n_rep)) {
    I_temp <- numeric(nrow_sim)
    I_temp[1:L0] <- I
    
    for (t in seq_len(n_burnin_total)) {
      L <- L0 + t - 1
      past_cases <- I_temp[L:(L - lw + 1)]
      Lambda <- sum(w * past_cases)
      if (Lambda > 0) {
        I_temp[L + 1] <- rpois(1, R * Lambda)
      }
    }
    
    sim[, n] <- I_temp
  }
  
  # 3. Calculate latent infectiousness at the retained times.
  Lambda_mat <- matrix(0, nrow = length(idx), ncol = n_rep)
  for (n in seq_len(n_rep)) {
    infectiousness <- overall_infectivity(sim[, n], si)
    Lambda_mat[, n] <- infectiousness[idx]
  }
  Lambda_list <- as.vector(Lambda_mat)
  rm(Lambda_mat)
  
  for (p in ps) {
    key <- paste0("p", p, "_i", i)
    
    # 4. Binomial thinning: generate reported incidence.
    X <- matrix(rbinom(length(sim), as.vector(sim), p), nrow = nrow_sim)
    
    # Calculate infectiousness using only the reported cases.
    Lambda_X_mat <- matrix(0, nrow = length(idx), ncol = n_rep)
    for (n in seq_len(n_rep)) {
      infectiousness <- overall_infectivity(X[, n], si)
      Lambda_X_mat[, n] <- infectiousness[idx]
    }
    Lambda_X_list <- as.vector(Lambda_X_mat)
    rm(X, Lambda_X_mat)
    
    # 5. Bin by observed infectiousness, NOT latent infectiousness.
    bins <- seq(min(Lambda_X_list), max(Lambda_X_list) + 0.0001,
                length.out = n_bins + 1)
    bin_id <- findInterval(Lambda_X_list, bins)
    res_freq <- tabulate(bin_id, nbins = n_bins)
    valid <- which(res_freq >= min_count)
    
    # Allocate space for the output for this scenario.
    mu_vec <- numeric(length(valid))
    tv_vec <- numeric(length(valid))
    keep <- key %in% keep_scen
    
    if (keep) {
      res_keep <- vector("list", n_bins)
      nb_keep <- vector("list", n_bins)
      x_keep <- vector("list", n_bins)
      bin_mean <- rep(NA_real_, n_bins)
    }
    
    # Dispersion of the NegBin-L approximation.
    xi <- R * (1 - p) * W
    
    # 6. Calculate both mixture distributions in every eligible bin.
    for (j in seq_along(valid)) {
      a <- valid[j]
      
      # Indices of all samples in this bin (same order as in the original).
      mem <- which(bin_id == a)
      
      # Each sample contributes its own conditional mean.
      lam <- p * R * Lambda_list[mem]
      mu_nb <- R * Lambda_X_list[mem]
      
      # Use the same evaluation range for both distributions.
      x_vals <- get_eval_range(
        mu_ref = lam,
        mu_nb = mu_nb,
        xi_ref = 0,
        xi_nb = xi,
        tol = tail_tol
      )
      
      # Reference: Rao-Blackwellised Poisson mixture.
      rb_pmf <- rb_pmf <- sequential_pmf(lam, x_vals)
      
      # Approximation: NegBin-L mixture.
      nb_dist <- sequential_pmf(mu_nb, x_vals, xi)
      
      # 7. Compare the two distributions, including their tail probabilities.
      test_lambda <- mean(Lambda_X_list[mem])
      mu_vec[j] <- R * test_lambda
      tv_vec[j] <- total_variation_distance(rb_pmf, nb_dist)
      
      # Keep full distributions only for the chosen detail figures.
      if (keep) {
        res_keep[[a]] <- rb_pmf
        nb_keep[[a]] <- nb_dist
        x_keep[[a]] <- x_vals
        bin_mean[a] <- test_lambda
      }
    }
    
    results[[key]] <- data.frame(mu = mu_vec,
                                 distance = tv_vec,
                                 frequency = res_freq[valid])
    
    if (keep) {
      scen[[key]] <- list(p = p, W = W, valid = valid,
                          res_mat = res_keep, nb_mat = nb_keep,
                          x_list = x_keep, bin_mean = bin_mean,
                          freq = res_freq)
    }
    rm(Lambda_X_list, bin_id)
  }
}

# Plot results

out_dir <- "figures"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

col_fit <- adjustcolor("red3", alpha.f = 0.8)
col_grid <- adjustcolor("darkgray", alpha.f = 0.6)

# Fit the same GAM separately for each scenario.
plot_data <- list()
y_max <- 0

for (key in names(results)) {
  d <- results[[key]]
  d <- d[is.finite(d$distance) & is.finite(d$mu), ]
  d$z <- sqrt(d$mu)
  
  s <- mgcv::s
  
  g <- mgcv::gam(
    distance ~ s(z, k = 20),
    data = d,
    method = "REML",
    gamma = 1
  )
  xs <- seq(min(d$mu), max(d$mu), length.out = 300)
  ys <- pmax(0, predict(g, data.frame(z = sqrt(xs))))
  
  plot_data[[key]] <- list(d = d, xs = xs, ys = ys)
  y_max <- max(y_max, d$distance, ys)
}

# Common y-axis limit, including observations and GAM fits.
y_max <- max(0.1, ceiling(y_max * 10) / 10)
y_ticks <- pretty(c(0, y_max), n = 6)
y_ticks <- y_ticks[y_ticks >= 0 & y_ticks <= y_max]

cairo_pdf(file.path(out_dir, "FigureS1.pdf"),
          width = 11, height = 8, pointsize = 12, family = "sans")

# The original layout: two GTDs (rows), three reporting probabilities (columns).
op3 <- par(mfrow = c(2, 3), oma = c(2.5, 2.5, 0.5, 0.5),
           mar = c(2.5, 4.2, 2.2, 0.7), mgp = c(2.8, 0.8, 0),
           las = 1, cex = 1, cex.axis = 1, cex.lab = 1.1,
           cex.main = 1.2, tcl = -0.25, pty = "s", xpd = FALSE)

mean_dist_list <- c()
panel <- 0

for (i in seq_along(gtds)) {
  for (p in ps) {
    panel <- panel + 1
    key <- paste0("p", p, "_i", i)
    obj <- plot_data[[key]]
    d <- obj$d
    
    # Empty plotting region, then grid, axes, data and fitted curve.
    x_ticks <- pretty(range(d$mu), n = 4)
    plot(d$mu, d$distance, type = "n", ylim = c(0, y_max),
         xlab = "", ylab = "", xaxt = "n", yaxt = "n")
    abline(v = x_ticks, h = y_ticks, col = col_grid, lty = 2)
    axis(1, at = x_ticks, labels = format(x_ticks, scientific = FALSE,
                                          trim = TRUE, big.mark = ","))
    axis(2, at = y_ticks)
    points(d$mu, d$distance, pch = 1, cex = 0.65,
           col = adjustcolor("black", alpha.f = 0.75))
    lines(obj$xs, obj$ys, col = col_fit, lwd = 3)
    
    # Titles for the top row and y-axis labels for the left column.
    if (i == 1) {
      mtext(paste0("\u03c0 = ", p), side = 3, line = 0.4,
            font = 2, cex = 1.3)
    }
    if (p == ps[1]) {
      mtext("Total variation distance", side = 2, line = 2.9,
            cex = 1.1, las = 0)
    }
    box()
    
    mean_dist_list <- c(mean_dist_list, mean(d$distance))
  }
}

# Shared row titles and x-axis label.
mtext("Realistic GTD", side = 2, outer = TRUE, at = 0.75,
      line = 0.5, font = 2, cex = 1.2, las = 0)
mtext("Antagonistic GTD", side = 2, outer = TRUE, at = 0.25,
      line = 0.5, font = 2, cex = 1.2, las = 0)
mtext(expression(bar(mu)[B] == rho * bar(Lambda)[B]^X),
      side = 1, outer = TRUE, line = 0.8, cex = 1.2)

par(op3)
dev.off()

# Figures S2 and S3: detailed PMF comparisons

plot_bins <- function(sc, min_n = 100, n_plots = 16, q = 0.999, R = 1.5,
                      mar = c(2.2, 3.5, 1.8, 0.6),
                      oma = c(2.5, 2.5, 5.0, 0.5), cex = 0.85) {
  p <- sc$p
  
  # Only bins with sufficient samples and a positive mean are eligible.
  elig <- sc$valid[sc$freq[sc$valid] >= min_n & sc$bin_mean[sc$valid] > 0]
  if (length(elig) == 0) {
    stop("No bin has at least ", min_n, " samples and mu > 0.")
  }
  
  # Choose evenly spaced bins.
  n_select <- min(n_plots, length(elig))
  sel <- elig[round(seq(1, length(elig), length.out = n_select))]
  
  nc <- ceiling(sqrt(length(sel)))
  nr <- ceiling(length(sel) / nc)
  op <- par(mfrow = c(nr, nc), mar = mar, oma = oma, mgp = c(2.5, 0.7, 0),
            las = 1, cex = 1, cex.axis = cex, cex.lab = 1,
            cex.main = cex, tcl = -0.25, pty = "s", xpd = FALSE)
  on.exit(par(op))
  
  col_rb <- "black"
  col_nb <- adjustcolor("red3", alpha.f = 0.8)
  col_grid <- adjustcolor("darkgray", alpha.f = 0.6)
  
  for (b in sel) {
    mu <- R * sc$bin_mean[b]
    x_vals <- sc$x_list[[b]]
    
    # Stored mixtures include two additional tail probabilities.
    full <- sc$res_mat[[b]]
    nb_full <- sc$nb_mat[[b]]
    rb <- full[seq_along(x_vals) + 1L]
    nb <- nb_full[seq_along(x_vals) + 1L]
    
    # Cumulative probabilities include the lower tail.
    rb_cdf <- full[1] + cumsum(rb)
    nb_cdf <- nb_full[1] + cumsum(nb)
    tl <- (1 - q) / 2
    
    # Quantiles of both mixtures determine the plotted interval.
    rb_lo <- x_vals[which(rb_cdf >= tl)[1]]
    rb_hi <- x_vals[which(rb_cdf >= 1 - tl)[1]]
    nb_lo <- x_vals[which(nb_cdf >= tl)[1]]
    nb_hi <- x_vals[which(nb_cdf >= 1 - tl)[1]]
    
    # Use the interval endpoints if a quantile is outside the evaluation range.
    if (is.na(rb_lo)) rb_lo <- min(x_vals)
    if (is.na(rb_hi)) rb_hi <- max(x_vals)
    if (is.na(nb_lo)) nb_lo <- min(x_vals)
    if (is.na(nb_hi)) nb_hi <- max(x_vals)
    
    x_lo <- min(rb_lo, nb_lo)
    x_hi <- max(rb_hi, nb_hi)
    pad <- ceiling(0.05 * (x_hi - x_lo))
    x_lo <- max(min(x_vals), x_lo - pad)
    x_hi <- min(max(x_vals), x_hi + pad)
    xs <- seq.int(x_lo, x_hi)
    plot_idx <- match(xs, x_vals)
    
    # TV is calculated on the full distributions, not just the plotted interval.
    tv <- total_variation_distance(full, nb_full)
    plot(xs, rb[plot_idx], type = "n", xlab = "", ylab = "", xaxt = "n",
         ylim = c(0, 1.10 * max(rb[plot_idx], nb[plot_idx])),
         main = bquote(bar(mu)[B] == .(formatC(mu, format = "f", digits = 1)) *
                         "," ~ plain(TV) == .(formatC(tv, format = "f", digits = 3))))
    grid(col = col_grid, lty = 2, lwd = 0.8)
    x_ticks <- axTicks(1)
    axis(1, at = x_ticks, labels = format(x_ticks, scientific = FALSE,
                                          trim = TRUE, big.mark = ","),
         gap.axis = 0.5)
    
    lines(xs, rb[plot_idx], col = col_rb, lwd = 2)
    lines(xs, nb[plot_idx], col = col_nb, lwd = 2)
  }
  
  # Shared labels and title.
  mtext(expression(x), side = 1, outer = TRUE, line = 0.8, cex = 1.1)
  mtext(expression(P(X[t] == x)), side = 2, outer = TRUE,
        line = 0.8, cex = 1.1, las = 0)
  mtext(bquote(pi == .(p) * "," ~ .(sc$gtd)), side = 3, outer = TRUE,
        line = 3, font = 2, cex = 1.3)
  
  # Place one shared legend in the upper outer margin of the figure.
  omd <- par("omd")
  legend_x <- grconvertX(mean(omd[1:2]), from = "ndc", to = "user")
  legend_y <- grconvertY(omd[4] + 0.25 * (1 - omd[4]),
                         from = "ndc", to = "user")
  legend(x = legend_x, y = legend_y, legend = c("Rao-Blackwell", "NegBin-L"),
         col = c(col_rb, col_nb), lwd = 2, lty = 1, horiz = TRUE,
         bty = "n", cex = 1.1, xjust = 0.5, yjust = 0.5,
         x.intersp = 0.8, seg.len = 2.5, xpd = NA)
}

scen[["p0.5_i1"]]$gtd <- "Realistic GTD"
scen[["p0.1_i2"]]$gtd <- "Antagonistic GTD"

min_n_by_key <- c(p0.5_i1 = 10, p0.1_i2 = 30)
n_plots_by_key <- c(p0.5_i1 = 16, p0.1_i2 = 16)
figure_names <- c(p0.5_i1 = "FigureS2.pdf", p0.1_i2 = "FigureS3.pdf")

for (key in names(scen)) {
  pdf(file.path(out_dir, figure_names[[key]]), width = 11, height = 11,
      pointsize = 12)
  
  # Close the PDF even if plotting fails.
  tryCatch(
    plot_bins(scen[[key]], min_n = min_n_by_key[[key]],
              n_plots = n_plots_by_key[[key]]),
    finally = dev.off()
  )
}
