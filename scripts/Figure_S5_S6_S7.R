# Figures S5-S7: Underreporting of negative binomial incidence

# Load packages

library(EpiEstim)
library(mgcv)

# Load functions

source("functions/underreporting_simulation.R")

# Load data

data("Flu1918", package = "EpiEstim")

# Simulation parameters

R              <- 1.5
xi_values      <- c(0.5, 2, 5)
ps             <- c(0.1, 0.3, 0.5)
n_rep          <- 10000L
n_burnin_total <- 50L
last_n         <- 15L
n_bins         <- 499L
min_count      <- 10L
chunk_cells    <- 2e6
tail_tol       <- 1e-10
seed           <- 123
with_floor     <- TRUE

# Plotting parameters

make_detail_plots <- FALSE
min_y_max <- 0.7
out_dir <- "figures"

# ---- Generation time distributions ----

si <- as.numeric(Flu1918$si_distr)

gtds <- list(
  si[-1L] / sum(si[-1L]),
  c(0.2, 0, 0, 0, 0, 0.8)
)

gtd_names <- c(
  "Realistic GTD",
  "Antagonistic GTD"
)

# Scenarios for optional detailed PMF comparisons
keep_scen <- c("p0.5_i1", "p0.1_i2")

min_n_by_key <- c(p0.5_i1 = 10L, p0.1_i2 = 30L)
n_plots_by_key <- c(p0.5_i1 = 16L, p0.1_i2 = 16L)

# Simulate and compare for one underlying xi
run_study <- function(xi_ind) {
  set.seed(seed)
  results <- list()
  scen <- list()
  
  for (i in seq_along(gtds)) {
    w <- gtds[[i]]
    lw <- length(w)
    W <- sum(w^2)
    
    # Common initial incidence history for this GTD.
    I <- 10
    for (t in seq_len(lw)) {
      Lambda <- sum(I * rev(w[seq_len(t)]))
      I <- c(I, rnegbin_L(R * Lambda, xi_ind))
    }
    
    # Vectorise simulation over trajectories. Only loop over time.
    L0 <- length(I)
    nrow_sim <- L0 + n_burnin_total
    idx <- seq.int(nrow_sim - last_n + 1L, nrow_sim)
    sim <- matrix(0, nrow = nrow_sim, ncol = n_rep)
    sim[seq_len(L0), ] <- I
    for (t in seq_len(n_burnin_total)) {
      L <- L0 + t - 1L
      Lambda <- colSums(w * sim[seq.int(L, L - lw + 1L), , drop = FALSE])
      sim[L + 1L, ] <- rnegbin_L(R * Lambda, xi_ind)
    }
    if (all(sim[idx, , drop = FALSE] == 0)) {
      warning("All retained incidence counts are zero for xi = ", xi_ind,
              ", ", gtd_names[i], ". Check initial history and extinction.")
    }
    
    Lambda_list <- as.vector(infectivity_at(sim, idx, w))
    # Balanced, deterministic split by independent trajectories. No extra RNG.
    half_list <- if (with_floor) rep((seq_len(n_rep) - 1L) %% 2L,
                                     each = length(idx)) else NULL
    
    for (p in ps) {
      key <- paste0("p", p, "_i", i)
      X <- matrix(rbinom(length(sim), size = as.vector(sim), prob = p),
                  nrow = nrow_sim, ncol = n_rep)
      Lambda_X_list <- as.vector(infectivity_at(X, idx, w))
      rm(X)
      
      # Bin exclusively on observed infectiousness; retain matched latent values.
      bins <- seq(min(Lambda_X_list), max(Lambda_X_list) + 0.0001,
                  length.out = n_bins + 1L)
      bin_id <- findInterval(Lambda_X_list, bins)
      stopifnot(all(bin_id >= 1L & bin_id <= n_bins))
      res_freq <- tabulate(bin_id, nbins = n_bins)
      valid <- which(res_freq >= min_count)
      groups <- split(seq_along(bin_id), factor(bin_id, levels = seq_len(n_bins)))
      keep <- key %in% keep_scen
      
      # The only change in distribution parameters relative to the Poisson case:
      # exact reference: X | latent past ~ NB-L(pi*R*Lambda, xi_ref)
      # approximation:   X | reported past ~ NB-L(R*Lambda_X, xi_approx)
      # NB-L here means (mean, dispersion), NOT (mean, size).
      xi_ref <- p * xi_ind
      xi_approx <- p * xi_ind + (1 - p) * R * W
      
      bin_results <- lapply(
        valid,
        function(a) {
          mem <- groups[[a]]
          mu_ref <- p * R * Lambda_list[mem]
          mu_nb <- R * Lambda_X_list[mem]
          x_vals <- get_eval_range(mu_ref, mu_nb, xi_ref, xi_approx, tail_tol)
          
          rb <- mixture_pmf(mu_ref, x_vals, xi = xi_ref,
                            chunk_cells = chunk_cells,
                            half = if (with_floor) half_list[mem] else NULL)
          nb <- mixture_pmf(mu_nb, x_vals, xi = xi_approx,
                            chunk_cells = chunk_cells)
          rb_pmf <- rb$pmf
          nb_dist <- nb$pmf
          
          tail_idx <- c(1L, length(rb_pmf))
          stopifnot(length(rb_pmf) == length(x_vals) + 2L,
                    length(nb_dist) == length(x_vals) + 2L,
                    abs(sum(rb_pmf) - 1) < 1e-8,
                    abs(sum(nb_dist) - 1) < 1e-8,
                    sum(rb_pmf[tail_idx]) <= tail_tol + 1e-12,
                    sum(nb_dist[tail_idx]) <= tail_tol + 1e-12)
          out <- list(a = a, mu = mean(mu_nb),
                      tv = total_variation_distance(rb_pmf, nb_dist),
                      floor = rb$floor,
                      tail_bound = sum(pmin(rb_pmf[tail_idx], nb_dist[tail_idx])))
          if (keep) {
            out$rb_pmf <- rb_pmf
            out$nb_dist <- nb_dist
            out$x_vals <- x_vals
            out$bin_mean <- mean(Lambda_X_list[mem])
          }
          out
        }
      )
      
      results[[key]] <- data.frame(
        mu = vapply(bin_results, function(b) b$mu, numeric(1)),
        distance = vapply(bin_results, function(b) b$tv, numeric(1)),
        floor = vapply(bin_results, function(b) b$floor, numeric(1)),
        frequency = res_freq[valid],
        tail_bound = vapply(bin_results, function(b) b$tail_bound, numeric(1)))
      if (keep) {
        res_keep <- nb_keep <- x_keep <- vector("list", n_bins)
        bin_mean <- rep(NA_real_, n_bins)
        for (b in bin_results) {
          res_keep[[b$a]] <- b$rb_pmf
          nb_keep[[b$a]] <- b$nb_dist
          x_keep[[b$a]] <- b$x_vals
          bin_mean[b$a] <- b$bin_mean
        }
        scen[[key]] <- list(p = p, W = W, xi = xi_ind, xi_ref = xi_ref,
                            xi_approx = xi_approx, valid = valid, res_mat = res_keep,
                            nb_mat = nb_keep, x_list = x_keep, bin_mean = bin_mean,
                            freq = res_freq, gtd = gtd_names[i])
      }
      message("xi = ", xi_ind, ", ", key, ": ", length(valid), " valid bins")
      rm(Lambda_X_list, bin_id, groups, bin_results)
    }
  }
  list(results = results, scen = scen, xi = xi_ind)
}

# Run simulation studies

t_start <- Sys.time()

all_studies <- setNames(
  lapply(xi_values, run_study),
  as.character(xi_values)
)

message(
  "Total simulation/comparison elapsed: ",
  format(Sys.time() - t_start)
)

# graphical style (same as S1--S3)
col_fit <- adjustcolor("red3", alpha.f = 0.8)
col_rb <- "black"
col_nb <- col_fit
col_grid <- adjustcolor("darkgray", alpha.f = 0.6)

use_cairo <- capabilities("cairo")
open_pdf <- function(file, width, height) {
  if (use_cairo) cairo_pdf(file, width = width, height = height,
                           pointsize = 12, family = "sans") else
                             pdf(file, width = width, height = height, pointsize = 12)
}

prepare_plot_data <- function(results) {

  s <- mgcv::s
  
  lapply(results, function(d) {
    
    d <- d[is.finite(d$distance) & is.finite(d$mu), ,
           drop = FALSE]
    
    d <- d[order(d$mu), ]
    d$z <- sqrt(d$mu)
    
    xs <- ys <- numeric(0)
    
    k <- min(20L, length(unique(d$z)), nrow(d) - 1L)
    
    if (k >= 3L) {
      
      form <- as.formula(
        paste0("distance ~ s(z, k = ", k, ")")
      )
      
      g <- mgcv::gam(
        form,
        data = d,
        method = "REML",
        gamma = 1
      )
      
      xs <- seq(min(d$mu), max(d$mu), length.out = 300L)
      
      ys <- pmax(
        0,
        as.numeric(
          predict(g, newdata = data.frame(z = sqrt(xs)))
        )
      )
      
    } else {
      warning("Too few distinct observations for GAM fit.")
    }
    
    list(d = d, xs = xs, ys = ys)
  })
}

plot_data_all <- lapply(all_studies, function(st) prepare_plot_data(st$results))
max_y <- max(c(0, unlist(lapply(plot_data_all, function(pd)
  lapply(pd, function(o) c(o$d$distance, o$ys))))), na.rm = TRUE)
y_max <- max(0.1, min_y_max, ceiling(max_y * 10) / 10)
y_ticks <- seq(0, y_max, by = 0.1)

plot_overview <- function(plot_data, xi_ind, y_max, y_ticks) {
  op <- par(mfrow = c(2, 3), oma = c(2.5, 2.5, 2.0, 0.5),
            mar = c(2.5, 4.2, 2.2, 0.7), mgp = c(2.8, 0.8, 0),
            las = 1, cex = 1, cex.axis = 1, cex.lab = 1.1,
            cex.main = 1.2, tcl = -0.25, pty = "s", xpd = FALSE)
  on.exit(par(op), add = TRUE)
  panel <- 0L
  for (i in seq_along(gtds)) {
    for (p in ps) {
      panel <- panel + 1L
      obj <- plot_data[[paste0("p", p, "_i", i)]]
      d <- obj$d
      xl <- if (nrow(d)) range(d$mu) else c(0, 1)
      if (diff(xl) == 0) xl <- c(max(0, xl[1L] - 1), xl[2L] + 1)
      x_ticks <- pretty(xl, n = 4)
      plot(d$mu, d$distance, type = "n", xlim = xl, ylim = c(0, y_max),
           xlab = "", ylab = "", xaxt = "n", yaxt = "n")
      abline(v = x_ticks, h = y_ticks, col = col_grid, lty = 2)
      axis(1, at = x_ticks, labels = format(x_ticks, scientific = FALSE,
                                            trim = TRUE, big.mark = ","))
      axis(2, at = y_ticks)
      points(d$mu, d$distance, pch = 1, cex = 0.65,
             col = adjustcolor("black", alpha.f = 0.75))
      if (length(obj$xs)) lines(obj$xs, obj$ys, col = col_fit, lwd = 3)
      if (!nrow(d)) text(mean(xl), y_max / 2, "No eligible bins", cex = 0.8)
      if (i == 1L) {
        if (use_cairo) mtext(paste0("\u03c0 = ", p), side = 3, line = 0.4,
                             font = 2, cex = 1.3) else
                               mtext(bquote(bold(pi == .(p))), side = 3, line = 0.4, cex = 1.3)
      }
      if (p == ps[1L]) mtext("Total variation distance", side = 2,
                             line = 2.9, cex = 1.1, las = 0)
      box()
    }
  }
  mtext(gtd_names[1L], side = 2, outer = TRUE, at = 0.75, line = 0.5,
        font = 2, cex = 1.2, las = 0)
  mtext(gtd_names[2L], side = 2, outer = TRUE, at = 0.25, line = 0.5,
        font = 2, cex = 1.2, las = 0)
  mtext(expression(bar(mu)[B] == rho * bar(Lambda)[B]^X), side = 1,
        outer = TRUE, line = 0.8, cex = 1.2)
  # Underlying dispersion (not the dispersion of the approximation).
  mtext(bquote(bold(xi[ind] == .(xi_ind))), side = 3, outer = TRUE,
        line = 0.4, adj = 0.01, cex = 1.5)
}

# Figure numbers as in the supplement (xi=0.5, 2, 5 respectively).

figure_names <- c(
  "0.5" = "FigureS5.pdf",
  "2"   = "FigureS6.pdf",
  "5"   = "FigureS7.pdf"
)
for (key in names(all_studies)) {
  fname <- if (key %in% names(figure_names)) figure_names[[key]] else
    paste0("NegBin_overview_xi", key, ".pdf")
  open_pdf(file.path(out_dir, fname), width = 11, height = 8.5)
  tryCatch(plot_overview(plot_data_all[[key]], all_studies[[key]]$xi, y_max, y_ticks),
           finally = dev.off())
}

# optional detailed PMF figures (same layout as S2/S3)
plot_bins <- function(sc, min_n = 10L, n_plots = 16L, q = 0.999, R = 1.5,
                      mar = c(2.2, 3.5, 1.8, 0.6), oma = c(2.5, 2.5, 5, 0.5),
                      cex = 0.85) {
  elig <- sc$valid[sc$freq[sc$valid] >= min_n & sc$bin_mean[sc$valid] > 0]
  if (!length(elig)) {
    warning("No eligible positive-mean bins for ", sc$gtd, ", pi = ", sc$p)
    return(invisible(NULL))
  }
  n_select <- min(n_plots, length(elig))
  sel <- elig[round(seq(1, length(elig), length.out = n_select))]
  if (length(sel) < n_plots) warning("Only ", length(sel), " eligible bins.")
  nc <- ceiling(sqrt(length(sel)))
  nr <- ceiling(length(sel) / nc)
  op <- par(mfrow = c(nr, nc), mar = mar, oma = oma, mgp = c(2.5, 0.7, 0),
            las = 1, cex = 1, cex.axis = cex, cex.lab = 1, cex.main = cex,
            tcl = -0.25, pty = "s", xpd = FALSE)
  on.exit(par(op), add = TRUE)
  for (b in sel) {
    mu <- R * sc$bin_mean[b]
    x_vals <- sc$x_list[[b]]
    full <- sc$res_mat[[b]]
    nb_full <- sc$nb_mat[[b]]
    rb <- full[seq_along(x_vals) + 1L]
    nb <- nb_full[seq_along(x_vals) + 1L]
    rb_cdf <- full[1L] + cumsum(rb)
    nb_cdf <- nb_full[1L] + cumsum(nb)
    tl <- (1 - q) / 2
    get_q <- function(cdf, a, fallback) {
      j <- which(cdf >= a)[1L]
      if (is.na(j)) fallback else x_vals[j]
    }
    x_lo <- min(get_q(rb_cdf, tl, min(x_vals)), get_q(nb_cdf, tl, min(x_vals)))
    x_hi <- max(get_q(rb_cdf, 1 - tl, max(x_vals)), get_q(nb_cdf, 1 - tl, max(x_vals)))
    pad <- ceiling(0.05 * (x_hi - x_lo))
    xs <- seq.int(max(min(x_vals), x_lo - pad), min(max(x_vals), x_hi + pad))
    plot_idx <- match(xs, x_vals)
    tv <- total_variation_distance(full, nb_full)
    plot(xs, rb[plot_idx], type = "n", xlab = "", ylab = "", xaxt = "n",
         ylim = c(0, 1.1 * max(rb[plot_idx], nb[plot_idx])),
         main = bquote(bar(mu)[B] == .(formatC(mu, format = "f", digits = 1)) *
                         "," ~ plain(TV) == .(formatC(tv, format = "f", digits = 3))))
    grid(col = col_grid, lty = 2, lwd = 0.8)
    xt <- axTicks(1)
    axis(1, at = xt, labels = format(xt, scientific = FALSE, trim = TRUE,
                                     big.mark = ","), gap.axis = 0.5)
    lines(xs, rb[plot_idx], col = col_rb, lwd = 2)
    lines(xs, nb[plot_idx], col = col_nb, lwd = 2)
  }
  mtext(expression(x), side = 1, outer = TRUE, line = 0.8, cex = 1.1)
  mtext(expression(P(X[t] == x)), side = 2, outer = TRUE, line = 0.8,
        las = 0, cex = 1.1)
  if (use_cairo) {
    mtext(paste0("\u03c0 = ", sc$p, ", ", sc$gtd, ", \u03be = ", sc$xi),
          side = 3, outer = TRUE, line = 3, font = 2, cex = 1.3)
  } else {
    mtext(bquote(pi == .(sc$p) * "," ~ .(sc$gtd) * "," ~ xi[ind] == .(sc$xi)),
          side = 3, outer = TRUE, line = 3, cex = 1.3)
  }
  omd <- par("omd")
  legend_x <- grconvertX(mean(omd[1:2]), from = "ndc", to = "user")
  legend_y <- grconvertY(omd[4] + 0.25 * (1 - omd[4]), from = "ndc", to = "user")
  legend(x = legend_x, y = legend_y, legend = c("Rao-Blackwell", "NegBin-L"),
         col = c(col_rb, col_nb), lwd = 2, lty = 1, horiz = TRUE, bty = "n",
         cex = 1.1, xjust = 0.5, yjust = 0.5, x.intersp = 0.8, seg.len = 2.5,
         xpd = NA)
  invisible(sel)
}

if (make_detail_plots) {
  for (xi_key in names(all_studies)) {
    st <- all_studies[[xi_key]]
    for (key in names(st$scen)) {
      sc <- st$scen[[key]]
      eligible <- sc$valid[sc$freq[sc$valid] >= min_n_by_key[[key]] &
                             sc$bin_mean[sc$valid] > 0]
      if (!length(eligible)) {
        warning("Skipping detail plot: xi = ", xi_key, ", ", key, ": no eligible bins")
        next
      }
      open_pdf(file.path(out_dir, paste0("NegBin_details_xi", xi_key, "_", key, ".pdf")),
               width = 11, height = 11)
      tryCatch(plot_bins(sc, min_n = min_n_by_key[[key]],
                         n_plots = n_plots_by_key[[key]], R = R), finally = dev.off())
    }
  }
}

results <- all_studies[[length(all_studies)]]$results
scen <- all_studies[[length(all_studies)]]$scen
