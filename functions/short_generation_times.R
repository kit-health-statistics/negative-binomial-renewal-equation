# Functions for the approximation of combined mechanisms
# involving short generation times (Figures S9 and S10)

# Total variation distance using equal-width bins

# Equal-width bins; include the NB probability beyond the final bin.
tv_binned <- function(x, mu, size, w) {
  J     <- max(x) %/% w
  p_sim <- tabulate(x %/% w + 1, nbins = J + 1) / length(x)
  hi    <- (1:(J + 1)) * w - 1                       # upper end of every bin
  cdf   <- pnbinom(hi, mu = mu, size = size)
  p_nb  <- diff(c(0, cdf))
  tail  <- pnbinom(hi[J + 1], mu = mu, size = size, lower.tail = FALSE)
  0.5 * (sum(abs(p_sim - p_nb)) + tail)
}

# NB quantile bins; merge tied quantiles for discrete distributions.
tv_eqmass <- function(x, mu, size, K) {
  u     <- unique(qnbinom((1:(K - 1)) / K, mu = mu, size = size))   # upper edges of bins 1..K-1
  bin   <- findInterval(x, u, left.open = TRUE)                     # bin 0 = {x <= u[1]}, ...
  p_sim <- tabulate(bin + 1, nbins = length(u) + 1) / length(x)
  p_nb  <- diff(c(0, pnbinom(u, mu = mu, size = size), 1))
  0.5 * sum(abs(p_sim - p_nb))
}

# Choose the TV method.
tv_fun <- function(x, pr, cfg) {
  if (cfg$method == "eqmass") {
    tv_eqmass(x, pr$mu, pr$size, cfg$K)
  } else {
    w <- max(1, floor(pr$sd / cfg$bins_per_sd))
    tv_binned(x, pr$mu, pr$size, w)
  }
}

# Simulation for one parameter combination

run_one <- function(xi, rho_0, Lambda, cfg, simulate_one, nb_params) {
  
  # Calculate parameters of the approximating negative binomial
  pr <- nb_params(cfg$R, Lambda, xi, rho_0)
  
  # Simulate observations from the underlying mechanism
  sim <- replicate(
    cfg$N,
    simulate_one(cfg$R, Lambda, xi, rho_0)
  )
  
  # Calculate total variation distance
  tv <- tv_fun(sim, pr, cfg)
  
  # Monte Carlo reference under exact negative binomial sampling
  fl <- replicate(
    cfg$B,
    tv_fun(
      rnbinom(cfg$N, mu = pr$mu, size = pr$size),
      pr,
      cfg
    )
  )
  
  # Collect results
  data.frame(
    xi = xi,
    rho_0 = rho_0,
    Lambda = Lambda,
    mu = pr$mu,
    size = pr$size,
    method = cfg$method,
    tv = tv,
    floor_mean = mean(fl),
    floor_q95 = unname(quantile(fl, 0.95))
  )
}

# Simulation over the parameter grid

run_simulation_grid <- function(xis, rho_0s, Lambdas, cfg,
                                simulate_one, nb_params, seed = 1) {
  set.seed(seed)
  
  # Construct parameter grid
  grid <- expand.grid(
    xi = xis,
    rho_0 = rho_0s,
    Lambda = Lambdas
  )
  
  # Initialize results
  res_list <- vector("list", nrow(grid))
  
  # Start timer
  t0 <- Sys.time()
  
  # Run simulation for each parameter combination
  for (i in seq_len(nrow(grid))) {
    
    res_list[[i]] <- run_one(
      xi = grid$xi[i],
      rho_0 = grid$rho_0[i],
      Lambda = grid$Lambda[i],
      cfg = cfg,
      simulate_one = simulate_one,
      nb_params = nb_params
    )
    
    message("Completed ", i, " / ", nrow(grid))
  }
  
  # Combine results
  res <- do.call(rbind, res_list)
  
  # Report computation time
  message("Elapsed: ", format(Sys.time() - t0))
  
  return(res)
}

# Plot total variation distances

plot_tv_grid <- function(res, mechanism,
                         common_ylim = TRUE,
                         title = NULL,
                         show_reference = TRUE,
                         ymax = NULL) {
  
  mechanism <- match.arg(mechanism, c("clustering", "individual"))
  
  xis <- sort(unique(res$xi))
  rho_0s <- sort(unique(res$rho_0))
  Lambdas <- sort(unique(res$Lambda))
  
  col_grid <- "darkgrey"
  col_ref <- "red3"
  
  # Common y-axis limits
  if (is.null(ymax) && common_ylim) {
    
    ymax <- max(c(res$tv,
                  if (show_reference) res$floor_q95))
    
    ymax <- max(0.05, ceiling(ymax / 0.05) * 0.05)
  }
  
  op <- par(
    mfcol = c(length(rho_0s), length(xis)),
    mar = c(1.6, 2.2, 1.3, 0.4),
    oma = c(2.5, 4, 5, 0.4),
    mgp = c(1.8, 0.5, 0),
    las = 1,
    cex = 1,
    cex.axis = 0.85,
    tcl = -0.2,
    pty = "s",
    xpd = FALSE
  )
  
  on.exit(par(op))
  
  for (i in seq_along(xis)) {
    for (j in seq_along(rho_0s)) {
      
      d <- res[res$xi == xis[i] &
                 res$rho_0 == rho_0s[j], ]
      
      d <- d[order(d$Lambda), ]
      
      if (is.null(ymax)) {
        yl <- c(0, max(c(d$tv,
                         if (show_reference) d$floor_q95)) * 1.05)
      } else {
        yl <- c(0, ymax)
      }
      
      x_ticks <- c(2, 10, 50, 200)
      y_ticks <- pretty(yl, n = 4)
      y_ticks <- y_ticks[y_ticks >= 0 & y_ticks <= yl[2]]
      
      # Empty panel
      plot(
        d$Lambda, d$tv,
        type = "n",
        log = "x",
        ylim = yl,
        xlim = range(Lambdas),
        xlab = "",
        ylab = "",
        xaxt = "n",
        yaxt = "n",
        yaxs = "i"
      )
      
      # Grid
      abline(
        v = x_ticks,
        h = y_ticks,
        col = col_grid,
        lty = 2,
        lwd = 0.7
      )
      
      axis(1, at = x_ticks, labels = x_ticks)
      axis(2, at = y_ticks)
      
      # Monte Carlo reference
      if (show_reference) {
        
        polygon(
          x = c(d$Lambda, rev(d$Lambda)),
          y = c(rep(0, nrow(d)), rev(d$floor_q95)),
          col = adjustcolor(col_ref, alpha.f = 0.15),
          border = NA
        )
        
        lines(
          d$Lambda, d$floor_q95,
          col = col_ref,
          lwd = 1.8
        )
      }
      
      # Estimated TV distances
      lines(
        d$Lambda, d$tv,
        type = "o",
        pch = 16,
        cex = 0.65,
        col = "black",
        lwd = 1.8
      )
      
      # Column titles
      if (j == 1) {
        
        if (mechanism == "clustering") {
          
          column_title <- bquote(bold(xi[clust] == .(xis[i])))
          
        } else {
          
          column_title <- bquote(bold(xi[ind] == .(xis[i])))
          
        }
        
        mtext(
          column_title,
          side = 3,
          line = 0.5,
          cex = 1.2
        )
      }
      
      # Row titles
      if (i == 1) {
        mtext(
          bquote(bold(rho[0] == .(rho_0s[j]))),
          side = 2,
          line = 2.8,
          cex = 1.2,
          las = 0
        )
      }
      
      box()
    }
  }
  
  # Shared axis labels
  mtext(
    "Total variation distance",
    side = 2,
    outer = TRUE,
    line = 2.8,
    cex = 1.5,
    las = 0
  )
  
  mtext(
    expression(Lambda[t]),
    side = 1,
    outer = TRUE,
    line = 1,
    cex = 1.5
  )
  
  # Shared legend in the upper outer margin
  omd <- par("omd")
  
  legend_x <- grconvertX(
    mean(omd[1:2]),
    from = "ndc",
    to = "user"
  )
  
  legend_y <- grconvertY(
    omd[4] + 0.5 * (1 - omd[4]),
    from = "ndc",
    to = "user"
  )
  
  if (show_reference) {
    
    legend(
      x = legend_x,
      y = legend_y,
      legend = c("Estimated TV",
                 "NB reference (95% quantile)"),
      col = c("black", col_ref),
      lty = c(1, 1),
      pch = c(16, NA),
      lwd = 1.8,
      horiz = TRUE,
      xjust = 0.5,
      yjust = 0.5,
      bty = "o",
      bg = "white",
      xpd = NA,
      cex = 1.1
    )
  }
  
  if (!is.null(title)) {
    mtext(
      title,
      side = 3,
      outer = TRUE,
      line = 3,
      font = 2,
      cex = 1.2
    )
  }
}
