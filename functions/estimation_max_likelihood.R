# estimation functions for the negative binomial renewal equation
# maximum likelihood estimation

# Helper:
# Profile CI for a linear combination of internal parameters (log scale),
# with Wald fallback if the profile fails or doesn't cross the cutoff.
ci_lincomb <- function(fit, lincomb, level = 0.9, V = NULL){
  pars <- fit$fit$par
  est  <- sum(pars * lincomb)
  
  if (is.null(V)) V <- vcov(fit, full = TRUE)
  
  ci <- tryCatch({
    prof <- suppressWarnings(
      TMB::tmbprofile(fit$obj, lincomb = lincomb, trace = FALSE)
    )
    as.numeric(confint(prof, level = level))
  }, error = function(e) c(NA, NA))
  
  fallback <- any(is.na(ci))
  if (fallback){
    z  <- qnorm(1 - (1 - level)/2)
    se <- sqrt(as.numeric(t(lincomb) %*% V %*% lincomb))
    wald <- c(est - z * se, est + z * se)
    ci[is.na(ci)] <- wald[is.na(ci)]
  }
  
  c(est = exp(est), low = exp(ci[1]), high = exp(ci[2]),
    wald_fallback = as.numeric(fallback))
}

# Main function: Maximum likelihood sliding windows NegBinL
estimate_glmmTMB <- function(I_incid, si_dist, t_window = 7, level = 0.9,
                             lambda_min = 1e-6){
  
  T <- length(I_incid)
  
  Lambda <- EpiEstim::overall_infectivity(I_incid, si_dist)
  Lambda[is.na(Lambda)] <- 0
  
  w <- rep(1, t_window)
  
  Mean <- c();      low_Quantile <- c();          high_Quantile <- c()
  overdisp <- c();  low_Quantile_overdisp <- c(); high_Quantile_overdisp <- c()
  ratio <- c();     low_Quantile_ratio <- c();    high_Quantile_ratio <- c()
  fallback_R <- c(); fallback_disp <- c(); fallback_ratio <- c();
  t_start <- c();   t_end <- c()
  
  window_cache <- list()
  
  for (t in (length(w)):T){
    data <- data.frame(
      incidence = I_incid[max(1, t - length(w) + 1):t],
      lambda    = Lambda[max(1, t - length(w) + 1):t]
    )
    # Fix 3: stricter filter to guard against extreme log(lambda) offsets
    data <- data[data$lambda > lambda_min, ]
    
    if (nrow(data) > 1){
      # Fix 2: quiet fitting (convergence is checked explicitly below)
      fit <- tryCatch(
        suppressWarnings(
          glmmTMB(incidence ~ 1 + offset(log(lambda)),
                  family = nbinom1(), data = data)
        ),
        error = function(e) NULL
      )
      
      # Fix 1: discard windows where the base fit did not converge
      if (!is.null(fit) &&
          (!isTRUE(fit$fit$convergence == 0) ||
           !isTRUE(fit$sdr$pdHess))) {
        
        warning(sprintf("Unreliable fit in window ending at t = %d", t))
        fit <- NULL
      }
      
      if (!is.null(fit)){
        pars <- fit$fit$par
        # intercept and log-dispersion positions
        # ("betad" in older glmmTMB versions, "betadisp" in newer ones)
        i_beta <- as.numeric(names(pars) == "beta")
        i_disp <- as.numeric(names(pars) %in% c("betad", "betadisp"))
        
        # sanity check: exactly one of each (single fixed effect, no covariates)
        if (sum(i_beta) == 1 && sum(i_disp) == 1){
          V_full <- vcov(fit, full=TRUE)
          ci_R   <- ci_lincomb(fit, i_beta,          level,V_full)  # Rt
          ci_d   <- ci_lincomb(fit, i_disp,          level,V_full)  # overdisp
          ci_ratio <- ci_lincomb(fit, i_disp-i_beta, level,V_full)  # ratio overdisp/Rt
          
          Mean          <- c(Mean, ci_R["est"])
          low_Quantile  <- c(low_Quantile, ci_R["low"])
          high_Quantile <- c(high_Quantile, ci_R["high"])
          
          overdisp               <- c(overdisp, ci_d["est"])
          low_Quantile_overdisp  <- c(low_Quantile_overdisp, ci_d["low"])
          high_Quantile_overdisp <- c(high_Quantile_overdisp, ci_d["high"])
          
          ratio               <- c(ratio, ci_ratio["est"])
          low_Quantile_ratio  <- c(low_Quantile_ratio, ci_ratio["low"])
          high_Quantile_ratio <- c(high_Quantile_ratio, ci_ratio["high"])
          
          # Fix 4: track Wald fallbacks per window
          fallback_R     <- c(fallback_R, as.logical(ci_R["wald_fallback"]))
          fallback_disp  <- c(fallback_disp, as.logical(ci_d["wald_fallback"]))
          fallback_ratio <- c(fallback_ratio, as.logical(ci_ratio["wald_fallback"]))
          
          t_start <- c(t_start, t - length(w) + 1)
          t_end   <- c(t_end, t)
          
          window_cache[[as.character(t)]] <- list(
            t = t, t_start = t - length(w) + 1, t_end = t,
            theta = c(
              beta = unname(pars["beta"]),
              betadisp = unname(pars[i_disp == 1])
            ),
            V_theta = V_full[
              c("(Intercept)", "disp~(Intercept)"),
              c("(Intercept)", "disp~(Intercept)")
            ]
          )
        }
      }
    }
  }
  
  Rt <- data.frame(
    t_start = t_start,
    t       = (t_start + t_end)/2,
    t_end   = t_end,
    Mean          = Mean,
    low_Quantile  = low_Quantile,
    high_Quantile = high_Quantile,
    wald_fallback = fallback_R
  )
  
  overdisp <- data.frame(
    t_start = t_start,
    t       = (t_start + t_end)/2,
    t_end   = t_end,
    Mean          = overdisp,
    low_Quantile  = low_Quantile_overdisp,
    high_Quantile = high_Quantile_overdisp,
    wald_fallback = fallback_disp
  )
  
  ratio <- data.frame(
    t_start = t_start,
    t       = (t_start + t_end)/2,
    t_end   = t_end,
    Mean          = ratio,
    low_Quantile  = low_Quantile_ratio,
    high_Quantile = high_Quantile_ratio,
    wald_fallback = fallback_ratio
  )
  
  res <- list(Rt = Rt, overdisp = overdisp, ratio = ratio, window_cache = window_cache)
  return(res)
}

# Function to compute the short generation times reproduction number
compute_R_short <- function(window_cache, level = 0.9, nsim = 2000, seed = 123){
  if (!is.null(seed)) set.seed(seed)
  alpha <- 1 - level
  
  out <- lapply(window_cache, function(w){
    beta     <- unname(w$theta["beta"])
    betadisp <- unname(w$theta["betadisp"])
    V        <- w$V_theta
    
    # point estimate (use log1p/expm1 for numerical stability near overdisp -> 0)
    Rt_pt   <- exp(beta)
    disp_pt <- exp(betadisp)
    R_short_pt    <- 1 + log1p(disp_pt) * (Rt_pt - 1) / disp_pt
    
    ci <- tryCatch({
      draws  <- MASS::mvrnorm(nsim, mu = c(beta, betadisp), Sigma = V)
      Rt_s   <- exp(draws[, 1])
      disp_s <- exp(draws[, 2])
      R_short_s    <- 1 + log1p(disp_s) * (Rt_s - 1) / disp_s
      as.numeric(quantile(R_short_s, c(alpha/2, 1 - alpha/2), na.rm = TRUE))
    }, error = function(e) c(NA_real_, NA_real_))
    
    data.frame(
      t       = w$t,
      t_start = w$t_start,
      t_end   = w$t_end,
      Mean          = R_short_pt,
      low_Quantile  = ci[1],
      high_Quantile = ci[2]
    )
  })
  
  do.call(rbind, out)
}

# Maximum likelihood sliding windows NegBinQ
estimate_glmmTMB_NB2 <- function(I_incid, si_dist, t_window = 7){
  
  T = length(I_incid)
  
  Lambda <- EpiEstim::overall_infectivity(I_incid, si_dist)
  Lambda[is.na(Lambda)] <- 0
  print(Lambda)
  
  Mean <- c()
  low_Quantile <- c()
  high_Quantile <- c()
  overdisp <- c()
  low_Quantile_overdisp <- c()
  high_Quantile_overdisp <- c()
  t_start <- c()
  t_end <- c()
  
  #d <- -t_window:t_window
  #breaks <- d + 0.5
  #w <- diff(c(0, pnorm(breaks, mean=0, sd = t_window/sqrt(12))))
  #w <- w[abs(w)>0.001]
  
  #w <- w * length(w)/sum(w) #scale w properly to obtain correct confidence intervals
  
  w <- rep(1, t_window)
  
  for (t in (length(w)):T){
    data <- data.frame(
      incidence = I_incid[max(1,t-length(w)+1):t],
      lambda = Lambda[max(1,t-length(w)+1):t]
    )
    data <- data[data$lambda > 0,]
    if (nrow(data) > 1){
      fit <- tryCatch({glmmTMB(incidence ~ 1 + offset(log(lambda)), family = nbinom2(), data = data)}, error = function(e) { return(NULL)})
      if (!is.null(fit)){
        pred_mu <- confint(fit, parm = "beta_", level=0.90)
        Mean <- c(Mean, exp(pred_mu[3]))
        
        low_Quantile <- c(low_Quantile, exp(pred_mu[1]))
        high_Quantile <- c(high_Quantile, exp(pred_mu[2]))
        
        pred_sigma <- 1/confint(fit, parm="sigma", level = 0.90)
        overdisp <- c(overdisp, pred_sigma[3])
        low_Quantile_overdisp <- c(low_Quantile_overdisp, pred_sigma[2])
        high_Quantile_overdisp <- c(high_Quantile_overdisp, pred_sigma[1])
        
        t_start <- c(t_start, t - length(w) + 1)
        t_end <- c(t_end, t)
      }
      
    }
  }
  
  Rt <- data.frame(
    t_start = t_start,
    t = (t_start+t_end)/2,
    t_end = t_end,
    Mean = Mean,
    low_Quantile = low_Quantile,
    high_Quantile = high_Quantile
  )
  
  overdisp = data.frame(
    t_start = t_start,
    t = (t_start+t_end)/2,
    t_end = t_end,
    Mean = overdisp,
    low_Quantile = low_Quantile_overdisp,
    high_Quantile = high_Quantile_overdisp
  )
  
  res <- list(Rt=Rt, overdisp = overdisp)
  return(res)
}
