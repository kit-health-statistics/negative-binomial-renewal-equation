# estimation function for the negative binomial renewal equation
# bayesian estimation

estimate_bayes <- function(I_incid, si_dist,
                              seed = 123,
                              chains = 1,
                              iter_warmup = 10000,
                              iter_sampling = 10000) {
  
  # Prepare data for bayesian estimation
  
  rt.real.data <- list(T=length(I_incid),
                       S=length(si_dist)-1,
                       I=I_incid,
                       w=w[2:length(si_dist)],
                       tau=7)
  
  # Compile Stan model
  
  mod1 <- cmdstan_model("models/negbinrt.stan")
  
  # Sample from model
  
  rt.fit <- mod1$sample(
    data = rt.real.data,
    seed = seed,
    chains = chains,
    refresh = 500,
    iter_warmup = iter_warmup,
    iter_sampling = iter_sampling
  )
  
  # Extract posterior draws
  
  r_m <- rt.fit$draws("r", format = "draws_matrix")
  p_m <- rt.fit$draws("p", format = "draws_matrix")
  
  stopifnot(ncol(r_m) == ncol(p_m))   # sanity check: same number of time points
  
  # Calculate derived quantities
  
  rt_m     <- r_m * (1 - p_m) / p_m      # Rt
  disp_m   <- (1 - p_m) / p_m            # disp
  target_m <- rt_m / disp_m              # rt * 1/disp  (= r*(1-p)^2/p^2)
  
  # Calculate posterior summaries
  
  summ_mat <- function(m){
    data.frame(
      t             = seq_len(ncol(m)),
      Mean          = colMeans(m),
      Median        = apply(m, 2, median),
      low_Quantile  = apply(m, 2, quantile, 0.05),
      high_Quantile = apply(m, 2, quantile, 0.95)
    )
  }
  
  res_bayes <- list(
    r            = summ_mat(r_m),
    p            = summ_mat(p_m),
    Rt           = summ_mat(rt_m),
    disp         = summ_mat(disp_m),
    Rt_over_disp = summ_mat(target_m)
  )
  
  res_bayes <- lapply(res_bayes, function(df) df[df$t > 6, ])
  
  # Return results
  
  return(res_bayes)
}
  