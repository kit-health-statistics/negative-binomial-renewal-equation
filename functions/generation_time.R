# compute generation time from gamma mean and standard deviation

get_generation_time <- function(mean_si, sd_si){
  
  max_infec_period <- floor(mean_si+3*sd_si)+1
  
  shape <- (mean_si/sd_si)^2
  rate <- shape/mean_si
  
  wRatio <- rep(0, max_infec_period+1)
  
  for (i in 1:(length(wRatio)-1)){
    wRatio[i+1] <- pgamma(i+0.5, shape, rate) - pgamma(i-0.5, shape, rate)
  }
  
  w <- wRatio/sum(wRatio)
}