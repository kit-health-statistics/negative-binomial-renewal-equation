# Figures 1 and 2: Ebola outbreak in Freetown, Sierra Leone

# Load packages:

library(readr)
library(glmmTMB)
library(scales)

# Load functions:

source("functions/generation_time.R")
source("functions/estimation_max_likelihood.R")

# Load data:

ebola_FT <- read_csv("data/ebola_FT.csv")

# Generation time distribution:

w <- get_generation_time(mean_si = 15.3/7, sd_si = 9.3/7)
W <- sum(w^2)

# Maximum likelihood estimation:

res <- estimate_glmmTMB(
  I_incid = ebola_FT$IncData,
  si_dist = w,
  t_window = 7,
  level = 0.9
)

# Figure 1: Individual mechanisms

R_short <- compute_R_short(res$window_cache)

graphics.off()

pdf("figures/Figure1.pdf",
    width = 8,
    height = 11,
    pointsize = 12)

par(
  mfrow = c(6, 1),
  oma = c(3, 0.5, 0.5, 0.5),
  mar = c(0.6, 7, 2.2, 0.7),
  mgp = c(3.5, 0.8, 0),
  las = 1,
  cex = 1,
  cex.axis = 1.1,
  cex.lab = 1.1,
  cex.main = 1.2,
  tcl = -0.25
)

# Panel A
plot(ebola_FT$weekNumber, ebola_FT$IncData, lwd=2, ylab="Incidence", xlab="",
     type='l', xaxt='n', main = "Ebola incidence in Freetown, Sierra Leone 2014-2015")
abline(v=c(32,44,47,51,58,65), col="darkgray", lty=2)
grid(NA,4, col="darkgray")
mtext("A", side = 3, line = -1.5,
      adj = 0.01, font = 2, cex = 1.3)

# Panel B
plot(res$Rt$t_end+31, res$Rt$Mean, type='l', lwd=2, col=alpha('red3',1/2),
     ylab = "", xlab="",
     ylim=c(min(res$Rt$low_Quantile), max(res$Rt$high_Quantile)),
     xlim=c(32,65), xaxt='n',yaxt='n', main = "Reproduction number")
mtext("Reproduction", side = 2,
      line = 5, cex = 1.1, las = 0)

mtext("number", side = 2,
      line = 3.5, cex = 1.1, las = 0)
x <- c(res$Rt$t_end+31, rev(res$Rt$t_end+31))
y <- c(res$Rt$low_Quantile, rev(res$Rt$high_Quantile))
axis(2, at=c(1,2))
polygon(x, y, col=alpha('red3',1/4), border=NA)

lines(R_short$t_end+31, R_short$Mean, type='l', lwd=2, col=alpha('blue3', 1/2))
x <- c(R_short$t_end+31, rev(R_short$t_end+31))
y <- c(R_short$low_Quantile, rev(R_short$high_Quantile))
polygon(x, y, col=alpha('blue3',1/4), border=NA)


abline(v=c(32,44,51,58,65), col="darkgray", lty=2)
abline(h=c(0.5,1,1.5,2, 2.5), col="darkgray", lty=2)
abline(v=47, lwd=1.5, lty = 2)
abline(h=1, lwd=1.5, lty=2)

legend(
  "topright",
  legend = expression(rho, R[short]),
  col = c("red3", "blue3"),
  lwd = 2.5,
  bg = "white",
  cex = 1.2,
  horiz = TRUE,
  inset = 0.02
)

mtext("B", side = 3, line = -1.5,
      adj = 0.01, font = 2, cex = 1.3)

# Panel C
plot(res$overdisp$t_end+31, res$overdisp$Mean, ylim=c(0,55),
     type='l', lwd=2, col=alpha('red3',1/2),
     ylab = expression(
       plain(VMR)(R[paste(t, ",", i)]^{plain(case)}) == xi
     ), xlab="", xaxt="n", xlim=c(32,65),
     main = "Individual variation in transmissibility")
x <- c(res$overdisp$t_end+31, rev(res$overdisp$t_end+31))
y <- c(res$overdisp$high_Quantile, rev(res$overdisp$low_Quantile))
polygon(x, y, col=alpha('red3',1/4), border=NA)
abline(v=c(32,44,51,58,65), col="darkgray", lty=2)
abline(h=c(0,10,30,50), col="darkgray", lty=2)
abline(v=47, lwd=1.5, lty = 2)
mtext("C", side = 3, line = -1.5,
      adj = 0.01, font = 2, cex = 1.3)

# Panel D
transform_clustering <- function(x){
  return(x/log(x+1))
}

plot(res$overdisp$t_end+31, transform_clustering(res$overdisp$Mean), ylim=c(1,15),
     type='l', lwd=2, col=alpha('red3',1/2),
     ylab = "", xlab="", xaxt="n", xlim=c(32,65),
     main = "Clustered infection events")
mtext("Mean cluster", side = 2,
      line = 5, cex = 1.1, las = 0)

mtext(expression("size" == phi), side = 2,
      line = 3.5, cex = 1.1, las = 0)
x <- c(res$overdisp$t_end+31, rev(res$overdisp$t_end+31))
y <- c(transform_clustering(res$overdisp$high_Quantile), transform_clustering(rev(res$overdisp$low_Quantile)))
polygon(x, y, col=alpha('red3',1/4), border=NA)
abline(v=c(32,44,51,58,65), col="darkgray", lty=2)
abline(h=c(1,5,10), col="darkgray", lty=2)
abline(v=47, lwd=1.5, lty = 2)
mtext("D", side = 3, line = -1.5,
      adj = 0.01, font = 2, cex = 1.3)

# Panel E
transform_shortGT <- function(x){
  return(log(x+1))
}

plot(res$overdisp$t_end+31, transform_shortGT(res$overdisp$Mean), ylim=c(0,5),
     type='l', lwd=2, col=alpha('blue3',1/2),
     ylab="", xlab="", xaxt="n", xlim=c(32,65),
     main = "Short generation times")
mtext("Same-week",
      side = 2,
      line = 5,
      cex = 1.1,
      las = 0)

mtext(expression("transmission rate" ~ rho[0]),
      side = 2,
      line = 3.5,
      cex = 1.0,
      las = 0)
x <- c(res$overdisp$t_end+31, rev(res$overdisp$t_end+31))
y <- c(transform_shortGT(res$overdisp$high_Quantile), transform_shortGT(rev(res$overdisp$low_Quantile)))
polygon(x, y, col=alpha('blue3',1/4), border=NA)
abline(v=c(32,44,51,58,65), col="darkgray", lty=2)
abline(h=c(0,2,4,6,8), col="darkgray", lty=2)
abline(v=47, lwd=1.5, lty = 2)
mtext("E", side = 3, line = -1.5,
      adj = 0.01, font = 2, cex = 1.3)

# Panel F
transform_underreporting <- function(x){
  return(1-(x/W))
}

# help for plotting:
sym_log_squash <- function(x, low = 0, high = 1, amplify = 3, decade_width = NULL){
  width <- high - low
  inner <- function(x) low - width * (amplify - 1) / 2 + (x - low) * amplify
  inner_low  <- inner(low)
  inner_high <- inner(high)
  
  if (is.null(decade_width)) decade_width <- width * amplify
  
  out <- numeric(length(x))
  
  idx_in <- x >= low & x <= high
  out[idx_in] <- inner(x[idx_in])
  
  idx_below <- x < low
  d <- low - x[idx_below]
  out[idx_below] <- inner_low - decade_width * log10(1 + d)
  
  idx_above <- x > high
  d <- x[idx_above] - high
  out[idx_above] <- inner_high + decade_width * log10(1 + d)
  
  out
}

plot(res$ratio$t_end+31, sym_log_squash(transform_underreporting(res$ratio$Mean)), ylim = sym_log_squash(c(-350,1)),
     type='l', lwd=2, col=alpha('red3',1/2),
     ylab="", xlab="", xaxt="n", yaxt = "n", xlim=c(32,65),
     main = "Incomplete observation of infections")
mtext("Implied reporting",
      side = 2,
      line = 5,
      cex = 1.1,
      las = 0)

mtext(expression("probability" ~ pi^"*"),
      side = 2,
      line = 3.5,
      cex = 1.1,
      las = 0)

axis(
  1,
  at = c(32, 44, 47, 51, 58, 65),
  labels = c("10 Aug", "2 Nov", "23 Nov",
             "21 Dec", "8 Feb", "29 Mar"),
  cex.axis = 1,
  gap.axis = 0
)

axis(2, at=sym_log_squash(c(-100, -10, 0, 1,10)), labels = c(-100,-10,0,1,10))
x <- c(res$ratio$t_end+31, rev(res$ratio$t_end+31))
y <- c(sym_log_squash(transform_underreporting(res$ratio$high_Quantile)), sym_log_squash(transform_underreporting(rev(res$ratio$low_Quantile))))
polygon(x, y, col=alpha('red3',1/4), border=NA)
abline(v=c(32,44,51,58,65), col="darkgray", lty=2)
abline(h=sym_log_squash(c(-100, -10, 10,100)), col="darkgray", lty=2)
abline(v=47, lwd=1.5, lty = 2)

# plot region boundaries (in transformed coords)
usr <- par("usr")  # c(xmin, xmax, ymin, ymax)

y0_sq <- sym_log_squash(0)
y1_sq <- sym_log_squash(1)

rect(usr[1], usr[3], usr[2], y0_sq,
     col = adjustcolor("peachpuff1", alpha.f = 0.4), border = NA)

text(
  x = 36,
  y = sym_log_squash(-90),
  labels = "Underreporting alone cannot\nexplain observed overdispersion\nin the shaded area",
  cex = 0.7,
  col = "sienna4"
)

mtext("F", side = 3, line = -1.5,
      adj = 0.01, font = 2, cex = 1.3)

dev.off()

# Figure 2: Combined mechanisms

# ---- Select estimation window and literature values ----
reference_week <- 47
xi_data <- 1.77
pi_data <- 0.85

t_end_fig2 <- match(reference_week, ebola_FT$weekNumber)
stopifnot(!is.na(t_end_fig2))
if (t_end_fig2 + 31 != reference_week) {
  warning("Check Figure 1: use ebola_FT$weekNumber[t_end] instead of t_end + 31.")
}
cache <- res$window_cache[[as.character(t_end_fig2)]]
if (is.null(cache)) stop("No fitted window for reference_week.")
theta_hat <- unname(cache$theta[c("beta", "betadisp")])
stopifnot(all(is.finite(theta_hat)))
rho_hat <- exp(theta_hat[1])
xi_hat <- exp(theta_hat[2])

set.seed(123)
draws <- MASS::mvrnorm(10000, mu = theta_hat, Sigma = cache$V_theta)
samples <- data.frame(R = exp(draws[, 1]), Xi = exp(draws[, 2]))

# ---- Mechanism-specific transformations ----
phi_fun <- function(x) {
  out <- x / log1p(x)
  out[x == 0 & !is.na(x)] <- 1
  out
}

underreporting_function <- function(X1, R, Xi) {
  (Xi - (1 - X1) * R * W) / X1
}
indR_clustering_function <- function(X1, R, Xi) Xi - X1
shortGT_clustering_function <- function(X1, R, Xi) {
  log1p(Xi) - log1p(X1)
}
shortGT_indR_function <- function(X1, R, Xi) {
  out <- rep(Xi, length(X1))
  idx <- X1 != 0
  z <- X1[idx]
  out[idx] <- (expm1(log1p(Xi) - z)) *
    z * expm1(z) / (2 * (expm1(z) - z))
  out
}

# Central curve: transformed MLE
# Quantiles are computed before imposing the physical parameter bounds.
make_curve <- function(X1_grid, X2_function) {
  curves <- vapply(seq_len(nrow(samples)), function(i) {
    X2_function(X1_grid, samples$R[i], samples$Xi[i])
  }, numeric(length(X1_grid)))
  q <- t(apply(curves, 1, quantile, probs = c(0.05, 0.95),
               na.rm = TRUE, names = FALSE))
  data.frame(x = X1_grid, lower = q[, 1],
             estimate = X2_function(X1_grid, rho_hat, xi_hat),
             upper = q[, 2])
}

pi_grid <- sort(unique(c(0.001, seq(0.01, 1, by = 0.01), pi_data)))
uc <- make_curve(pi_grid, underreporting_function)
dc <- make_curve(seq(0, 8, by = 0.01), indR_clustering_function)
ec <- make_curve(sort(unique(c(seq(0, 10, by = 0.01), xi_data))),
                 shortGT_clustering_function)
fc <- make_curve(seq(0, 2.2, by = 0.01), shortGT_indR_function)

# ---- Graphical helpers ----
vmr_label <- expression(plain(VMR)(R[paste(t, ",", i)]^{plain(case)}))
curve_col <- "#216E39"
band_col <- grDevices::adjustcolor(curve_col, alpha.f = 0.20)
ref_col <- "gray20"

# Crossings of a piecewise-linear curve with a given level.
# Includes exact hits; does not interpolate across missing values.
cross_x <- function(x, y, level, tol = 1e-10) {
  s <- y - level
  ok <- is.finite(x) & is.finite(s)
  exact <- x[ok & abs(s) <= tol]
  i <- which(head(ok, -1) & tail(ok, -1) &
               head(s, -1) * tail(s, -1) < 0)
  interp <- x[i] + (level - y[i]) * (x[i + 1] - x[i]) /
    (y[i + 1] - y[i])
  sort(unique(c(exact, interp)))
}

# Insert crossings before masking or transforming, so reference points
# and confidence-limit ticks coincide with the plotted curves.
# Interpolation is on the raw mechanism-parameter scale.
add_grid_crossings <- function(b, v = NULL, h = NULL) {
  xx <- sort(unique(c(b$x, v,
                      cross_x(b$x, b$lower, 0),
                      cross_x(b$x, b$estimate, 0),
                      cross_x(b$x, b$upper, 0),
                      if (!is.null(h)) c(cross_x(b$x, b$lower, h),
                                         cross_x(b$x, b$estimate, h),
                                         cross_x(b$x, b$upper, h)))))
  data.frame(x = xx,
             lower = approx(b$x, b$lower, xout = xx)$y,
             estimate = approx(b$x, b$estimate, xout = xx)$y,
             upper = approx(b$x, b$upper, xout = xx)$y)
}

# Reference lines: dotted outside the band, solid inside;

add_ref_lines <- function(b, v = NULL, h = NULL,
                          xtrans = identity, ytrans = identity,
                          tick_frac = 0.018, point_cex = 1.1) {
  usr <- par("usr")
  tx <- tick_frac * diff(usr[1:2])
  ty <- tick_frac * diff(usr[3:4])
  at <- function(y, x) approx(b$x, y, xout = x)$y
  px <- py <- numeric(0)
  
  if (!is.null(v)) {
    xv <- xtrans(v)
    abline(v = xv, col = ref_col, lty = 3, lwd = 1.3)
    lo <- at(b$lower, v)
    hi <- at(b$upper, v)
    est <- at(b$estimate, v)
    
    if (is.finite(lo) && is.finite(hi) && hi >= 0) {
      yy <- ytrans(c(max(0, lo), hi))
      segments(xv, yy[1], xv, yy[2], col = ref_col, lwd = 1.3)
      for (y in yy[is.finite(yy) & yy >= usr[3] & yy <= usr[4]]) {
        segments(xv - tx, y, xv + tx, y, col = ref_col, lwd = 1.3)
      }
    }
    if (is.finite(est) && est >= 0) {
      px <- c(px, xv)
      py <- c(py, ytrans(est))
    }
  }
  
  if (!is.null(h)) {
    yh <- ytrans(h)
    abline(h = yh, col = ref_col, lty = 3, lwd = 1.3)
    limits <- sort(unique(c(cross_x(b$x, b$lower, h),
                            cross_x(b$x, b$upper, h))))
    brk <- sort(unique(c(min(b$x), limits, max(b$x))))
    for (i in seq_len(length(brk) - 1L)) {
      mid <- mean(brk[i:(i + 1L)])
      lo <- at(b$lower, mid)
      hi <- at(b$upper, mid)
      if (is.finite(lo) && is.finite(hi) && lo <= h && h <= hi) {
        xx <- xtrans(brk[i:(i + 1L)])
        segments(xx[1], yh, xx[2], yh, col = ref_col, lwd = 1.3)
      }
    }
    
    edges <- c(min(b$x), max(b$x))
    lo <- at(b$lower, edges)
    hi <- at(b$upper, edges)
    edges <- edges[is.finite(lo) & is.finite(hi) & lo <= h & h <= hi]
    edges <- edges[edges == 0 | edges == 1]
    for (x in unique(xtrans(c(limits, edges)))) {
      if (is.finite(x) && x >= usr[1] && x <= usr[2]) {
        segments(x, yh - ty, x, yh + ty, col = ref_col, lwd = 1.3)
      }
    }
    xx <- xtrans(cross_x(b$x, b$estimate, h))
    px <- c(px, xx)
    py <- c(py, rep(yh, length(xx)))
  }
  
  if (length(px)) points(px, py, pch = 19, cex = point_cex, col = ref_col)
}

plot_panel <- function(b, letter, xlab, ylab, xlim, ylim,
                       xtrans = identity, ytrans = identity,
                       v = NULL, h = NULL, xticks = NULL, yticks = NULL) {
  b <- add_grid_crossings(b, v = v, h = h)
  x <- xtrans(b$x)
  tol <- 1e-10
  lower <- ytrans(pmax(b$lower, 0))
  upper <- ytrans(pmax(b$upper, 0))
  central <- ytrans(pmax(b$estimate, 0))
  central[b$estimate < -tol] <- NA_real_
  
  plot(x, central, type = "n", xlim = xlim, ylim = ylim,
       xlab = xlab, ylab = ylab, xaxt = "n", yaxt = "n")
  if (is.null(xticks)) axis(1) else axis(1, at = xticks)
  if (is.null(yticks)) axis(2) else axis(2, at = yticks)
  
  ok <- which(is.finite(lower) & is.finite(upper) & b$upper >= -tol)
  if (length(ok) > 0) {
    runs <- split(ok, cumsum(c(TRUE, diff(ok) > 1)))
    for (j in runs) {
      if (length(j) >= 2) {
        polygon(c(x[j], rev(x[j])), c(lower[j], rev(upper[j])),
                col = band_col, border = NA)
      }
    }
  }
  lines(x, central, col = curve_col, lwd = 2)
  add_ref_lines(b, v = v, h = h, xtrans = xtrans, ytrans = ytrans)
  box()
  mtext(letter, side = 3, line = 0.2, adj = 0, font = 2, cex = 1.25)
}

# ---- Export and draw panels A-F ----
pdf("figures/Figure2.pdf", width = 9, height = 6.2, pointsize = 12)
par(mfrow = c(2, 3))
par(mar = c(3.8, 4.2, 1.3, 0.8), oma = rep(0.4, 4),
    mgp = c(2.6, 0.8, 0), pty = "s", las = 1,
    cex = 1, cex.axis = 1.1, cex.lab = 1.3,
    tcl = -0.25, xaxs = "i", yaxs = "i")

# A: individual variation and incomplete observation
plot_panel(uc, "A", expression(pi), vmr_label,
           xlim = c(0, 1), ylim = c(0, 30),
           v = pi_data, h = xi_data,
           xticks = seq(0, 1, by = 0.2), yticks = seq(0, 30, by = 10))

# B: clustering and incomplete observation
plot_panel(uc, "B", expression(pi), expression(phi),
           xlim = c(0, 1), ylim = c(1, 15), ytrans = phi_fun,
           v = pi_data, h = xi_data,
           xticks = seq(0, 1, by = 0.2), yticks = c(1, 5, 10, 15))

# C: short generation times and incomplete observation
plot_panel(uc, "C", expression(pi), expression(rho[0]),
           xlim = c(0, 1), ylim = c(0, 5), ytrans = log1p,
           v = pi_data,
           xticks = seq(0, 1, by = 0.2), yticks = c(0, 1, 2, 3, 4, 5))

# D: individual variation and clustering (no external reference lines)
plot_panel(dc, "D", vmr_label, expression(phi),
           xlim = c(0, 8), ylim = c(1, 4), ytrans = phi_fun,
           xticks = seq(0, 8, by = 2), yticks = 1:4)

# E: clustering and short generation times
plot_panel(ec, "E", expression(phi), expression(rho[0]),
           xlim = c(1, 3.5), ylim = c(0, 2.5), xtrans = phi_fun,
           v = xi_data,
           xticks = seq(1, 3.5, by = 0.5), yticks = seq(0, 2.5, by = 0.5))

# F: short generation times and individual variation
plot_panel(fc, "F", expression(rho[0]), expression(xi[ind]),
           xlim = c(0, 2.2), ylim = c(0, 10), h = xi_data,
           xticks = seq(0, 2, by = 0.5), yticks = seq(0, 10, by = 2))

dev.off()