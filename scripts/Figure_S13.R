# Figure S13: NegBin-Q model for Ebola outbreak in Freetown, Sierra Leone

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

# Maximum likelihood estimation:

res2 <- estimate_glmmTMB_NB2(ebola_FT$IncData, w)

# Plot the results
## ---------------- Graphical settings ----------------

col_est  <- adjustcolor("red3", alpha.f = 0.5)
col_ci   <- adjustcolor("red3", alpha.f = 0.25)
col_grid <- "darkgrey"

# Common x-axis
xlim <- range(ebola_FT$weekNumber)

date_ticks <- c(32, 44, 47, 51, 58, 65)

date_labels <- c(
  "10 Aug", "2 Nov", "23 Nov",
  "21 Dec", "8 Feb", "29 Mar"
)

# Time points of the estimates
x_R <- ebola_FT$weekNumber[res2$Rt$t_end]
x_psi <- ebola_FT$weekNumber[res2$overdisp$t_end]


## ---------------- PDF export ----------------
graphics.off()
cairo_pdf(
  "figures/FigureS13.pdf",
  width = 8,
  height = 6,
  pointsize = 12,
  family = "sans"
)

op <- par(
  mfrow = c(3, 1),
  mar = c(1.5, 6.5, 2.1, 0.8),
  oma = c(1.5, 0.3, 0.2, 0.3),
  mgp = c(3.5, 0.7, 0),
  las = 1,
  cex = 1,
  cex.axis = 1,
  cex.lab = 13/12,
  cex.main = 14/12,
  tcl = -0.25,
  pty = "m",
  xpd = FALSE
)


## ---------------- Panel A: Incidence ----------------

plot(
  ebola_FT$weekNumber,
  ebola_FT$IncData,
  type = "n",
  ylab = "Incidence",
  xlab = "",
  xlim = xlim,
  ylim = c(0, 250),
  xaxt = "n",
  yaxt = "n",
  main = "Ebola incidence in Freetown, Sierra Leone 2014\u20132015"
)

# Grid
abline(
  v = date_ticks,
  h = seq(0, 250, by = 50),
  col = col_grid,
  lty = 3
)

axis(2, at = seq(0, 250, by = 50))

lines(
  ebola_FT$weekNumber,
  ebola_FT$IncData,
  col = "black",
  lwd = 2
)

mtext("A", side = 3, line = -1.5,
      adj = 0.01, font = 2, cex = 1.3)

box()


## ---------------- Panel B: Reproduction number ----------------

ylim_R <- range(
  c(1, res2$Rt$low_Quantile, res2$Rt$high_Quantile),
  finite = TRUE
)

y_ticks_R <- pretty(ylim_R, n = 5)

plot(
  x_R, res2$Rt$Mean,
  type = "n",
  ylab = "Reproduction\nnumber",
  xlab = "",
  xlim = xlim,
  ylim = ylim_R,
  xaxt = "n",
  yaxt = "n",
  main = "Reproduction number"
)

# Grid
abline(
  v = date_ticks,
  h = y_ticks_R,
  col = col_grid,
  lty = 2
)

axis(2, at = y_ticks_R)

# Confidence interval
polygon(
  x = c(x_R, rev(x_R)),
  y = c(res2$Rt$low_Quantile,
        rev(res2$Rt$high_Quantile)),
  col = col_ci,
  border = NA
)

# Point estimates
lines(
  x_R, res2$Rt$Mean,
  col = col_est,
  lwd = 2
)

# Reference lines
abline(h = 1, col = "black", lty = 2, lwd = 1.5)
abline(v = 47, col = "black", lty = 2, lwd = 1.5)

mtext("B", side = 3, line = -1.5,
      adj = 0.01, font = 2, cex = 1.3)

box()


## ---------------- Panel C: Overdispersion ----------------

ylim_psi <- c(0.001, 5)

y_ticks_psi <- c(0.001, 0.01, 0.1, 1)

plot(
  x_psi, res2$overdisp$Mean,
  type = "n",
  log = "y",
  ylab = expression(Var(epsilon[t]) == psi),
  xlab = "",
  xlim = xlim,
  ylim = ylim_psi,
  xaxt = "n",
  yaxt = "n",
  main = "Unstructured temporal variation in transmissibility"
)

# Grid
abline(
  v = date_ticks,
  h = y_ticks_psi,
  col = col_grid,
  lty = 2
)

axis(
  2,
  at = y_ticks_psi,
  labels = c("0.001", "0.01", "0.1", "1")
)

# Confidence interval
polygon(
  x = c(x_psi, rev(x_psi)),
  y = c(res2$overdisp$low_Quantile,
        rev(res2$overdisp$high_Quantile)),
  col = col_ci,
  border = NA
)

# Point estimates
lines(
  x_psi, res2$overdisp$Mean,
  col = col_est,
  lwd = 2
)

# Vertical reference line
abline(v = 47, col = "black", lty = 2, lwd = 1.5)

# Shared date axis
axis(
  1,
  at = date_ticks,
  labels = date_labels
)

mtext("C", side = 3, line = -1.5,
      adj = 0.01, font = 2, cex = 1.3)

box()

par(op)
dev.off()