# Figure S12: Comparison between different estimation methods

# Load packages

library(readr)
library(scales)
library(cmdstanr)
library(glmmTMB)

# Load functions:

source("functions/generation_time.R")
source("functions/estimation_max_likelihood.R")
source("functions/estimation_bayes.R")

# Load data:

ebola_FT <- read_csv("data/ebola_FT.csv")

# Generation time distribution:

w <- get_generation_time(mean_si = 15.3/7, sd_si = 9.3/7)

# Maximum likelihood estimation:

res <- estimate_glmmTMB(
  I_incid = ebola_FT$IncData,
  si_dist = w,
  t_window = 7,
  level = 0.9
)

# Bayesian estimation

res_bayes <- estimate_bayes(
  I_incid = ebola_FT$IncData,
  si_dist = w
)

# Plot the results
graphics.off()

cairo_pdf(
  "figures/FigureS12.pdf",
  width = 8,
  height = 6.5,
  pointsize = 12,
  family = "sans"
)

op <- par(
  mfrow = c(3, 1),
  mar = c(2.2, 6.5, 2.1, 1),
  oma = c(0.3, 0.3, 3, 0.3),
  mgp = c(3.2, 0.7, 0),
  las = 1,
  cex = 1,
  cex.axis = 1,
  cex.lab = 13/12,
  cex.main = 14/12,
  tcl = -0.25,
  pty = "m",
  xpd = FALSE
)

# Panel A
plot(ebola_FT$weekNumber, ebola_FT$IncData, lwd=2, ylab="Incidence", xlab="",
     type='l', xaxt='n', cex.lab=1.2, cex.axis=1.2, main = "Ebola incidence in Freetown, Sierra Leone 2014-2015")
abline(v=c(32,44,47,51,58,65), col="darkgray", lty=2)
grid(NA,4, col="darkgray")
mtext("A", side=3, line=-2, adj=0.01, font=2, cex=1.2)

# Panel B
plot(res_bayes$Rt$t +31, res_bayes$Rt$Mean, type='l', lwd=2, col=alpha('red3',1/2),
     ylab = "Reproduction\nnumber", xlab="",
     ylim=c(min(res_bayes$Rt$low_Quantile), max(res_bayes$Rt$high_Quantile)),
     xlim=c(32,65), xaxt='n',yaxt='n', cex.lab=1.2, cex.axis=1.2, main = "Reproduction number")
x <- c(res_bayes$Rt$t +31, rev(res_bayes$Rt$t +31))
y <- c(res_bayes$Rt$low_Quantile, rev(res_bayes$Rt$high_Quantile))
axis(2, at=c(1,2))
polygon(x, y, col=alpha('red3',1/4), border=NA)

lines(res$Rt$t_end+31, res$Rt$Mean, type='l', lwd=2, col=alpha('blue3',1/2))
x <- c(res$Rt$t_end+31, rev(res$Rt$t_end+31))
y <- c(res$Rt$low_Quantile, rev(res$Rt$high_Quantile))
polygon(x, y, col=alpha('blue3',1/4), border=NA)

abline(v=c(32,44,47,51,58,65), col="darkgray", lty=2)
abline(h=c(0.5,1,1.5,2, 2.5), col="darkgray", lty=2)
abline(h=1, lwd=1.5, lty=2)

mtext("B", side=3, line=-2, adj=0.01, font=2, cex=1.2)

# Panel C
plot(res_bayes$disp$t+31, res_bayes$disp$Mean,
     ylim=c(0, max(c(res_bayes$disp$high_Quantile, res$overdisp$high_Quantile))),
     type='l', lwd=2, col=alpha('red3',1/2),
     ylab = "Overdispersion\nparameter", xlab="", xaxt="n", xlim=c(32,65),
     cex.lab=1.2, cex.axis=1.2, main = "Overdispersion parameter")
axis(
  1,
  at = c(32, 44, 47, 51, 58, 65),
  labels = c("10 Aug", "2 Nov", "23 Nov",
             "21 Dec", "8 Feb", "29 Mar"),
  cex.axis = 1,
  gap.axis = 0
)
x <- c(res_bayes$disp$t+31, rev(res_bayes$disp$t+31))
y <- c(res_bayes$disp$low_Quantile, rev(res_bayes$disp$high_Quantile))
polygon(x, y, col=alpha('red3',1/4), border=NA)
abline(v=c(32,44,47,51,58,65), col="darkgray", lty=2)
abline(h=c(0,10,30,50), col="darkgray", lty=2)
mtext("C", side=3, line=-2, adj=0.01, font=2, cex=1.2)

lines(res$overdisp$t_end+31, res$overdisp$Mean, lwd=2, col=alpha('blue3',1/2))
x <- c(res$overdisp$t_end+31, rev(res$overdisp$t_end+31))
y <- c(res$overdisp$high_Quantile, rev(res$overdisp$low_Quantile))
polygon(x, y, col=alpha('blue3',1/4), border=NA)

# Shared legend in the upper outer margin

omd <- par("omd")
plt <- par("plt")

# Horizontal centre of the plotting region
legend_x <- grconvertX(
  mean(plt[1:2]),
  from = "nfc",
  to = "user"
)

# Vertical centre of the upper outer margin
legend_y <- grconvertY(
  omd[4] + 0.5 * (1 - omd[4]),
  from = "ndc",
  to = "user"
)

legend(
  x = legend_x,
  y = legend_y,
  legend = c("Bayesian MCMC", "Maximum likelihood"),
  col = c("red3", "blue3"),
  lty = 1,
  lwd = 2.5,
  horiz = TRUE,
  xjust = 0.5,
  yjust = 0.5,
  bty = "o",
  bg = "white",
  box.col = "black",
  box.lwd = 1,
  xpd = NA,
  cex = 1.1,
  seg.len = 2.5
)

par(op)
dev.off()