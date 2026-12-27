# Figure S11: Ebola outbreak in Freetown, Sierra Leone
# Comparison of different time window lengths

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

res4 <- estimate_glmmTMB(ebola_FT$IncData, w, t_window = 4, level = 0.9)
res7 <- estimate_glmmTMB(ebola_FT$IncData, w, level = 0.9)
res14 <- estimate_glmmTMB(ebola_FT$IncData, w, t_window = 14, level = 0.9)

# Plotting

graphics.off()

pdf("figures/FigureS11.pdf",
    width = 8,
    height = 6,
    pointsize = 12)

par(
  mfrow = c(3, 1),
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
plot(res7$Rt$t_end+31, res7$Rt$Mean, type='l', lwd=2, col=alpha('red3',1/2),
     ylab = "", xlab="",
     ylim=c(min(res7$Rt$low_Quantile), max(res7$Rt$high_Quantile)),
     xlim=c(32,65), xaxt='n',yaxt='n', main = "Reproduction number")
mtext("Reproduction", side = 2,
      line = 5, cex = 1.1, las = 0)

mtext("number", side = 2,
      line = 3.5, cex = 1.1, las = 0)
x <- c(res7$Rt$t_end+31, rev(res7$Rt$t_end+31))
y <- c(res7$Rt$low_Quantile, rev(res7$Rt$high_Quantile))
axis(2, at=c(1,2))
polygon(x, y, col=alpha('red3',1/4), border=NA)

lines(res4$Rt$t_end+31, res4$Rt$Mean, lwd=2, col=alpha('blue3', 1/2))
x <- c(res4$Rt$t_end+31, rev(res4$Rt$t_end+31))
y <- c(res4$Rt$low_Quantile, rev(res4$Rt$high_Quantile))
polygon(x, y, col=alpha('blue3',1/4), border=NA)

lines(res14$Rt$t_end+31, res14$Rt$Mean, lwd=2, col=alpha('darkgreen', 1/2))
x <- c(res14$Rt$t_end+31, rev(res14$Rt$t_end+31))
y <- c(res14$Rt$low_Quantile, rev(res14$Rt$high_Quantile))
polygon(x, y, col=alpha('darkgreen',1/4), border=NA)

abline(v=c(32,44,51,58,65), col="darkgray", lty=2)
abline(h=c(0.5,1,1.5,2, 2.5), col="darkgray", lty=2)
abline(h=1, lwd=1.5, lty=2)

legend(
  "topright",
  title = "Time window",
  legend = c(4,7,14),
  col = c("blue3", "red3", "darkgreen"),
  lwd = 4,
  bg = "white",
  cex = 0.9,
  horiz = TRUE,
  inset = 0.02
)

mtext("B", side = 3, line = -1.5,
      adj = 0.01, font = 2, cex = 1.3)

# Panel C
plot(res7$overdisp$t_end+31, res7$overdisp$Mean, ylim=c(0,55),
     type='l', lwd=2, col=alpha('red3',1/2),
     ylab = expression(xi), xlab="", xaxt="n", xlim=c(32,65),
     main = "Individual variation in transmissibility")
x <- c(res7$overdisp$t_end+31, rev(res7$overdisp$t_end+31))
y <- c(res7$overdisp$high_Quantile, rev(res7$overdisp$low_Quantile))
polygon(x, y, col=alpha('red3',1/4), border=NA)

lines(res4$overdisp$t_end+31, res4$overdisp$Mean, lwd=2, col=alpha("blue3", 1/2))
for (i in list(2:22, 24:30)) {
  x <- res4$overdisp$t_end[i] + 31
  y <- c(res4$overdisp$high_Quantile[i], rev(res4$overdisp$low_Quantile[i]))
  polygon(c(x, rev(x)), y, col = alpha("blue3", 1/4), border = NA)
}

lines(res14$overdisp$t_end+31, res14$overdisp$Mean, lwd=2, col=alpha("darkgreen", 1/2))
x <- c(res14$overdisp$t_end+31, rev(res14$overdisp$t_end+31))
y <- c(res14$overdisp$high_Quantile, rev(res14$overdisp$low_Quantile))
polygon(x, y, col=alpha('darkgreen',1/4), border=NA)

axis(
  1,
  at = c(32, 44, 47, 51, 58, 65),
  labels = c("10 Aug", "2 Nov", "23 Nov",
             "21 Dec", "8 Feb", "29 Mar"),
  cex.axis = 1,
  gap.axis = 0
)

abline(v=c(32,44,51,58,65), col="darkgray", lty=2)
abline(h=c(0,10,30,50), col="darkgray", lty=2)
mtext("C", side = 3, line = -1.5,
      adj = 0.01, font = 2, cex = 1.3)

dev.off()