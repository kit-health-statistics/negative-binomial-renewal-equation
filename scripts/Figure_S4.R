# Figure S4: Misspecification of the generation time distribution

# Load packages

library(glmmTMB)

# Simulation parameters

R <- 1

n_rep <- 1000
n_steps <- 80
initial_cases <- 100

# True generation time distribution

w <- EpiEstim::discr_si(
  1:50,
  mu = 6,
  sigma = 4
)

# Assumed generation time distributions

mean_list <- c(3, 4, 4.5, 5, 5.5, 6, 6.5, 7, 7.5, 8, 9)
sd_list <- c(2, 3, 4, 5, 6)

# Simulation and estimation
set.seed(123)

disp_data <- data.frame(
  matrix(
    NA,
    nrow = n_rep,
    ncol = length(mean_list) * length(sd_list)
  )
)

for (n in seq_len(n_rep)){
  generation_data <- data.frame(matrix(NA, nrow=1, ncol= length(mean_list) * length(sd_list) + 1))
  I <- initial_cases
  for (t in seq_len(n_steps)){
    generation <- c()
    Lambda_w <- 0
    Lambda_w <- sum(w[seq_len(length(I))]*I[seq(length(I),1)], na.rm = TRUE)
    if (Lambda_w == 0){
      new_infections <- 0
    }
    else{
      new_infections <- rpois(1, lambda = R*Lambda_w)
    }
    generation <- c(generation,new_infections)
    for (i in 1:length(mean_list)){
      for (j in 1:length(sd_list)){
        v <- EpiEstim::discr_si(1:50, mu=mean_list[i], sigma = sd_list[j])
        Lambda_v <- 0
        Lambda_v <- sum(v[seq_len(length(I))]*I[seq(length(I),1)], na.rm = TRUE)
        generation <- c(generation, Lambda_v)
      }
    }
    generation_data <- rbind(generation_data, generation)
    I <- c(I, new_infections)
  }
  generation_data <- generation_data[-1,]
  
  disp_list <- c()
  for (i in 2:ncol(generation_data)){
    glm_data <- data.frame(incidence = generation_data[,1], lambda = generation_data[,i])
    glm_data <- glm_data[glm_data$lambda > 0,]
    
    fit <- glmmTMB(incidence ~ 1 + offset(log(lambda)), data = glm_data, family = nbinom1())
    disp <- summary(fit)$sigma
    disp_list <- c(disp_list, disp)
  }
  disp_data[n,] <- disp_list
  print(n)
}

disp <- data.frame(matrix(NA, nrow = length(mean_list), ncol = length(sd_list)))
n <- 1
for (i in 1:length(mean_list)){
  for (j in 1:length(sd_list)){
    disp[i,j] <- mean(disp_data[,n])
    n <- n+1
  }
}

# Plot the results

# Graphical settings

cols <- c("purple3", "blue3", "darkgreen",
          "darkorange3", "red3")

ltys <- c(1, 1, 1, 1, 1)

col_grid <- adjustcolor("darkgrey", alpha.f = 0.6)

y_ticks <- pretty(c(0, max(disp)), n = 6)
ymax <- max(y_ticks)

# PDF export
graphics.off()
cairo_pdf(
  "figures/FigureS4.pdf",
  width = 8,
  height = 8,
  pointsize = 12,
  family = "sans"
)

op <- par(
  mfrow = c(1, 1),
  mar = c(4, 4.5, 1, 0.8),
  oma = c(0, 0, 3.5, 0),
  mgp = c(2.8, 0.8, 0),
  las = 1,
  cex = 1,
  cex.axis = 1.1,
  cex.lab = 1.3,
  tcl = -0.25,
  pty = "s",
  xpd = FALSE
)

# Plot

plot(
  mean_list, disp[, 1],
  type = "n",
  xlab = "Mean of assumed GTD",
  ylab = expression("Mean estimated overdispersion " * hat(xi)),
  ylim = c(0, ymax),
  xaxt = "n",
  yaxt = "n"
)

# Grid
abline(
  v = 3:9,
  h = y_ticks,
  col = col_grid,
  lty = 2,
  lwd = 0.8
)

axis(1, at = 3:9)
axis(2, at = y_ticks)

# True mean of the generation time distribution
abline(v = 6, col = "gray40", lty = 3, lwd = 1.5)

# Curves for the different standard deviations
for (j in seq_along(sd_list)) {
  
  lines(
    mean_list, disp[, j],
    col = cols[j],
    lty = ltys[j],
    lwd = 2
  )
}

# Highlight the true generation time distribution
points(
  6,
  disp[which(mean_list == 6), which(sd_list == 4)],
  pch = 16,
  cex = 1.3,
  col = "darkgreen"
)

box()

# Shared legend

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

legend(
  x = legend_x,
  y = legend_y,
  title = "Standard deviation of assumed GTD",
  legend = sd_list,
  col = cols,
  lty = c(1, 1, 1, 1, 1),
  lwd = 2,
  horiz = TRUE,
  xjust = 0.5,
  yjust = 0.5,
  bty = "o",
  bg = "white",
  box.col = "black",
  xpd = NA,
  cex = 1.1
)

par(op)
dev.off()
