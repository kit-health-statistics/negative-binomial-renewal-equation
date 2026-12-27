# Figure S8: Individual variation in transmissibility and clustering of infection events

# Load functions

source("functions/panjer_recursion.R")

# Parameters

R <- 1

xi_c <- c(0.5, 1, 2, 10, 25)
xi_i <- c(0.5, 1, 2, 10, 25)

mu <- seq(0.5, 250, by = 0.5)

# Graphical settings

cols <- c(
  "purple3",
  "blue3",
  "darkgreen",
  "darkorange",
  "red3"
)

ltys <- c(1, 2, 3, 4, 1)

col_grid <- "darkgray"

# Plot Figure S8

cairo_pdf(
  "figures/FigureS8.pdf",
  width = 11,
  height = 8,
  pointsize = 12,
  family = "sans"
)

op <- par(
  mfrow = c(2, 3),
  oma = c(3, 3, 0.5, 0.5),
  mar = c(2.5, 3.5, 2.2, 0.7),
  mgp = c(2.8, 0.8, 0),
  las = 1,
  cex = 1,
  cex.axis = 1.0,
  cex.lab = 1.1,
  cex.main = 1.2,
  tcl = -0.25,
  pty = "s",
  xpd = FALSE
)

for (i in seq_along(xi_c)) {
  
  # Empty panel for the current xi_clust
  plot(
    mu, rep(0, length(mu)),
    type = "n",
    xlim = c(0, max(mu)),
    ylim = c(0, 0.15),
    xlab = "",
    ylab = "",
    main = ""
  )
  
  grid(col = col_grid, lty = 2)
  
  for (j in seq_along(xi_i)) {
    
    tv <- numeric(length(mu))
    
    for (k in seq_along(mu)) {
      
      o <- kmax_for(mu[k], R, xi_c[i], xi_i[j])
      
      # Aggregate the remaining probability mass
      # into a single upper tail category
      tv[k] <- 0.5 * (
        sum(abs(o$pmf - o$nb)) +
          abs(sum(o$nb) - sum(o$pmf))
      )
    }
    
    # Add curve for the current xi_ind
    lines(
      mu, tv,
      col = cols[j],
      lty = ltys[j],
      lwd = 2
    )
    
    if (max(tv) > 0.15) {
      warning("TV exceeds the plotting range.")
    }
  }
  
  # Panel title
  mtext(
    bquote(bold(xi[clust] == .(xi_c[i]))),
    side = 3,
    line = 0.4,
    cex = 1.3
  )
}


# Shared legend

plot.new()

legend(
  "center",
  title = expression(xi[ind]),
  legend = xi_i,
  col = cols,
  lty = ltys,
  lwd = 2,
  bty = "o",
  bg = "white",
  box.col = "black",
  box.lwd = 1,
  cex = 1.3,
  y.intersp = 1.4,
  seg.len = 3
)


# Shared axis labels

mtext(
  "Total variation distance",
  side = 2,
  outer = TRUE,
  line = 1,
  cex = 1.5,
  las = 0
)

mtext(
  expression(mu[t] == rho * Lambda[t]),
  side = 1,
  outer = TRUE,
  line = 1,
  cex = 1.2
)

par(op)
dev.off()