# From the repository root, render the same calibration figure for pkgdown and LaTeX.
source_dir <- "benchmarks/holdout/results"
single <- read.csv(file.path(source_dir, "null_calibration.csv"))
pipeline <- read.csv(file.path(source_dir, "pipeline_null.csv"))
stopifnot(nrow(single) == 15L, nrow(pipeline) == 30L, all(single$nominal == 0.05),
          all(pipeline$nominal == 0.05), all(single$repetitions == 1000),
          all(pipeline$repetitions == 1000), all(table(pipeline$family, pipeline$folds) == 1))

display <- c(Gaussian = "Gaussian", Student = "Student t", Tobit = "Tobit",
             Gamma = "Gamma", inverse_Gaussian = "Inverse Gaussian",
             binomial = "Binomial", quasi_binomial = "Quasi-binomial",
             Poisson = "Poisson", quasi_Poisson = "Quasi-Poisson",
             NB2 = "Negative binomial", ZIP = "Zero-inflated Poisson",
             ZINB = "Zero-inflated NB", multinomial = "Multinomial",
             Dirichlet_multinomial = "Dirichlet-multinomial", Cox = "Cox")
ordered <- function(z, column) {
  z <- z[match(names(display), z$family), ]
  p <- 100 * cbind(value = z[[column]], lower = z$lower95, upper = z$upper95)
  stopifnot(!anyNA(p), min(p) >= 0, max(p) <= 8)
  p
}
sets <- list(ordered(single, "rate"),
             ordered(subset(pipeline, folds == 1L), "fwer"),
             ordered(subset(pipeline, folds == 3L), "fwer"))

draw <- function() {
  ink <- "#172E44"
  muted <- "#445D70"
  accent <- "#BD4429"
  cols <- c("#007987", "#3565A3", "#614498")
  heads <- c("A   Prespecified group", "B   Selection, one split", "C   Selection, three folds")
  par(mar = c(0, 0, 0, 0), family = "sans", xaxs = "i", yaxs = "i",
      lend = "round", fg = ink, col = ink)
  plot.new()
  plot.window(xlim = c(-9.3, 35.1), ylim = c(-1.6, 16.95))
  y <- 15:1
  abline(h = c(10.5, 8.5, 3.5, 1.5), col = "#E8EDF2", lwd = 0.8)
  text(-9.02, 16.36, "Outcome family", adj = 0, font = 2, cex = 0.99)
  text(-9.02, y, display, adj = 0, cex = 0.94)
  for (j in seq_along(sets)) {
    v <- sets[[j]]
    x <- 12 * (j - 1L)
    col <- cols[j]
    text(x + 5.2, 16.36, heads[j], font = 2, cex = 0.99, col = col)
    marks <- seq(0, 8, 2)
    segments(x + marks, 0.5, x + marks, 15.5, col = "#DFE6EC", lwd = 0.9)
    segments(x + 5, 0.5, x + 5, 15.5, col = accent, lwd = 1.3, lty = "22")
    lo <- x + v[, "lower"]
    hi <- x + v[, "upper"]
    segments(lo, y, hi, y, col = col, lwd = 1.45)
    segments(lo, y - 0.11, lo, y + 0.11, col = col, lwd = 1)
    segments(hi, y - 0.11, hi, y + 0.11, col = col, lwd = 1)
    points(x + v[, "value"], y, pch = 21, bg = col, col = "white", lwd = 0.65, cex = 1.16)
    text(x + 10.6, y, sprintf("%.1f%%", v[, "value"]), adj = 1,
         font = 2, col = col, cex = 0.90)
    text(x + marks, -0.02, marks, cex = 0.86, col = muted)
  }
  text(8, -1.05, "Simulations with a rejection (%) and 95% binomial intervals",
       cex = 0.95)
  segments(23.05, -1.03, 24.7, -1.03, lwd = 1.5, lty = "22", col = accent)
  text(25, -1.05, "5% nominal level", adj = 0, cex = 0.92, col = accent)
}

png("autoSelect/vignettes/figures/holdout_calibration.png", width = 9.6, height = 5.25,
    units = "in", res = 205, pointsize = 11, type = "cairo", bg = "white")
draw()
invisible(dev.off())
pdf("autoSelect-paper/source/figures/holdout_calibration.pdf", width = 9.6,
    height = 5.25, pointsize = 11, useDingbats = FALSE)
draw()
invisible(dev.off())
