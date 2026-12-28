# Rebuild from aggregate data alone, using only base R.
argv <- commandArgs(trailingOnly = TRUE)
src <- if (length(argv)) argv[1L] else "results"
out <- if (length(argv) > 1L) argv[2L] else "."
dir.create(out, showWarnings = FALSE, recursive = TRUE)
results <- read.csv(file.path(src, "observed.csv"))
clumps <- read.csv(file.path(src, "clumping.csv"))
stopifnot(nrow(results) == 24L, nrow(clumps) == 4L)
get_counts <- function(outcome_id) {
  d <- subset(results, outcome == outcome_id & PCs == 10 & subset == "founders")
  c <- subset(clumps, outcome == outcome_id)
  stopifnot(nrow(d) == 3L, nrow(c) == 2L)
  take <- function(kind) {
    r <- d[d$cutoff == kind, ]
    cl <- c[c$cutoff == kind, ]
    stopifnot(nrow(r) == 1L)
    raw <- c(r$exact, r$signals, r$selected)
    if (!nrow(cl)) return(raw)
    stopifnot(cl$raw == r$selected, cl$raw_exact == r$exact, cl$signals == r$signals)
    rbind(raw, c(cl$lead_exact, cl$signals, cl$lead))
  }
  rbind(take("support"), take("tutorial"), take("Bonferroni"))
}
draw <- function() {
  ink <- "#172F46"
  muted <- "#4F6678"
  teal <- "#00798C"
  coral <- "#B54B35"
  line <- "#DCE6ED"
  par(mar = rep(0, 4), bg = "white", family = "sans", xpd = NA)
  plot.new()
  plot.window(c(0, 104), c(-0.2, 15.9), xaxs = "i", yaxs = "i")
  starts <- c(31.5, 68)
  span <- 24
  text(0.7, 15.12, "Genome-wide selection", adj = 0, cex = 1.14, font = 2, col = ink)
  text(starts, 15.12, c("Planted SNPs recovered", "Planted among calls"),
       adj = 0, cex = 1.14, font = 2, col = ink)
  text(0.7, 14.28, "2,583 founders, 10 PCs", adj = 0, col = muted, cex = 0.94)
  for (x in starts) {
    text(x + c(0, 0.5, 1) * span, 14.28, c("0%", "50%", "100%"), col = muted, cex = 0.9)
  }
  for (j in 1:2) {
    counts <- get_counts(c("quant1", "qual1")[j])
    y0 <- c(13.13, 6.62)[j]
    ys <- y0 - 1:5 * 1.055
    rect(0.1, y0 - 0.44, 103.5, y0 + 0.44, border = NA, col = "#EDF3F7")
    text(0.7, y0, c("Quantitative trait", "Binary trait")[j], font = 2, cex = 1.02, adj = 0, col = ink)
    labels <- c("autoSelect", "PLINK", "PLINK + clumping", "PLINK", "PLINK + clumping")
    text(0.7, ys, labels, adj = 0, col = c(teal, rep(ink, 4)), cex = 0.96, font = c(2, 1, 1, 1, 1))
    text(28.6, ys, c("joint", expression(10^{-6}), expression(10^{-6}), "Bonf.", "Bonf."),
         adj = 1, col = muted, cex = 0.9)
    for (k in 1:2) {
      x <- starts[k]
      frac <- counts[, 1] / counts[, k + 1L]
      fill <- c(teal, rep(coral, 4))
      rect(x, ys - 0.174, x + span, ys + 0.174, col = "#E6EDF1", border = NA)
      segments(x + 0.5 * span, min(ys) - 0.34, x + 0.5 * span, max(ys) + 0.34, col = line, lwd = 0.75)
      rect(x, ys - 0.174, x + span * frac, ys + 0.174, col = fill, border = NA)
      text(x + span + 1.4, ys, sprintf("%d/%d", counts[, 1], counts[, k + 1L]),
           adj = 0, col = ink, cex = 0.97, font = c(2, 1, 1, 1, 1))
    }
  }
  segments(0.1, 0.69, 103.5, 0.69, col = line)
  text(0.7, 0.19, "1,910,654 SNPs.  Exact matches only.  Bonferroni threshold 0.05 / 1,910,654.  Clumping retains lead SNPs.",
       adj = 0, col = muted, cex = 0.88)
}
base <- file.path(out, "plink_gwas")
png(paste0(base, ".png"), width = 2180, height = 1340, res = 205, pointsize = 11, type = "cairo")
draw()
invisible(dev.off())
pdf(paste0(base, ".pdf"), width = 2180 / 205, height = 1340 / 205,
    pointsize = 11, useDingbats = FALSE)
draw()
invisible(dev.off())
