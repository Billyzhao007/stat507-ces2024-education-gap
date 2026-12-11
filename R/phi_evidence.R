# The evidence on phi gathered by the framework scripts, in one table and one figure for the report and the slides.
# phi: ratio (no degree over degree) of the odds factor by which Trump voters remain under-represented after
# weighting; tilt() in R/ces2024_estimators.R. Reads results/framework_{A,B,C,E}.rds, so those scripts must have run.
phi_evidence <- function() {
  a <- readRDS("results/framework_A.rds")
  b <- readRDS("results/framework_B.rds")
  cc <- readRDS("results/framework_C.rds")
  e <- readRDS("results/framework_E.rds")
  b2 <- b$phi_tab[b$phi_tab$grouping == "zcta_state" & b$phi_tab$statistic == "gradient" &
                    b$phi_tab$weight == "primary" & b$phi_tab$allocation == "dasymetric", ]
  c1 <- cc$c1_extrap[cc$c1_extrap$timing == "Post-wave response lag", ]
  single <- e$bench[!grepl("^all ", e$bench$dropped), ]
  strongest <- single[which.max(abs(single$log_phi)), ]
  stopifnot(nrow(b2) == 1, nrow(c1) == 1)
  data.frame(
    source = c("CES against Pew and Catalist, 2012-2024", "Certified votes by ZIP-area education",
               "Late responders (post-election wave)", "Calibrating on political engagement",
               "As strong as the strongest weighting variable"),
    short = c("Other sources", "Certified votes", "Late responders", "Engagement", "Weighting variables"),
    point = c(NA, b2$phi_match, c1$phi_k3, NA, NA),
    lo = c(min(a$source_years$phi), b2$phi_lo, c1$phi_k3_lo, min(cc$phi_tab$lo), exp(-abs(strongest$log_phi))),
    hi = c(max(a$source_years$phi), b2$phi_hi, c1$phi_k3_hi, max(cc$phi_tab$hi), exp(abs(strongest$log_phi))),
    stringsAsFactors = FALSE)
}

# Horizontal intervals on a log axis, with the tipping point (APC = 0) marked. `tip`: phi at which the primary APC is 0.
# `curve` (optional; phi and apc, e.g. framework_A's): adds the primary APC at each phi tick on the top axis.
plot_phi_evidence <- function(ev, tip, labels = ev$short, xlim = c(0.5, 1.8), curve = NULL,
                              ticks = c(0.5, 0.625, 0.8, 1, 1.25, 1.6)) {
  y <- rev(seq_len(nrow(ev)))
  plot(NA, xlim = xlim, ylim = c(0.5, nrow(ev) + 0.5), log = "x", xaxt = "n", yaxt = "n", ylab = "",
       xlab = expression(paste(phi, ": how much more Trump voters without a degree are under-represented")))
  axis(1, at = ticks, labels = as.character(ticks))
  axis(2, at = y, labels = labels, las = 1, tick = FALSE)
  rect(xlim[1] / 2, 0, tip, nrow(ev) + 1, col = "grey90", border = NA)
  abline(v = 1, lty = 2, col = "grey50"); abline(v = tip, lwd = 2)
  if (is.null(curve)) {
    text(sqrt(xlim[1] * tip), (nrow(ev) + 1) / 2, expression(hat(Delta) < 0), cex = 0.9)
  } else {
    at <- ticks
    axis(3, at = at, labels = as.character(as.integer(round(100 * approx(log(curve$phi), curve$apc, xout = log(at), rule = 2)$y))))
    mtext(expression(paste(hat(Delta), " (points) at this ", phi)), side = 3, line = 2, cex = 0.8)
  }
  segments(ev$lo, y, ev$hi, y, lwd = 3)
  points(ev$point, y, pch = 16)
}
