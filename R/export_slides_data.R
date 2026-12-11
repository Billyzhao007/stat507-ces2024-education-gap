# From the project root. The slide build consumes these tables, not R objects.
set.seed(507)
source("R/ces2024_setup_core.R")
course <- readRDS("results/ces2024_course_analysis.rds")
source("R/phi_evidence.R")
ev <- phi_evidence()
fa <- readRDS("results/framework_A.rds")
tip <- with(fa$tipping, phi[statistic == "apc" & value == 0])
adj <- subset(fa$adjusted, statistic == "apc" & grepl("^centred", prior))
# Worst case: the lowest phi any check allows, and the estimate there (tilt curve, interpolated on log phi).
worst_phi <- min(ev$lo)
worst_apc <- approx(log(fa$curve$phi), fa$curve$apc, xout = log(worst_phi))$y

out <- "slides/data"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
export <- function(name, tab) {
  # Preserve double precision across the R/Python boundary, including values
  # on either side of a rounding threshold. Missing evidence points stay empty.
  for (col in names(tab)[vapply(tab, is.double, logical(1))]) {
    x <- tab[[col]]
    tab[[col]] <- ifelse(is.na(x), NA_character_, sprintf("%.17g", x))
  }
  write.csv(tab, file.path(out, paste0(name, ".csv")), row.names = FALSE, na = "")
}
post <- ces[ces$tookpost == 2, ]
validated <- post[post$TS_g2024 %in% 1:6, ]
two_party <- validated[validated$CC24_410 %in% 1:2, ]
d <- s[s$domain, ]
# Completed pre-election interviews that YouGov matched against the 60,000 ACS targets (CES Guide 2024, pp. 11-16);
# the unmatched ones are not in the public file.
matching_pool <- 78247
n <- c(matching_pool, nrow(ces), nrow(post), sum(!is.na(post$TS_g2024)), nrow(validated), nrow(two_party), nrow(d))
flow <- data.frame(stage = c("Completed pre-election interviews", "Matched to an ACS target", "Completed post-election wave",
                             "Matched to voter file", "Validated as voted", "Reported Harris or Trump", "Analysis sample"),
                   n = n, kept_pct = c(NA, 100 * tail(n, -1) / head(n, -1)))
export("flow", flow)

# Estimates and endpoints are in percentage points in both plot tables.
rows <- function(tab, key) data.frame(statistic = tab$statistic, key = key,
  estimate = 100 * tab$estimate, lo = 100 * tab$lo, hi = 100 * tab$hi)
weighted <- do.call(rbind, lapply(c("primary", "alternative"), function(key) {
  rows(subset(course$boot_tab, weighting == course$labels[[key]]), key)
}))
groups <- c(apc = "All voters", apc_white = "White", apc_black = "Black", apc_hispanic = "Hispanic",
            apc_asian = "Asian", apc_other = "Other")
by_race <- subset(weighted, statistic %in% names(groups))
by_race$group <- unname(groups[by_race$statistic])
export("by_race", by_race)
stats <- c("topline_harris", "gap_raw", "apc")
changes <- rows(subset(course$diff_tab, difference == "alternative minus primary" & statistic %in% stats), "change")
export("sensitivity", rbind(subset(weighted, statistic %in% stats), changes))
export("br_fit", course$br_fit)
export("br_age", course$br_age)
export("phi_evidence", ev)
export("phi_curve", fa$curve[, c("phi", "apc")])

spec <- function(nm, col = "apc") course$spec_tab[course$spec_tab$specification == nm, col]
primary <- "+ area type (primary model)"
est <- 100 * course$est
apc_ci <- subset(weighted, key == "primary" & statistic == "apc")
apc_states <- subset(course$state_boot_tab, statistic == "apc")
# Scalars are unrounded, in presentation units (percent, points, millions, etc.).
numbers <- c(PopulationMillions = (b24$harris + b24$trump) / 1e6,
  Respondents = nrow(ces), UnmatchedPct = 100 * mean(is.na(post$TS_g2024)),
  HarrisPrimary = est["topline_harris", "primary"], HarrisAlternative = est["topline_harris", "alternative"],
  CertifiedHarris = 100 * cert_harris, AdjustedGap = est["apc", "primary"], AdjustedLo = apc_ci$lo,
  AdjustedHi = apc_ci$hi, WithoutArea = 100 * spec("+ age spline, gender"), RawGap = est["gap_raw", "primary"],
  FittedOutside = 100 * spec(primary, "binned_outside_fitted"), AgeOutside = 100 * spec(primary, "binned_outside_age"),
  LinearOutside = 100 * spec("primary with linear age", "binned_outside_age"),
  RicherLo = 100 * min(course$spec_tab$apc[8:10]), RicherHi = 100 * max(course$spec_tab$apc[8:10]),
  StateLo = 100 * apc_states$lo_states, StateHi = 100 * apc_states$hi_states,
  Replicates = course$B, PhiTip = tip, RelativeRepresentation = 1 / tip, PriorLo = 100 * adj$lo, PriorHi = 100 * adj$hi,
  PriorSD = fa$prior_sd, WorstPhi = worst_phi, WorstDelta = 100 * worst_apc)
for (i in seq_len(nrow(flow))) {
  numbers[paste0("FlowN", i)] <- flow$n[i]
  if (i > 1) numbers[paste0("FlowKept", i)] <- flow$kept_pct[i]
}
for (i in seq_along(stats)) {
  row <- changes[changes$statistic == stats[i], ]
  prefix <- c("HarrisShift", "RawShift", "AdjustedShift")[i]
  numbers[paste0(prefix, c("", "Lo", "Hi"))] <- unlist(row[c("estimate", "lo", "hi")])
}
export("numbers", data.frame(name = names(numbers), value = unname(numbers)))
