# Estimators shared by the course-scope analysis and the framework scripts: the primary model, the estimands under one
# weighting, the sensitivity tilts for selection on the vote that differs by education, and the recalibration of the
# supplied weight (adds vote24, turnout24 and born_again_yes to s). Source after R/ces2024_setup_core.R (needs s, wmean,
# prop and rake_ipf).
model_main <- trump ~ no_degree * race5 + splines::ns(age, 4) + female + urban
races <- levels(s$race5)

# Estimands under one weighting (same model and definitions as R/ces2024_main_analysis.R)
est_one <- function(d, w, model = model_main) {
  dd <- d[d$domain, ]; wd <- w[d$domain]
  nd <- dd$no_degree == 1; wh <- dd$race5 == "White"
  m <- !is.na(dd$urban)
  dd$.w <- wd / mean(wd[m])   # glm looks up weights in data, not in this function's frame
  fit <- suppressWarnings(glm(model, data = dd[m, ], weights = .w, family = quasibinomial()))
  d1 <- d0 <- dd[m, ]; d1$no_degree <- 1; d0$no_degree <- 0
  diffs <- predict(fit, d1, type = "response") - predict(fit, d0, type = "response")
  wm <- wd[m]; race_m <- dd$race5[m]
  c(n_domain = nrow(dd),
    topline_harris = 1 - wmean(dd$trump, wd),
    no_degree_share = wmean(nd, wd),
    trump_no_degree = wmean(dd$trump[nd], wd[nd]),
    trump_degree = wmean(dd$trump[!nd], wd[!nd]),
    gap_raw = wmean(dd$trump[nd], wd[nd]) - wmean(dd$trump[!nd], wd[!nd]),
    gap_white = wmean(dd$trump[nd & wh], wd[nd & wh]) - wmean(dd$trump[!nd & wh], wd[!nd & wh]),
    apc = wmean(diffs, wm),
    setNames(vapply(races, function(r) wmean(diffs[race_m == r], wm[race_m == r]), 0), paste0("apc_", tolower(races))),
    kish_deff = 1 + var(wd) / mean(wd)^2)
}

# After weighting, suppose Trump voters remain under-represented relative to Harris voters by an odds factor that is
# phi times larger among voters without a degree than among those with one. tilt() undoes that: it multiplies the
# weights of Trump voters by c * sqrt(phi) (no degree) or c / sqrt(phi) (degree), with c chosen to keep the weighted
# two-party split. phi = 1 leaves the weights unchanged.
tilt <- function(d, w, phi) {
  k <- d$domain; nd <- d$no_degree[k] == 1; tr <- d$trump[k] == 1; wk <- w[k]
  mult <- function(lc) ifelse(tr, exp(lc) * ifelse(nd, sqrt(phi), 1 / sqrt(phi)), 1)
  lc <- uniroot(function(lc) wmean(tr, wk * mult(lc)) - wmean(tr, wk), c(-3, 3), tol = 1e-12)$root
  w[k] <- wk * mult(lc)
  w
}

# The same tilt with each education group's weighted total held fixed as well: tilt() keeps only the two-party split,
# so the share of voters without a degree drifts with phi. If the two agree, that drift does not drive the results.
tilt_fixed_edu <- function(d, w, phi) {
  k <- d$domain; nd <- d$no_degree[k] == 1; tr <- d$trump[k] == 1; wk <- w[k]
  tot <- tapply(wk, nd, sum)
  mult <- function(lc) {
    m <- ifelse(tr, exp(lc) * ifelse(nd, sqrt(phi), 1 / sqrt(phi)), 1)
    m * (tot / tapply(wk * m, nd, sum))[as.character(nd)]
  }
  lc <- uniroot(function(lc) wmean(tr, wk * mult(lc)) - wmean(tr, wk), c(-3, 3), tol = 1e-12)$root
  w[k] <- wk * mult(lc)
  w
}

# Margins for recalibrating vvweight_post in the bootstrap, among respondents who have it (those matched to a voter
# record). They follow the variables the CES post-stratifies on (Guide): demographics, born-again status, 2020 and 2024
# presidential vote, turnout and state. Born-again is coded Yes against not Yes (2 matched respondents are missing it).
s$vote24 <- ifelse(s$CC24_410 %in% 1, "Harris", ifelse(s$CC24_410 %in% 2, "Trump", ifelse(s$CC24_410 %in% 3:8, "Other", "No vote reported")))
s$turnout24 <- ifelse(s$validated_voter, "Voted", "Did not vote")
s$born_again_yes <- ifelse(s$born_again == "Yes", "Yes", "Not yes")
matched <- !is.na(s$vvweight_post)
recal_vars <- c("age4", "sex", "educ6", "race5", "born_again_yes", "state", "vote20", "vote24", "turnout24")
targets_recal <- lapply(setNames(recal_vars, recal_vars), function(v) prop(tapply(s$vvweight_post[matched], s[[v]][matched], sum)))
# rakes a (resampled) data set's vvweight_post back to the full sample's weighted margins; unmatched rows stay NA
recal <- function(d) {
  k <- !is.na(d$vvweight_post)
  w <- d$vvweight_post
  w[k] <- rake_ipf(d[k, ], targets_recal, w = w[k])
  w
}
