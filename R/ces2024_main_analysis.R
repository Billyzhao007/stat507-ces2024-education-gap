# Main analysis: the education gap in the 2024 presidential vote among validated Harris/Trump voters in the CES 2024
# opt-in panel, under fifteen weightings, judged against the certified national result (topline) and five other
# estimates of the education gap (Pew validated voters, the Edison/NEP exit poll, AP VoteCast, the ANES 2024 Time
# Series, Catalist's voter-file model); the recalled 2020 vote of each education group is compared with the ANES.
# Run from the repo root after R/external_benchmarks_2024.R: Rscript R/ces2024_main_analysis.R
# (about 30 to 60 minutes; the bootstrap uses up to 6 cores)
set.seed(507)
source("R/ces2024_setup.R")
suppressPackageStartupMessages(library(parallel))

out_file <- "results/ces2024_main_analysis_output.txt"
rds_file <- "results/ces2024_main_results.rds"
fig_dir <- "results/figures"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
B <- 500
n_cores <- min(6, max(1, detectCores() - 1))

md_table <- function(df, digits = 4) {
  df[] <- lapply(df, function(x) if (is.numeric(x)) format(round(x, digits), big.mark = ",") else as.character(x))
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}
out <- character()
emit <- function(...) out <<- c(out, ...)

# Other published estimates, as two-party Trump shares (no degree, degree); no standard errors are published.
# Edison Research / National Election Pool exit poll, reported by Inside Higher Ed (Nov 8, 2024):
#   graduates Harris 55, Trump 42; non-graduates Harris 42, Trump 56; white non-graduates Harris 32, Trump 66.
# AP VoteCast, reported by K. Bowman (AEI / Forbes, Nov 12, 2024): degree Harris 56, Trump 42; no degree Trump 55, Harris 43.
# White voters in the same exit poll: non-graduates Trump 66, Harris 32; graduates Harris ahead by 7 points, which is a
# two-party Trump share of (1 - 0.07 / 0.97) / 2 if 3% voted for others.
exit_white_gap <- 66 / 98 - (1 - 0.07 / 0.97) / 2
# ANES 2024 Time Series (self-reported turnout and vote, design-based se) from R/external_benchmarks_2024.R, with its
# full-sample weight and with that weight raked to certified 2020 and 2024 votes.
ext <- readRDS("results/external_benchmarks_2024.rds")
anes_bench <- list("ANES 2024" = ext$anes_full, "ANES 2024, raked to certified votes" = ext$anes_rk2024)
anes_stat <- function(stat, col = "estimate") vapply(anes_bench, function(a) a[stat, col], 0)
# Catalist is a voter-file model, not a survey of its own; see the paper for what that implies for these figures.
other_bench <- data.frame(source = c("Pew validated voters", "Edison/NEP exit poll", "AP VoteCast", names(anes_bench), "Catalist"),
                          trump_no_degree = c(pew_trump_2p[["no_degree"]], 56 / 98, 55 / 98, anes_stat("trump_no_degree"), catalist_2024[["no_degree"]]),
                          trump_degree = c(pew_trump_2p[["degree"]], 42 / 97, 42 / 98, anes_stat("trump_degree"), catalist_2024[["degree"]]),
                          gap_se = c(pew_gap_se, NA, NA, anes_stat("gap_raw", "se"), NA),
                          gap_white = c(pew_race_gap[["White"]], exit_white_gap, NA, anes_stat("gap_white"),
                                        catalist_2024[["white_no_degree"]] - catalist_2024[["white_degree"]]),
                          gap_white_se = c(pew_white_gap_se, NA, NA, anes_stat("gap_white", "se"), NA), row.names = NULL) %>%
  mutate(gap = trump_no_degree - trump_degree, .after = trump_degree)

# ---- Weights ----
W <- make_weights(s)
d_check <- rake(svydesign(ids = ~1, weights = ~1, data = s), list(~age4, ~sex, ~educ6, ~race5, ~state, ~vote20),
                lapply(names(targets_v20), function(v) setNames(data.frame(names(targets_v20[[v]]), targets_v20[[v]] * nrow(s)),
                                                                 c(v, "Freq"))),
                control = list(maxit = 100, epsilon = 1e-7))
ipf_vs_survey <- max(abs(W$demo_v20 - weights(d_check) / mean(weights(d_check))))
stopifnot(ipf_vs_survey < 1e-3)

# ---- Estimands under one weighting ----
# Primary model: education comparison allowed to differ by race, age as a natural spline (chosen by AIC and
# cross-validated log score below); the estimand is the average predictive comparison over the domain.
model_main <- trump ~ no_degree * race5 + splines::ns(age, 4) + female + urban
# Recalled 2020 vote within groups of the domain: its distribution and the 2024 Trump share within each recalled vote,
# for the groups of the ANES tables in R/external_benchmarks_2024.R
v20_groups <- list(all = quote(TRUE), nd = quote(no_degree == 1), deg = quote(no_degree == 0),
                   wnd = quote(race5 == "White" & no_degree == 1), wdeg = quote(race5 == "White" & no_degree == 0))
v20_labels <- c(all = "All", nd = "No degree", deg = "Degree", wnd = "White, no degree", wdeg = "White, degree")
v20_levels <- c("Biden", "Trump", "Other", "Did not vote")
v20_stats <- function(dd, wd) {
  out <- numeric()
  for (g in names(v20_groups)) {
    gi <- rep_len(eval(v20_groups[[g]], dd), nrow(dd))
    for (v in v20_levels) {
      gv <- gi & dd$vote20 == v
      out[paste0("v20share_", g, "_", v)] <- sum(wd[gv]) / sum(wd[gi])
      out[paste0("v20trump_", g, "_", v)] <- wmean(dd$trump[gv], wd[gv])
    }
  }
  out
}
estimate <- function(d, w) {
  dd <- d[d$domain, ]; wd <- w[d$domain]
  nd <- dd$no_degree == 1; wh <- dd$race5 == "White"
  m <- !is.na(dd$urban)
  dd$.w <- wd / mean(wd[m])   # glm looks up weights in data, not in this function's frame
  fit <- suppressWarnings(glm(model_main, data = dd[m, ], weights = .w, family = quasibinomial()))
  d1 <- d0 <- dd[m, ]; d1$no_degree <- 1; d0$no_degree <- 0
  diffs <- predict(fit, d1, type = "response") - predict(fit, d0, type = "response")
  wm <- wd[m]; race_m <- dd$race5[m]
  gap_in <- function(g) wmean(dd$trump[nd & g], wd[nd & g]) - wmean(dd$trump[!nd & g], wd[!nd & g])
  # other comparisons, for which Pew publishes estimates (pew_other)
  tr_diff <- function(a, b) wmean(dd$trump[a], wd[a]) - wmean(dd$trump[b], wd[b])
  c(topline_harris = 1 - wmean(dd$trump, wd),
    no_degree_share = wmean(nd, wd),
    trump_no_degree = wmean(dd$trump[nd], wd[nd]),
    trump_degree = wmean(dd$trump[!nd], wd[!nd]),
    gap_raw = wmean(dd$trump[nd], wd[nd]) - wmean(dd$trump[!nd], wd[!nd]),
    gap_white = gap_in(wh),
    gap_black = gap_in(dd$race5 == "Black"),
    gap_hispanic = gap_in(dd$race5 == "Hispanic"),
    trump_white_no_degree = wmean(dd$trump[nd & wh], wd[nd & wh]),
    trump_white_degree = wmean(dd$trump[!nd & wh], wd[!nd & wh]),
    gap_men_women = tr_diff(dd$female == 0, dd$female == 1),
    gap_age50 = tr_diff(dd$age >= 50, dd$age < 50),
    gap_white_black = tr_diff(wh, dd$race5 == "Black"),
    gap_white_hispanic = tr_diff(wh, dd$race5 == "Hispanic"),
    gap_white_asian = tr_diff(wh, dd$race5 == "Asian"),
    gap_rural_city = tr_diff(dd$urban %in% "Rural", dd$urban %in% "City"),
    apc = wmean(diffs, wm),
    apc_white = wmean(diffs[race_m == "White"], wm[race_m == "White"]),
    apc_black = wmean(diffs[race_m == "Black"], wm[race_m == "Black"]),
    apc_hispanic = wmean(diffs[race_m == "Hispanic"], wm[race_m == "Hispanic"]),
    v20_stats(dd, wd),
    setNames(coef(fit), paste0("b_", names(coef(fit)))))
}
est <- sapply(W, estimate, d = s)

# ---- Bootstrap: resample adult citizens, re-rake to the same targets, redraw the Pew benchmark, recompute ----
# W8 to W11 take bootstrap replicate b of their recalled-2020-vote targets (ANES, GSS) in replicate b. New draws come
# after the existing ones in a replicate, so that adding weightings does not change the results of the others.
stopifnot(vapply(anes_v20_targets, function(x) ncol(x$draws) == B, TRUE), vapply(adult_v20_targets, function(x) ncol(x$draws) == B, TRUE))
boot_seeds <- sample.int(.Machine$integer.max, B)
boot_one <- function(b) {
  set.seed(boot_seeds[b])
  sb <- s[sample.int(nrow(s), replace = TRUE), ]
  pew_b <- setNames(rnorm(2, pew_trump_2p, pew_se), names(pew_trump_2p))
  anes_b <- lapply(anes_v20_targets, function(x) x$draws[, b])
  adult_b <- lapply(adult_v20_targets, function(x) x$draws[, b])
  white20_b <- draw_published_2020()
  sapply(make_weights(sb, pew = pew_b, anes_v20 = anes_b, adult = adult_b, white20 = white20_b), estimate, d = sb)
}
t0 <- Sys.time()
boot <- mclapply(seq_len(B), boot_one, mc.cores = n_cores)
stopifnot(all(vapply(boot, is.matrix, TRUE)))
boot <- simplify2array(boot)                      # statistic x scheme x replicate
boot_secs <- as.numeric(Sys.time() - t0, units = "secs")
boot_se <- apply(boot, 1:2, sd)
boot_lo <- apply(boot, 1:2, quantile, 0.025)
boot_hi <- apply(boot, 1:2, quantile, 0.975)

# ---- Sample flow and missingness ----
post <- ces %>% filter(tookpost == 2)
flow <- data.frame(step = c("CES 2024 Common Content respondents", "completed the post-election wave (tookpost)",
                            "+ citizen, Man/Woman, answered 2020 vote recall (raking sample: adult citizens)",
                            "+ validated 2024 general-election voter (TS_g2024 1-6)",
                            "+ answered the presidential vote question (CC24_410)",
                            "+ reported Harris or Trump (analysis domain)",
                            "+ urbancity is City/Suburb/Town/Rural (model sample)"),
                   n = c(nrow(ces), nrow(post), nrow(s), sum(s$validated_voter),
                         sum(s$validated_voter & !is.na(s$CC24_410)), sum(s$domain), sum(s$domain & !is.na(s$urban))))
vv <- s %>% filter(validated_voter)
miss <- data.frame(variable = c("CC24_410 (presidential vote)", "educ", "birthyr", "gender4", "race / hispanic",
                                "urbancity (Other or missing)", "vvweight_post"),
                   pct_missing = 100 * c(mean(is.na(vv$CC24_410)), mean(is.na(vv$educ)), mean(is.na(vv$birthyr)),
                                         mean(is.na(vv$gender4)), mean(is.na(vv$race) | is.na(vv$hispanic)),
                                         mean(is.na(vv$urban)), mean(is.na(vv$vvweight_post))))
excluded <- data.frame(reason = c("gender4 Non-binary / Other (post-wave citizens)", "cit1 not Yes (post wave)",
                                  "presvote20post missing (post-wave citizens)"),
                       n = c(sum(post$cit1 == 1 & post$gender4 %in% 3:4, na.rm = TRUE), sum(post$cit1 != 1 | is.na(post$cit1)),
                             sum(post$cit1 == 1 & post$gender4 %in% 1:2 & is.na(post$presvote20post), na.rm = TRUE)))

# ---- Descriptive table of the analysis domain (unweighted n, CES-weighted shares and Trump two-party share) ----
dom <- s %>% filter(domain) %>% mutate(w = vvweight_post,
                                       degree = ifelse(no_degree == 1, "No four-year degree", "Four-year degree or more"),
                                       age4f = as.character(age4), urbanf = ifelse(is.na(urban), "Other / missing", as.character(urban)))
describe <- function(var, label) {
  dom %>% group_by(level = .data[[var]]) %>%
    summarise(n = n(), pct_weighted = 100 * sum(w), trump_2p_weighted = 100 * sum(w * trump) / sum(w), .groups = "drop") %>%
    mutate(variable = label, pct_weighted = pct_weighted / sum(dom$w), level = as.character(level)) %>%
    select(variable, level, n, pct_weighted, trump_2p_weighted)
}
desc <- bind_rows(describe("degree", "education"), describe("age4f", "age"), describe("sex", "sex"),
                  describe("race5", "race/ethnicity"), describe("urbanf", "area type"))

# ---- Primary model: survey-weighted logistic regression with the CES weights ----
dm <- s %>% filter(domain, !is.na(urban))
des_ces <- svydesign(ids = ~1, weights = ~vvweight_post, data = dm)
fit_ces <- svyglm(model_main, design = des_ces, family = quasibinomial())
coef_tab <- data.frame(term = names(coef(fit_ces)), estimate = coef(fit_ces), se_svyglm = SE(fit_ces),
                       se_bootstrap = boot_se[paste0("b_", names(coef(fit_ces))), "ces"],
                       odds_ratio = exp(coef(fit_ces)), row.names = NULL)
# log-odds education difference by race: beta_no_degree + interaction
race_lor <- sapply(levels(dm$race5), function(r) {
  nm <- c("no_degree", if (r != "White") paste0("no_degree:race5", r))
  g <- setNames(rep(1, length(nm)), nm)
  c(estimate = sum(coef(fit_ces)[nm]), se = sqrt(drop(t(g) %*% vcov(fit_ces)[nm, nm] %*% g)))
})
p_hat <- fitted(fit_ces)

# ---- Diagnostics ----
# (1) weighted binned residuals against the fitted probability and against age (Lecture 5)
binned <- function(x, y, p, w, nbins = floor(sqrt(length(x)))) {
  grp <- integer(length(x)); grp[order(x)] <- cut(seq_along(x), nbins, labels = FALSE)
  sw <- tapply(w, grp, sum)
  data.frame(x = tapply(w * x, grp, sum) / sw, rbar = tapply(w * (y - p), grp, sum) / sw,
             se = sqrt(tapply(w^2 * p * (1 - p), grp, sum)) / sw)
}
outside <- function(br) mean(abs(br$rbar) > 2 * br$se)
br_fit <- binned(p_hat, dm$trump, p_hat, dm$vvweight_post)
br_age <- binned(dm$age, dm$trump, p_hat, dm$vvweight_post)

# (2) specification: APC, binned-residual misfit, unweighted AIC and 5-fold cross-validated log score (CES weights)
specs <- list("age linear" = trump ~ no_degree + age10 + female + race5 + urban,
              "age in 4 groups" = trump ~ no_degree + age4 + female + race5 + urban,
              "age spline" = trump ~ no_degree + splines::ns(age, 4) + female + race5 + urban,
              "age in 4 groups, education x race" = trump ~ no_degree * race5 + age4 + female + urban,
              "age spline, education x race (primary)" = model_main)
dm$.w <- dm$vvweight_post / mean(dm$vvweight_post)
folds <- sample(rep(1:5, length.out = nrow(dm)))
spec_tab <- do.call(rbind, lapply(names(specs), function(nm) {
  f <- suppressWarnings(glm(specs[[nm]], data = dm, weights = .w, family = quasibinomial()))
  d1 <- d0 <- dm; d1$no_degree <- 1; d0$no_degree <- 0
  p <- fitted(f)
  ls <- sum(vapply(1:5, function(k) {
    g <- suppressWarnings(glm(specs[[nm]], data = dm[folds != k, ], weights = .w, family = quasibinomial()))
    te <- dm[folds == k, ]; pk <- predict(g, te, type = "response")
    sum(te$.w * (te$trump * log(pk) + (1 - te$trump) * log(1 - pk)))
  }, 0)) / sum(dm$.w)
  data.frame(specification = nm, parameters = length(coef(f)),
             apc = wmean(predict(f, d1, type = "response") - predict(f, d0, type = "response"), dm$.w),
             binned_outside_fitted = outside(binned(p, dm$trump, p, dm$.w)),
             binned_outside_age = outside(binned(dm$age, dm$trump, p, dm$.w)),
             aic_unweighted = AIC(glm(specs[[nm]], data = dm, family = binomial())), cv_log_score = ls)
}))

# (3) the education comparison by race: raw gaps and model-based comparisons under the CES weights
raw_by_race <- sapply(split(dm, dm$race5), function(g) wmean(g$trump[g$no_degree == 1], g$vvweight_post[g$no_degree == 1]) -
                        wmean(g$trump[g$no_degree == 0], g$vvweight_post[g$no_degree == 0]))
by_race <- data.frame(race = levels(dm$race5), n = as.vector(table(dm$race5)), raw_gap = raw_by_race,
                      log_odds_difference = race_lor["estimate", ], se = race_lor["se", ], row.names = NULL)

# (4) Meng (2018): accuracy of the topline expressed as the size of a simple random sample with the same error
n_dom <- sum(s$domain)
f_frac <- n_dom / (b24$harris + b24$trump)
k3 <- c("unweighted", "demo", "demo_v20")
meng <- data.frame(scheme = schemes[k3], error = est["topline_harris", k3] - cert_harris) %>%
  mutate(srs_equivalent_n = cert_harris * (1 - cert_harris) / error^2,
         data_defect_correlation = error / (sqrt(cert_harris * (1 - cert_harris)) * sqrt((1 - f_frac) / f_frac)))

# (5) CES Guide p. 25 check: vvweight_post vote by education among all validated voters who reported a vote
guide_check <- ces %>% filter(tookpost == 2, TS_g2024 %in% 1:6, CC24_410 %in% 1:8, !is.na(vvweight_post)) %>%
  mutate(group = c("High school or less", "High school or less", "Some college/assoc. degree", "Some college/assoc. degree",
                   "College graduate", "Postgraduate study")[educ]) %>%
  group_by(group) %>%
  summarise(harris = 100 * sum(vvweight_post * (CC24_410 == 1)) / sum(vvweight_post),
            trump = 100 * sum(vvweight_post * (CC24_410 == 2)) / sum(vvweight_post), .groups = "drop") %>%
  mutate(guide_harris = c("College graduate" = 51, "High school or less" = 41, "Postgraduate study" = 60,
                          "Some college/assoc. degree" = 47)[group],
         guide_trump = c("College graduate" = 47, "High school or less" = 57, "Postgraduate study" = 37,
                         "Some college/assoc. degree" = 50)[group])

# (6) the other official CES weight (adults, both waves) for the benchmarked quantities
est_commonpost <- estimate(s, s$commonpostweight)

# ---- Recalled 2020 vote by group: CES weightings vs the ANES raked to certified 2020 and 2024 votes ----
anes_tr <- ext$anes_transitions_rk2024
v20_keys <- expand.grid(v = v20_levels, g = names(v20_groups), stringsAsFactors = FALSE)
v20_cmp <- c("demo_v20_cal", "ces", "pums_v20_cal", "pums_cps", "pums_cps_v20", "pums_cps_v20w")
v20_tab <- function(kind, anes_col) {
  rows <- paste0("v20", kind, "_", v20_keys$g, "_", v20_keys$v)
  a <- anes_tr[match(paste(v20_labels[v20_keys$g], v20_keys$v), paste(anes_tr$group, anes_tr$vote20)), ]
  data.frame(group = v20_labels[v20_keys$g], vote20 = v20_keys$v, anes = a[[anes_col]],
             anes_se = a[[paste0(anes_col, "_se")]], est[rows, v20_cmp], se_ces = boot_se[rows, "ces"], row.names = NULL)
}
v20_share_tab <- v20_tab("share", "share")
v20_trump_tab <- v20_tab("trump", "trump_2p")
# CES minus ANES in a group's Trump share = composition (CES minus ANES recalled-vote shares, at the mean of the two
# Trump shares within each recalled vote) + within (CES minus ANES Trump share within each recalled vote, at the mean of
# the two recalled-vote shares), the symmetric decomposition of Kitagawa (1955)
group_stat <- c(wdeg = "trump_white_degree", wnd = "trump_white_no_degree", deg = "trump_degree", nd = "trump_no_degree")
decomp <- bind_rows(lapply(names(group_stat), function(g) {
  a <- anes_tr[anes_tr$group == v20_labels[[g]], ]
  a <- a[match(v20_levels, a$vote20), ]
  bind_rows(lapply(v20_cmp, function(k) {
    sc <- est[paste0("v20share_", g, "_", v20_levels), k]
    tc <- est[paste0("v20trump_", g, "_", v20_levels), k]
    data.frame(group = v20_labels[[g]], weighting = k, ces = sum(sc * tc), anes = sum(a$share * a$trump_2p),
               difference = sum(sc * tc) - sum(a$share * a$trump_2p),
               difference_se = sqrt(boot_se[group_stat[[g]], k]^2 + ext$anes_rk2024[group_stat[[g]], "se"]^2),
               composition = sum((sc - a$share) * (tc + a$trump_2p) / 2), within_vote20 = sum((sc + a$share) / 2 * (tc - a$trump_2p)))
  }))
}))

# ---- Figures ----
short <- c("W0 Unweighted", "W1 Raked: demo + state", "W2 W1 + 2020 vote", "W3 W2 + certified topline",
           "W4 W2 + topline & Pew split", "W5 CES vvweight_post", "W6 PUMS joint + 2020, topline",
           "W7 PUMS + CPS voters, topline", "W8 W7 + ANES educ x 2020 vote", "W9 W7 + ANES educ x White x 2020")
fig_show <- names(schemes)[seq_along(short)]
# anes: c(estimate, se), drawn as a blue band (95%) with a dot-dash line; catalist: a long-dash line
stat_plot <- function(stat, main, xlab, ref = NULL, ref_band = NULL, ref_pts = NULL, anes = NULL, catalist = NULL) {
  y <- rev(seq_along(fig_show))
  anes_band <- if (!is.null(anes)) anes[[1]] + c(-1.96, 1.96) * anes[[2]]
  rng <- range(boot_lo[stat, fig_show], boot_hi[stat, fig_show], ref, ref_band, ref_pts, anes_band, catalist) * 100
  plot(est[stat, fig_show] * 100, y, type = "n", xlim = rng + c(-0.5, 0.5), ylim = c(0.5, length(y) + 0.5), yaxt = "n",
       xlab = xlab, ylab = "", main = main, cex.main = 0.9)
  if (!is.null(ref_band)) rect(ref_band[1] * 100, 0, ref_band[2] * 100, length(y) + 1, col = "grey88", border = NA)
  if (!is.null(anes)) {
    rect(anes_band[1] * 100, 0, anes_band[2] * 100, length(y) + 1, col = adjustcolor("steelblue", 0.2), border = NA)
    abline(v = anes[[1]] * 100, lty = 4, col = "steelblue4")
  }
  if (!is.null(ref)) abline(v = ref * 100, lty = 2)
  if (!is.null(ref_pts)) abline(v = ref_pts * 100, lty = 3, col = "grey40")
  if (!is.null(catalist)) abline(v = catalist * 100, lty = "longdash", col = "#b45309")
  segments(boot_lo[stat, fig_show] * 100, y, boot_hi[stat, fig_show] * 100, y, lwd = 2)
  points(est[stat, fig_show] * 100, y, pch = 19)
  axis(2, at = y, labels = short, las = 1, cex.axis = 0.75)
}
png(file.path(fig_dir, "ces2024_weighting_benchmarks.png"), width = 2400, height = 2000, res = 200)
par(mfrow = c(2, 2), mar = c(4.2, 12.5, 2.5, 1))
stat_plot("topline_harris", "Harris two-party share", "percent", ref = cert_harris)
stat_plot("gap_raw", "Raw education gap",
          "percentage points", ref = pew_gap, ref_band = pew_gap + c(-1.96, 1.96) * pew_gap_se,
          ref_pts = other_bench$gap[2:3], anes = ext$anes_full["gap_raw", ],
          catalist = catalist_2024[["no_degree"]] - catalist_2024[["degree"]])
stat_plot("gap_white", "Raw gap among White voters", "percentage points",
          ref = pew_race_gap[["White"]], ref_band = pew_race_gap[["White"]] + c(-1.96, 1.96) * pew_white_gap_se,
          ref_pts = exit_white_gap, anes = ext$anes_full["gap_white", ],
          catalist = catalist_2024[["white_no_degree"]] - catalist_2024[["white_degree"]])
stat_plot("apc", "Adjusted gap (average predictive comparison)", "percentage points")
dev.off()

png(file.path(fig_dir, "ces2024_binned_residuals.png"), width = 2000, height = 850, res = 200)
par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2, 1))
for (br in list(list(br_fit, "fitted probability of a Trump vote"), list(br_age, "age (years)"))) {
  b <- br[[1]]
  plot(b$x, b$rbar, pch = 19, cex = 0.5, ylim = range(c(b$rbar, 2 * b$se, -2 * b$se)),
       xlab = br[[2]], ylab = "average residual (weighted)")
  lines(b$x, 2 * b$se, col = "grey50"); lines(b$x, -2 * b$se, col = "grey50"); abline(h = 0, lty = 2)
}
dev.off()

# ---- Write results ----
tab_est <- function(stats) {
  do.call(rbind, lapply(names(schemes), function(k) data.frame(
    weighting = schemes[[k]], t(setNames(as.vector(est[stats, k]), stats)),
    t(setNames(as.vector(boot_se[stats, k]), paste0("se_", stats))), check.names = FALSE)))
}
wsum <- function(w) c(kish_deff = 1 + var(w) / mean(w)^2, max_over_mean = max(w) / mean(w))
key <- c("topline_harris", "gap_raw", "gap_white", "apc", "apc_white", "apc_black", "apc_hispanic")
other_stats <- names(pew_other)
emit("# CES 2024 main analysis output", "",
     sprintf("- Certified Harris two-party share (MEDSL 2024): %.4f", cert_harris),
     sprintf("- IPF vs survey::rake, max abs difference in normalized weights: %.2e", ipf_vs_survey),
     sprintf("- Bootstrap: B = %d, %d cores, %.0f seconds; percentile intervals; the Pew-calibrated scheme redraws the Pew shares (se %.4f, %.4f)",
             B, n_cores, boot_secs, pew_se[1], pew_se[2]),
     sprintf("- Primary model: %s", deparse(model_main, width.cutoff = 200)), "",
     "## External estimates of the education gap (two-party Trump share)", "",
     md_table(other_bench),
     "- Pew se are approximations from the published margin of error; ANES se are design-based; the others publish none", "",
     "Pew 2024 validated voters by education and race (report p. 28; two-party Trump share computed here):", "",
     md_table(pew_table), "",
     "## Raw education gap within race groups: CES weightings vs Pew and ANES", "",
     md_table(data.frame(race = names(pew_race_gap), pew = pew_race_gap,
                         anes = ext$anes_full[c("gap_white", "gap_black", "gap_hispanic"), "estimate"],
                         est[c("gap_white", "gap_black", "gap_hispanic"), ], row.names = NULL)), "",
     md_table(data.frame(group = c("White, no degree", "White, degree"),
                         pew = c(pew_2p[["White, no college degree"]], pew_2p[["White, college grad+"]]),
                         anes = ext$anes_full[c("trump_white_no_degree", "trump_white_degree"), "estimate"],
                         anes_raked = ext$anes_rk2024[c("trump_white_no_degree", "trump_white_degree"), "estimate"],
                         est[c("trump_white_no_degree", "trump_white_degree"), ], row.names = NULL)), "",
     "## Recalled 2020 vote within groups of the domain: CES weightings vs ANES raked to certified 2020 and 2024 votes", "",
     "Share of each recalled 2020 vote (se_ces: bootstrap se under vvweight_post):", "", md_table(v20_share_tab), "",
     "2024 two-party Trump share within each recalled 2020 vote:", "", md_table(v20_trump_tab), "",
     "CES minus ANES in the group's Trump share = composition + within_vote20 (difference_se: CES bootstrap and ANES design se):",
     "", md_table(decomp), "",
     "## Sample flow", "", md_table(flow, 0), "",
     "## Exclusions from the raking sample (post-wave respondents)", "", md_table(excluded, 0), "",
     "## Missingness among validated voters in the raking sample (%)", "", md_table(miss, 2), "",
     "## Analysis domain: CES-weighted composition and Trump two-party share (%)", "", md_table(desc, 1), "",
     "## Weights within the analysis domain", "",
     md_table(data.frame(weighting = schemes, t(sapply(names(schemes), function(k) wsum(W[[k]][s$domain]))), row.names = NULL), 3), "",
     "## Benchmarked quantities by weighting (bootstrap se)", "",
     md_table(tab_est(c("topline_harris", "no_degree_share", "trump_no_degree", "trump_degree", "gap_raw"))), "",
     md_table(tab_est(c("gap_white", "apc", "apc_white", "apc_black", "apc_hispanic"))), "",
     "## Other comparisons: two-party Trump share, against Pew validated voters (report pp. 23, 25, 32)", "",
     md_table(data.frame(comparison = other_stats, pew = pew_other[other_stats], est[other_stats, ], row.names = NULL)), "",
     "Bootstrap se:", "", md_table(data.frame(comparison = other_stats, boot_se[other_stats, ], row.names = NULL)), "",
     "## 95% bootstrap percentile intervals", "",
     md_table(do.call(rbind, lapply(key, function(stat) data.frame(
       statistic = stat, weighting = schemes, estimate = est[stat, ], lo = boot_lo[stat, ], hi = boot_hi[stat, ], row.names = NULL)))), "",
     "## The other official CES weight (commonpostweight: adults, both waves)", "",
     md_table(data.frame(statistic = key, estimate = est_commonpost[key], row.names = NULL)), "",
     "## Primary model: svyglm, CES vvweight_post (logit scale)", "",
     sprintf("- n = %s", format(nrow(dm), big.mark = ",")), "", md_table(coef_tab), "",
     "Log-odds difference (no degree minus degree) by race, from the primary model:", "", md_table(by_race), "",
     "## Coefficients by weighting (logit scale)", "",
     md_table(data.frame(term = sub("^b_", "", grep("^b_", rownames(est), value = TRUE)),
                         est[grep("^b_", rownames(est)), ], row.names = NULL), 3), "",
     "## Diagnostics", "",
     sprintf("- Binned residuals of the primary model (%d bins): share outside +/-2 se, against fitted probability %.3f; against age %.3f",
             nrow(br_fit), outside(br_fit), outside(br_age)), "",
     "Specification comparison (CES weights):", "", md_table(spec_tab), "",
     "Topline accuracy as an equivalent simple random sample (Meng 2018):", "",
     sprintf("- domain n = %s; sampling fraction f = %.2e", format(n_dom, big.mark = ","), f_frac), "",
     md_table(meng), "",
     "CES Guide p. 25 check (vvweight_post, % of validated voters who reported a vote):", "",
     md_table(guide_check, 1), "")
writeLines(out, out_file)
saveRDS(list(est = est, boot = boot, boot_se = boot_se, boot_lo = boot_lo, boot_hi = boot_hi, schemes = schemes,
             cert_harris = cert_harris, n_two_party = b24$harris + b24$trump, pew_table = pew_table,
             pew_trump_2p = pew_trump_2p, pew_se = pew_se, pew_gap = pew_gap, pew_gap_se = pew_gap_se,
             pew_race_gap = pew_race_gap, pew_white_gap_se = pew_white_gap_se, exit_white_gap = exit_white_gap,
             other_bench = other_bench, anes_bench = anes_bench, v20_share_tab = v20_share_tab,
             v20_trump_tab = v20_trump_tab, decomp = decomp, flow = flow, miss = miss, excluded = excluded,
             desc = desc, coef_tab = coef_tab, by_race = by_race, spec_tab = spec_tab, meng = meng, pew_other = pew_other,
             guide_check = guide_check, est_commonpost = est_commonpost, br_fit = br_fit, br_age = br_age), rds_file)
cat(out, sep = "\n")
