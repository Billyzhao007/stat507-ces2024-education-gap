# Course-scope analysis (instructor feedback on the proposal, November 2026): the supplied post-election weight
# vvweight_post is the primary analysis, one alternative weighting is a sensitivity analysis, and a bootstrap that
# redoes the alternative weighting is the Stage 5 check. The alternative rakes post-wave adult citizens to ACS
# demographics, state and the certified 2020 vote (`targets_v20`); it uses no 2024 vote.
# The script also covers: a bootstrap of the primary analysis that recalibrates the supplied weight in each replicate,
# the model's adjustment set and functional form, binned residuals, standard errors clustered by state, the voter
# definition (validated against self-reported), a sensitivity analysis to selection on the vote that differs by
# education, and how the 2020 vote was measured. On the last point the CES team (B. Schaffner,
# personal communication, November 11, 2026) confirmed that presvote20post values with
# page_presvote20post_timing == 0 come from the YouGov panel profile and were collected soon after the 2020 election,
# and that respondents from other panels (Dynata, Critical Mix, Prodege) were asked during the 2024 survey and have a
# positive page timing.
# Variables used (names from the CES file): presvote20post, page_presvote20post_timing, vvweight_post,
# commonpostweight, TS_g2024, CC24_410, CC24_401, tookpost, cit1, gender4, educ, race, hispanic, birthyr, urbancity,
# inputstate, pew_bornagain.
# Run from the repo root: Rscript R/ces2024_course_analysis.R (a few minutes). Needs only the CES file and the MEDSL
# state returns in data/raw/ces2024/; the ACS tables are downloaded.
set.seed(507)
source("R/ces2024_setup_core.R")
source("R/ces2024_estimators.R")   # model_main, est_one(), tilt(), tilt_fixed_edu(), recal()
suppressPackageStartupMessages(library(parallel))

out_file <- "results/ces2024_course_analysis_output.txt"
rds_file <- "results/ces2024_course_analysis.rds"
fig_dir <- "results/figures"
B <- 500
n_cores <- min(6, max(1, detectCores() - 1))

md_table <- function(df, digits = 4) {
  df[] <- lapply(df, function(x) if (is.numeric(x)) format(round(x, digits), big.mark = ",") else as.character(x))
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}

# TRUE: the 2020 vote comes from the panel profile (collected soon after the 2020 election); FALSE: asked in 2024
stopifnot(!anyNA(s$page_presvote20post_timing), !anyNA(s$commonpostweight))
s$profile <- s$page_presvote20post_timing == 0
# self-reported voters: "definitely voted" in the post wave and reported Harris or Trump, validated or not
s$self_reported <- s$CC24_401 %in% 5 & s$two_party
with_domain <- function(d, g) { d$domain <- g; d }

# ---- Primary and alternative weighting, and the checks on how the 2020 vote was measured ----
w_alt <- rake_ipf(s, targets_v20)
s_profile <- s[s$profile, ]
keep <- s$profile | !s$domain      # drops only the domain members who were asked in 2024; weights unchanged
est <- cbind(primary = est_one(s, s$vvweight_post),
             alternative = est_one(s, w_alt),
             primary_drop_asked = est_one(s[keep, ], s$vvweight_post[keep]),
             alternative_drop_asked = est_one(s[keep, ], w_alt[keep]),
             alternative_profile_only = est_one(s_profile, rake_ipf(s_profile, targets_v20)),
             alternative_self_reported = est_one(with_domain(s, s$self_reported), w_alt),
             primary_recalibrated = est_one(s, recal(s)))
# on the full sample the supplied weight already meets the margins, so recalibration leaves the estimates unchanged
stopifnot(max(abs(est[, "primary_recalibrated"] - est[, "primary"])) < 1e-8)
labels <- c(primary = "Primary: CES vvweight_post",
            alternative = "Alternative: raked to ACS demographics, state and certified 2020 vote",
            primary_drop_asked = "Primary, without domain members asked in 2024",
            alternative_drop_asked = "Alternative, without domain members asked in 2024",
            alternative_profile_only = "Alternative, raked on profile respondents only",
            alternative_self_reported = "Alternative, self-reported voters (validated or not)",
            primary_recalibrated = "Primary, recalibrated to the full-sample margins in each replicate")

# ---- Stage 5 check: bootstrap that resamples adult citizens and redoes the weighting ----
# vvweight_post cannot be recomputed, so the primary analysis is bootstrapped two ways: keeping each resampled
# respondent's supplied weight, and raking it back to the full sample's weighted margins (recal(); an approximation to
# the CES procedure, which uses entropy balancing, more cells and trimming). The recalibration is appended after the
# earlier statistics and draws no random numbers, so it leaves them unchanged.
boot_seeds <- sample.int(.Machine$integer.max, B)
boot_one <- function(b) {
  set.seed(boot_seeds[b])
  sb <- s[sample.int(nrow(s), replace = TRUE), ]
  pb <- sb[sb$profile, ]
  wb <- rake_ipf(sb, targets_v20)
  cbind(primary = est_one(sb, sb$vvweight_post),
        alternative = est_one(sb, wb),
        alternative_profile_only = est_one(pb, rake_ipf(pb, targets_v20)),
        alternative_self_reported = est_one(with_domain(sb, sb$self_reported), wb),
        primary_recalibrated = est_one(sb, recal(sb)))
}
t0 <- Sys.time()
boot <- mclapply(seq_len(B), boot_one, mc.cores = n_cores)
stopifnot(all(vapply(boot, is.matrix, TRUE)))
boot <- simplify2array(boot)                      # statistic x scheme x replicate
boot_secs <- as.numeric(Sys.time() - t0, units = "secs")
stats <- c("topline_harris", "gap_raw", "gap_white", "apc", paste0("apc_", tolower(races)))
boot_tab <- do.call(rbind, lapply(dimnames(boot)[[2]], function(k) {
  data.frame(weighting = labels[[k]], statistic = stats, estimate = est[stats, k],
             se = apply(boot[stats, k, ], 1, sd),
             lo = apply(boot[stats, k, ], 1, quantile, 0.025),
             hi = apply(boot[stats, k, ], 1, quantile, 0.975), row.names = NULL)
}))
# paired differences within replicates: how far each change of weighting or of voter definition moves each quantity
diff_pairs <- list(c("alternative", "primary"), c("alternative_profile_only", "alternative"),
                   c("alternative_self_reported", "alternative"), c("alternative", "primary_recalibrated"))
diff_tab <- do.call(rbind, lapply(diff_pairs, function(p) {
  db <- boot[stats, p[1], ] - boot[stats, p[2], ]
  data.frame(difference = paste(p[1], "minus", p[2]), statistic = stats, estimate = est[stats, p[1]] - est[stats, p[2]],
             se = apply(db, 1, sd), lo = apply(db, 1, quantile, 0.025), hi = apply(db, 1, quantile, 0.975), row.names = NULL)
}))

# ---- Independence: bootstrap of the primary analysis that resamples whole states instead of respondents ----
state_rows <- split(seq_len(nrow(s)), s$state)
state_seeds <- sample.int(.Machine$integer.max, B)
state_one <- function(b) {
  set.seed(state_seeds[b])
  sb <- s[unlist(state_rows[sample.int(length(state_rows), replace = TRUE)]), ]
  est_one(sb, sb$vvweight_post)[stats]
}
boot_state <- simplify2array(mclapply(seq_len(B), state_one, mc.cores = n_cores))
stopifnot(is.matrix(boot_state), ncol(boot_state) == B)
state_boot_tab <- data.frame(statistic = stats, estimate = est[stats, "primary"],
                             se_resampling_respondents = apply(boot[stats, "primary", ], 1, sd),
                             se_resampling_states = apply(boot_state, 1, sd),
                             lo_states = apply(boot_state, 1, quantile, 0.025), hi_states = apply(boot_state, 1, quantile, 0.975),
                             row.names = NULL)

# ---- Primary model: fit, education difference by race, standard errors clustered by state ----
dm <- s[s$domain & !is.na(s$urban), ]
dm$.w <- dm$vvweight_post / mean(dm$vvweight_post)
fit <- svyglm(model_main, design = svydesign(ids = ~1, weights = ~vvweight_post, data = dm), family = quasibinomial())
fit_state <- svyglm(model_main, design = svydesign(ids = ~state, weights = ~vvweight_post, data = dm), family = quasibinomial())
stopifnot(max(abs(coef(fit) - coef(fit_state))) < 1e-10)
edu_terms <- grep("no_degree", names(coef(fit)), value = TRUE)
cluster_tab <- data.frame(term = edu_terms, estimate = coef(fit)[edu_terms], se_independent = SE(fit)[edu_terms],
                          se_clustered_by_state = SE(fit_state)[edu_terms], row.names = NULL)
cluster_tab$ratio <- cluster_tab$se_clustered_by_state / cluster_tab$se_independent
race_lor <- do.call(rbind, lapply(races, function(r) {
  nm <- c("no_degree", if (r != "White") paste0("no_degree:race5", r))
  g <- rep(1, length(nm))
  data.frame(race = r, n = sum(dm$race5 == r), log_odds_difference = sum(coef(fit)[nm]),
             se = sqrt(drop(t(g) %*% vcov(fit)[nm, nm] %*% g)))
}))
race_lor$odds_ratio <- exp(race_lor$log_odds_difference)
interaction_test <- regTermTest(fit, ~no_degree:race5)

# ---- Stage 3 and Stage 5: adjustment set, functional form, binned residuals (primary weight) ----
# weighted binned residuals against x, in sqrt(n) bins of equal size (Lecture 5)
bin_means <- function(grp, x, y, p, w) {
  sw <- tapply(w, grp, sum)
  data.frame(x = tapply(w * x, grp, sum) / sw, n = as.vector(table(grp)), rbar = tapply(w * (y - p), grp, sum) / sw,
             se = sqrt(tapply(w^2 * p * (1 - p), grp, sum)) / sw)
}
binned <- function(x, y, p, w, nbins = floor(sqrt(length(x)))) {
  grp <- integer(length(x)); grp[order(x)] <- cut(seq_along(x), nbins, labels = FALSE)
  bin_means(grp, x, y, p, w)
}
# Against age, which takes whole years only: equal-size bins would cut one age across several bins in the file's row
# order, which is related to the vote within an age, and give adjacent bins of the same age residuals of opposite sign.
# Instead each bin holds whole ages, adjacent ages merged until it has at least the equal-size bin's n / floor(sqrt(n)).
binned_by_value <- function(x, y, p, w, min_n = floor(length(x) / floor(sqrt(length(x))))) {
  v <- sort(unique(x)); n_v <- tabulate(match(x, v), length(v))
  g <- integer(length(v)); k <- 1L; acc <- 0
  for (i in seq_along(v)) {
    g[i] <- k; acc <- acc + n_v[i]
    if (acc >= min_n) { k <- k + 1L; acc <- 0 }
  }
  if (acc > 0 && k > 1) g[g == k] <- k - 1L   # fold a short last bin into the one before it
  bin_means(g[match(x, v)], x, y, p, w)
}
outside <- function(br) mean(abs(br$rbar) > 2 * br$se)
specs <- list("education only" = trump ~ no_degree,
              "+ race/ethnicity" = trump ~ no_degree + race5,
              "+ education x race/ethnicity" = trump ~ no_degree * race5,
              "+ age spline, gender" = trump ~ no_degree * race5 + splines::ns(age, 4) + female,
              "+ area type (primary model)" = model_main,
              "primary without the interaction" = trump ~ no_degree + race5 + splines::ns(age, 4) + female + urban,
              "primary with linear age" = trump ~ no_degree * race5 + age10 + female + urban,
              "primary with an age spline of 8 df" = trump ~ no_degree * race5 + splines::ns(age, 8) + female + urban,
              "primary with education x age spline" = trump ~ no_degree * (race5 + splines::ns(age, 4)) + female + urban,
              "primary with age spline x gender" = trump ~ no_degree * race5 + splines::ns(age, 4) * female + urban)
spec_tab <- do.call(rbind, lapply(names(specs), function(nm) {
  f <- suppressWarnings(glm(specs[[nm]], data = dm, weights = .w, family = quasibinomial()))
  d1 <- d0 <- dm; d1$no_degree <- 1; d0$no_degree <- 0
  diffs <- predict(f, d1, type = "response") - predict(f, d0, type = "response")
  p <- fitted(f)
  data.frame(specification = nm, parameters = length(coef(f)), apc = wmean(diffs, dm$.w),
             apc_white = wmean(diffs[dm$race5 == "White"], dm$.w[dm$race5 == "White"]),
             binned_outside_fitted = if (length(unique(round(p, 10))) > 2) outside(binned(p, dm$trump, p, dm$.w)) else NA,
             binned_outside_age = outside(binned_by_value(dm$age, dm$trump, p, dm$.w)))
}))
stopifnot(abs(spec_tab$apc[spec_tab$specification == "+ area type (primary model)"] -
                est_one(with_domain(s, s$domain & !is.na(s$urban)), s$vvweight_post)[["apc"]]) < 1e-10)
p_hat <- fitted(fit)
br_fit <- binned(p_hat, dm$trump, p_hat, dm$vvweight_post)
br_age <- binned_by_value(dm$age, dm$trump, p_hat, dm$vvweight_post)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
png(file.path(fig_dir, "ces2024_course_binned_residuals.png"), width = 2000, height = 850, res = 200)
par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
for (br in list(list(br_fit, "Fitted probability of a Trump vote"), list(br_age, "Age"))) {
  b <- br[[1]]
  plot(b$x, b$rbar, pch = 16, cex = 0.5, xlab = br[[2]], ylab = "Average residual (weighted)",
       ylim = range(c(b$rbar, 2 * b$se, -2 * b$se)), main = sprintf("%.0f%% of %d bins outside +/-2 se", 100 * outside(b), nrow(b)))
  lines(b$x, 2 * b$se, col = "grey50"); lines(b$x, -2 * b$se, col = "grey50"); abline(h = 0, lty = 2)
}
invisible(dev.off())

# ---- Coverage: who is a voter (alternative weight and the supplied adult weight; vvweight_post needs a match) ----
voter_groups <- list("Validated (analysis sample)" = s$domain,
                     "Self-reported, validated or not" = s$self_reported,
                     "Self-reported, not validated" = s$self_reported & !s$validated_voter)
voter_weights <- list("Alternative" = w_alt, "Supplied adult weight (commonpostweight)" = s$commonpostweight)
voter_def <- do.call(rbind, lapply(names(voter_weights), function(wn) do.call(rbind, lapply(names(voter_groups), function(gn) {
  e <- est_one(with_domain(s, voter_groups[[gn]]), voter_weights[[wn]])
  data.frame(weighting = wn, voters = gn, t(e[c("n_domain", "topline_harris", "no_degree_share", "gap_raw", "gap_white", "apc", "apc_white")]))
}))))
# share of self-reported Harris and Trump voters who are validated, by education and vote (alternative weight)
sr <- s[s$self_reported, ]; w_sr <- w_alt[s$self_reported]
validation <- do.call(rbind, lapply(c(1, 0), function(e) do.call(rbind, lapply(c(1, 0), function(tr) {
  i <- sr$no_degree == e & sr$trump == tr
  data.frame(education = c("Four-year degree", "No four-year degree")[e + 1], vote = c("Harris", "Trump")[tr + 1], n = sum(i),
             validated_unweighted = mean(sr$validated_voter[i]), validated_weighted = wmean(sr$validated_voter[i], w_sr[i]))
}))))
# odds of validation, Trump over Harris voters, within education; their ratio is the differential this channel implies
val_or <- sapply(c("No four-year degree", "Four-year degree"), function(e) {
  odds <- function(v) { p <- validation$validated_weighted[validation$education == e & validation$vote == v]; p / (1 - p) }
  odds("Trump") / odds("Harris")
})

# ---- Stage 6: sensitivity to selection on the vote that differs by education (tilt() in R/ces2024_estimators.R) ----
stopifnot(max(abs(tilt(s, s$vvweight_post, 1) - s$vvweight_post)[s$domain]) < 1e-8)
# scale for phi: the common odds factor by which Trump voters are under-represented under the alternative weight,
# which uses no 2024 vote (the factor that moves its two-party split to the certified result)
tr_dom <- s$trump[s$domain] == 1; w_alt_dom <- w_alt[s$domain]
psi <- exp(uniroot(function(lc) wmean(tr_dom, w_alt_dom * ifelse(tr_dom, exp(lc), 1)) - (1 - cert_harris), c(-3, 3), tol = 1e-12)$root)
sens_stats <- c("topline_harris", "no_degree_share", "gap_raw", "gap_white", "apc", "apc_white")
phi_grid <- sort(unique(c(1 / psi, 0.9, 1, 1.1, psi, 1.5, 2)))
sens <- do.call(rbind, lapply(phi_grid, function(phi) data.frame(phi = phi, t(est_one(s, tilt(s, s$vvweight_post, phi))[sens_stats]))))
stopifnot(max(abs(sens$topline_harris - est["topline_harris", "primary"])) < 1e-8,
          max(abs(unlist(sens[sens$phi == 1, sens_stats]) - est[sens_stats, "primary"])) < 1e-8)
# phi that moves the primary estimate of the average predictive comparison by a given number of points
phi_for <- function(shift) uniroot(function(lp) est_one(s, tilt(s, s$vvweight_post, exp(lp)))[["apc"]] - est["apc", "primary"] - shift,
                                   c(-2, 2), tol = 1e-8)$root
sens_need <- data.frame(shift_in_apc = c(-0.02, -0.01, 0.01, 0.02, 0.05))
sens_need$phi <- exp(vapply(sens_need$shift_in_apc, phi_for, 0))
# the validation channel on the phi scale: phi is an under-representation ratio, val_or a ratio of validation odds,
# so the one is the reciprocal of the other. It treats every unvalidated self-reported voter as a true voter and the
# differential as uniform within education, unlike the direct recomputation on self-reported voters above.
phi_val <- unname(val_or[2] / val_or[1])
sens_val <- data.frame(phi = phi_val, t(est_one(s, tilt(s, s$vvweight_post, phi_val))[sens_stats]))
# Other estimates of the unadjusted gap, as a second scale for phi; none is a gold standard. Catalist, "What
# Happened in 2024" (2025): Trump two-party 55% without a degree, 44% with one. Pew validated voters (Hartig et al.
# 2025, report p. 28): Harris-Trump 42-56 without a degree, 57-41 with one. ANES 2024: full-sample weighted estimate
# computed by R/external_benchmarks_2024.R, which needs the ANES microdata and is not part of the course bundle.
external_gap <- c(Catalist = 0.55 - 0.44, Pew = 56 / 98 - 41 / 98, ANES = 0.230367)
phi_for_gap <- function(target) exp(uniroot(function(lp) est_one(s, tilt(s, s$vvweight_post, exp(lp)))[["gap_raw"]] - target,
                                            c(-2, 2), tol = 1e-8)$root)
sens_external <- do.call(rbind, lapply(names(external_gap), function(src) {
  phi <- phi_for_gap(external_gap[[src]])
  data.frame(source = src, gap_raw_source = external_gap[[src]], phi = phi, t(est_one(s, tilt(s, s$vvweight_post, phi))[sens_stats]))
}))
sens_fixed_edu <- do.call(rbind, lapply(sort(unique(c(phi_grid, sens_need$phi, phi_val, sens_external$phi))), function(phi) {
  a <- est_one(s, tilt(s, s$vvweight_post, phi)); b <- est_one(s, tilt_fixed_edu(s, s$vvweight_post, phi))
  data.frame(phi = phi, no_degree_share = a[["no_degree_share"]], no_degree_share_fixed_edu = b[["no_degree_share"]],
             gap_raw = a[["gap_raw"]], gap_raw_fixed_edu = b[["gap_raw"]], apc = a[["apc"]], apc_fixed_edu = b[["apc"]],
             apc_white = a[["apc_white"]], apc_white_fixed_edu = b[["apc_white"]])
}))
stopifnot(max(abs(sens_fixed_edu$no_degree_share_fixed_edu - est["no_degree_share", "primary"])) < 1e-8)

# ---- Who was asked in 2024, and recalled 2020 vote by how it was measured ----
modes <- list("All" = rep(TRUE, nrow(s)), "Profile (soon after the 2020 election)" = s$profile, "Asked in 2024" = !s$profile)
who <- do.call(rbind, lapply(names(modes), function(nm) {
  i <- modes[[nm]]
  data.frame(measured = nm, n = sum(i), share_of_alt_weight = sum(w_alt[i]) / sum(w_alt),
             no_degree = mean(s$no_degree[i]), white = mean(s$race5[i] == "White"),
             age_18_29 = mean(s$age4[i] == "18-29"), did_not_vote_2020 = mean(s$vote20[i] == "Did not vote"),
             matched_to_voter_file = mean(!is.na(s$TS_g2024[i])), in_domain = mean(s$domain[i]))
}))
w_demo <- rake_ipf(s, targets_demo)
recall_mode <- do.call(rbind, lapply(list(list("Unweighted", rep(1, nrow(s))), list("Raked: ACS demographics + state", w_demo),
                                          list("Alternative (adds certified 2020 vote)", w_alt)), function(x) {
  do.call(rbind, lapply(names(modes), function(nm) {
    i <- modes[[nm]] & s$race5 == "White" & !is.na(s$recall_trump)
    deg <- i & s$no_degree == 0; nod <- i & s$no_degree == 1
    data.frame(weighting = x[[1]], measured = nm, n_degree = sum(deg), n_no_degree = sum(nod),
               trump_degree = wmean(s$recall_trump[deg], x[[2]][deg]),
               trump_no_degree = wmean(s$recall_trump[nod], x[[2]][nod]))
  }))
}))
recall_mode$gap <- recall_mode$trump_no_degree - recall_mode$trump_degree

# ---- Write results ----
est_tab <- data.frame(weighting = labels[colnames(est)], t(est), row.names = NULL)
out <- c("# CES 2024 course-scope analysis: primary weight, one alternative weighting, diagnostics and sensitivity", "",
         sprintf("Bootstrap: B = %d, %.0f seconds on %d cores. Certified Harris two-party share: %.4f.", B, boot_secs, n_cores, cert_harris), "",
         "## Estimates", "", md_table(est_tab), "",
         "## Bootstrap that redoes the weighting (se and 95% percentile intervals)", "", md_table(boot_tab), "",
         "## Paired differences between weightings and voter definitions", "", md_table(diff_tab), "",
         "## Primary model: education difference in log-odds by race/ethnicity (svyglm, weights treated as fixed)", "", md_table(race_lor), "",
         sprintf("Wald test of the education x race/ethnicity interaction: F = %.2f on %d and %d df, p = %.2g.",
                 interaction_test$Ftest, interaction_test$df, interaction_test$ddf, interaction_test$p), "",
         "## Primary model: standard errors of the education terms, independent against clustered by state", "", md_table(cluster_tab), "",
         "## Primary analysis: bootstrap that resamples the 51 states instead of respondents (supplied weights kept)", "",
         "All 51 states are in the data and none was sampled, so this treats the states as a draw from a larger set: read it as an upper-end check on dependence within states, not as a design-based interval. It is not meaningful for the national two-party split.", "",
         md_table(state_boot_tab), "",
         "## Adjustment set and functional form (primary weight, model sample)", "",
         "binned_outside_*: share of weighted binned residuals outside +/-2 se, against the fitted probability (equal-size bins) and against age (bins of whole ages, adjacent ages merged to at least the equal-size bin's count)", "",
         md_table(spec_tab), "",
         "## Voter definition", "", md_table(voter_def), "",
         "Share of self-reported Harris and Trump voters who are validated", "", md_table(validation), "",
         sprintf("Odds of validation, Trump over Harris voters (alternative weight): no degree %.3f, degree %.3f, ratio %.3f.",
                 val_or[1], val_or[2], val_or[1] / val_or[2]), "",
         "## Sensitivity to selection on the vote that differs by education (primary weight)", "",
         sprintf("phi: ratio (no degree over degree) of the odds factor by which Trump voters remain under-represented. For scale, the alternative weight, which uses no 2024 vote, under-represents Trump voters by a common odds factor of psi = %.3f.", psi), "",
         md_table(sens), "", "phi needed to move the average predictive comparison", "", md_table(sens_need), "",
         sprintf("The validation differential on this scale: phi = 1 / %.3f = %.3f, applied to the primary weight.", val_or[1] / val_or[2], phi_val), "",
         md_table(sens_val), "",
         "phi at which the primary unadjusted difference equals another source's estimate (none is a gold standard)", "",
         md_table(sens_external), "",
         "Holding each education group's weighted total fixed as well (tilt_fixed_edu), against tilt(), which keeps only the two-party split", "",
         md_table(sens_fixed_edu), "",
         "## Raking sample by how the 2020 vote was measured", "", md_table(who), "",
         "## White adult citizens: Trump's share of those recalling Biden or Trump in 2020, by how it was measured", "",
         md_table(recall_mode))
writeLines(out, out_file)
saveRDS(list(est = est, labels = labels, boot = boot, boot_tab = boot_tab, diff_tab = diff_tab, who = who, recall_mode = recall_mode,
             B = B, race_lor = race_lor, interaction_test = interaction_test[c("Ftest", "df", "ddf", "p")], cluster_tab = cluster_tab,
             state_boot_tab = state_boot_tab, spec_tab = spec_tab, br_fit = br_fit, br_age = br_age, voter_def = voter_def, validation = validation, val_or = val_or,
             psi = psi, sens = sens, sens_need = sens_need, phi_val = phi_val, sens_val = sens_val, sens_external = sens_external,
             sens_fixed_edu = sens_fixed_edu), rds_file)
writeLines(capture.output(sessionInfo()), "results/ces2024_course_sessioninfo.txt")
cat(out, sep = "\n")
