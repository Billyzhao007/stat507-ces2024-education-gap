# Comparisons with a known answer. Counties are ordered by the share of adult citizens with a four-year degree (ACS
# 2019-2023 five-year table B29002) and cut into five groups holding about a fifth of the 2024 Harris/Trump vote
# each. Trump's two-party share in each group, and the difference between the least and the most educated group,
# are known from certified county returns (MEDSL); the CES estimates them from validated Harris/Trump voters living
# in those counties, under each weighting of R/ces2024_setup.R. No weighting uses county votes, so the check is
# fair to all of them, including the official weights. Because county results reflect geography far more than any
# individual's education, the script also measures how little the check can say about the individual gap: state-vote
# calibration as a rival explanation, the within-state slope, the gradient as a function of a gap forced by calibration,
# other numbers of groups, state-level errors, and recalled 2020 vote against certified 2020 county returns.
# Needs data/raw/medsl_county2024/countypres_2000-2024.tab, the tab-delimited file of "County Presidential Election
# Returns 2000-2024" (Harvard Dataverse, doi:10.7910/DVN/VOQCHQ; the download asks for a guestbook entry).
# Run from the repo root after R/external_benchmarks_2024.R: Rscript R/ces2024_county_truth.R   (about 15 minutes)
set.seed(507)
source("R/ces2024_setup.R")
suppressPackageStartupMessages(library(parallel))

out_file <- "results/ces2024_county_truth_output.txt"
rds_file <- "results/ces2024_county_truth.rds"
B <- 500
n_cores <- min(6, max(1, detectCores() - 1))
n_groups <- 5
md_table <- function(df, digits = 4) {
  df[] <- lapply(df, function(x) if (is.numeric(x)) format(round(x, digits), big.mark = ",") else as.character(x))
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}

# ---- Certified 2024 county returns ----
# Codebook variables (Dataverse metadata): state_po, county_fips, year, office, candidate, candidatevotes, totalvotes,
# mode. Some states report votes by mode; a county's TOTAL row is used where it exists (in TX and LA the other modes
# cover only part of the vote), otherwise its rows are summed (eight states leave mode missing on their county totals).
cty_raw <- read_tsv("data/raw/medsl_county2024/countypres_2000-2024.tab", show_col_types = FALSE, progress = FALSE) %>%
  filter(year %in% c(2020, 2024), !is.na(county_fips))
county_totals <- function(yr, dem) cty_raw %>% filter(year == yr) %>% group_by(county_fips) %>%
  filter(if (any(mode %in% "TOTAL")) mode %in% "TOTAL" else TRUE) %>%
  summarise(state_po = first(state_po), harris = sum(candidatevotes[grepl(dem, candidate)]),
            trump = sum(candidatevotes[grepl("TRUMP", candidate)]), .groups = "drop") %>%
  mutate(county_fips = as.integer(county_fips))
cty <- county_totals(2024, "HARRIS")
cty_2020 <- county_totals(2020, "BIDEN")
# the county returns must add up to the certified state returns used everywhere else; Maine's and Rhode Island's
# county files hold fewer Harris votes than their state totals (1.2% and 0.5%), all other states agree within 0.1%
st_check <- cty %>% group_by(state_po) %>% summarise(harris = sum(harris), trump = sum(trump), .groups = "drop") %>%
  inner_join(medsl %>% filter(year == 2024) %>% group_by(state_po) %>%
               summarise(harris_state = sum(candidatevotes[grepl("HARRIS", candidate)]),
                         trump_state = sum(candidatevotes[grepl("TRUMP", candidate)]), .groups = "drop"), by = "state_po") %>%
  mutate(rel_diff = pmax(abs(harris / harris_state - 1), abs(trump / trump_state - 1)))
stopifnot(nrow(st_check) == 51, max(st_check$rel_diff) < 0.015)

# ---- County education: ACS 2019-2023 five-year, citizens 18+ by educational attainment ----
acs5_dir <- "data/raw/acs2023_5yr_county"
acs5_file <- file.path(acs5_dir, "acsdt5y2023-b29002.dat")
dir.create(acs5_dir, recursive = TRUE, showWarnings = FALSE)
if (!file.exists(acs5_file)) download.file(sub("1YRData", "5YRData", sprintf("%s/acsdt5y2023-b29002.dat", acs_url)),
                                           acs5_file, quiet = TRUE, mode = "wb")
edu_cty <- read_delim(acs5_file, delim = "|", col_types = cols(GEO_ID = "c", .default = "d"), progress = FALSE) %>%
  filter(grepl("^0500000US", GEO_ID)) %>%
  transmute(county_fips = as.integer(sub("0500000US", "", GEO_ID)),
            degree_share = (B29002_E007 + B29002_E008) / B29002_E001)   # bachelor's + graduate degree

# A state is used if at least 99% of its certified two-party votes and of its CES domain respondents fall in counties
# found in both the returns and the ACS (Connecticut's ACS 2023 planning regions do not match the CES's old counties,
# Alaska reports by election district, Missouri reports Kansas City, which spans several counties, on its own);
# all matched counties of a used state count, with or without CES respondents. Then vote-weighted education groups.
matched <- cty %>% inner_join(edu_cty, by = "county_fips")
state_cov <- cty %>% group_by(state_po) %>%
  summarise(vote_cov = sum((harris + trump)[county_fips %in% matched$county_fips]) / sum(harris + trump), .groups = "drop") %>%
  left_join(s %>% filter(domain) %>% group_by(state_po = state) %>%
              summarise(resp_cov = mean(countyfips %in% matched$county_fips), .groups = "drop"), by = "state_po")
used_states <- state_cov$state_po[state_cov$vote_cov >= 0.99 & state_cov$resp_cov >= 0.99]
cty <- matched %>% filter(state_po %in% used_states) %>%
  arrange(degree_share) %>%
  mutate(cum = cumsum(harris + trump) / sum(harris + trump),
         group = pmin(n_groups, ceiling(n_groups * cum - 1e-9)))
coverage <- c(two_party_votes = sum(cty$harris + cty$trump) / (b24$harris + b24$trump),
              domain_respondents = mean(s$countyfips[s$domain] %in% cty$county_fips))
truth <- cty %>% group_by(group) %>%
  summarise(counties = n(), degree_share_min = min(degree_share), degree_share_max = max(degree_share),
            vote_share = sum(harris + trump), trump_2p = sum(trump) / sum(harris + trump), .groups = "drop") %>%
  mutate(vote_share = vote_share / sum(vote_share))
truth_stats <- c(setNames(truth$trump_2p, paste0("county_group_", truth$group)),
                 gradient = truth$trump_2p[1] - truth$trump_2p[n_groups],
                 topline_trump = sum(cty$trump) / sum(cty$harris + cty$trump))

s$county_group <- cty$group[match(s$countyfips, cty$county_fips)]
s$degree_share <- cty$degree_share[match(s$countyfips, cty$county_fips)]

# Slope of Trump's share on the county degree share, across all voters and within states
wslope <- function(x, y, w) {
  xc <- x - sum(w * x) / sum(w); yc <- y - sum(w * y) / sum(w)
  sum(w * xc * yc) / sum(w * xc^2)
}
fe_slope <- function(x, y, w, st) {
  xm <- ave(w * x, st, FUN = sum) / ave(w, st, FUN = sum); ym <- ave(w * y, st, FUN = sum) / ave(w, st, FUN = sum)
  wslope(x - xm, y - ym, w)
}
truth_slopes <- with(cty, c(raw_slope = wslope(degree_share, trump / (harris + trump), harris + trump),
                            fe_slope = fe_slope(degree_share, trump / (harris + trump), harris + trump, state_po)))

# CES estimates of the same quantities among validated Harris/Trump voters in the covered counties, plus, for
# contrast, the individual-level education gap within each county group (no known answer)
estimate_county <- function(d, w) {
  k <- d$domain & !is.na(d$county_group)
  y <- d$trump[k]; g <- d$county_group[k]; wk <- w[k]; nd <- d$no_degree[k] == 1
  grp <- vapply(seq_len(n_groups), function(q) wmean(y[g == q], wk[g == q]), 0)
  gap_in <- vapply(seq_len(n_groups), function(q) {
    i <- g == q; wmean(y[i & nd], wk[i & nd]) - wmean(y[i & !nd], wk[i & !nd])
  }, 0)
  a <- d$domain; ndd <- d$no_degree == 1; wh <- d$race5 == "White"
  c(setNames(grp, paste0("county_group_", seq_len(n_groups))), gradient = grp[1] - grp[n_groups],
    topline_trump = wmean(y, wk), setNames(gap_in, paste0("gap_raw_in_group_", seq_len(n_groups))),
    n = sum(k), raw_slope = wslope(d$degree_share[k], y, wk), fe_slope = fe_slope(d$degree_share[k], y, wk, d$state[k]),
    gap_raw = wmean(d$trump[a & ndd], w[a & ndd]) - wmean(d$trump[a & !ndd], w[a & !ndd]),
    gap_white = wmean(d$trump[a & ndd & wh], w[a & ndd & wh]) - wmean(d$trump[a & !ndd & wh], w[a & !ndd & wh]))
}

# Rival explanation and comparison weightings: certified votes of each state in place of the national split, with and
# without recalled 2020 vote within education; and the gap set directly to the ANES's, with no recalled vote at all
state_truth <- medsl %>% filter(year == 2024) %>% group_by(state_po) %>%
  summarise(harris = sum(candidatevotes[grepl("HARRIS", candidate)]), trump = sum(candidatevotes[grepl("TRUMP", candidate)]), .groups = "drop") %>%
  mutate(harris_share = harris / (harris + trump), vote_share = (harris + trump) / sum(harris + trump))
state_vote_target <- with(state_truth, setNames(c(vote_share * (1 - harris_share), vote_share * harris_share),
                                                c(paste(state_po, 1), paste(state_po, 0))))
s$state_vote <- paste(s$state, s$trump)
s$edu_trump <- paste(s$no_degree, s$trump)
no_degree_voters <- sum(targets_cps_voters[grepl("^1 ", names(targets_cps_voters))])
edu_trump_cells <- function(gap) {
  t_d <- (1 - cert_harris) - no_degree_voters * gap; t_n <- t_d + gap
  c("1 1" = no_degree_voters * t_n, "1 0" = no_degree_voters * (1 - t_n), "0 1" = (1 - no_degree_voters) * t_d, "0 0" = (1 - no_degree_voters) * (1 - t_d))
}
anes_gap_rk <- readRDS("results/external_benchmarks_2024.rds")$anes_rk2024["gap_raw", "estimate"]
extra_weights <- function(d, anes_v20 = anes_v20_point) {
  w_pums <- rake_ipf(d, targets_pums)
  # DC's Trump voters are 5 respondents, so a bootstrap replicate can lose the cell; rake to the cells it has
  sv_target <- state_vote_target[names(state_vote_target) %in% d$state_vote[d$domain]]
  sv_target <- sv_target / sum(sv_target)
  sv <- list(edu_race = targets_cps_voters, state_vote = sv_target)
  list(w2_state = rake_domain(d, rake_ipf(d, targets_v20), list(state_vote = sv_target)),
       w7_state = rake_domain(d, w_pums, sv),
       w8_state = rake_domain(d, w_pums, c(sv, list(v20_edu = v20_domain_targets(anes_v20$edu, cps_group$edu)))),
       w7_anes_gap = rake_domain(d, w_pums, list(edu_race = targets_cps_voters, edu_trump = edu_trump_cells(anes_gap_rk))))
}
W <- make_weights(s)
WX <- extra_weights(s)
est <- sapply(c(W, WX), estimate_county, d = s)

# Recalled 2020 vote against certified 2020 county returns, in the same five groups of counties (adult citizens
# recalling Biden or Trump); the certified share of each group is computed from the 2020 returns of the same counties
truth_2020 <- cty_2020 %>% inner_join(cty %>% select(county_fips, group), by = "county_fips") %>% group_by(group) %>%
  summarise(trump_2p = sum(trump) / sum(harris + trump), .groups = "drop")
recall_county <- function(d, wl) sapply(wl, function(w) {
  i <- !is.na(d$recall_trump) & !is.na(d$county_group)
  grp <- vapply(seq_len(n_groups), function(q) wmean(d$recall_trump[i & d$county_group == q], w[i & d$county_group == q]), 0)
  c(setNames(grp, paste0("recall_group_", seq_len(n_groups))), gradient = grp[1] - grp[n_groups])
})
recall_weights <- function(d, Wd) list(unweighted = rep(1, nrow(d)), W1 = Wd$demo, W2 = Wd$demo_v20, PUMS_raking = rake_ipf(d, targets_pums), commonpostweight = d$commonpostweight)
recall_est <- recall_county(s, recall_weights(s, W))

# ---- Bootstrap, as in R/ces2024_main_analysis.R (resample adult citizens, re-rake, redraw Pew and ANES targets) ----
stopifnot(vapply(anes_v20_targets, function(x) ncol(x$draws) >= B, TRUE), vapply(adult_v20_targets, function(x) ncol(x$draws) >= B, TRUE))
boot_seeds <- sample.int(.Machine$integer.max, B)
boot_one <- function(b) {
  set.seed(boot_seeds[b])
  sb <- s[sample.int(nrow(s), replace = TRUE), ]
  pew_b <- setNames(rnorm(2, pew_trump_2p, pew_se), names(pew_trump_2p))
  anes_b <- lapply(anes_v20_targets, function(x) x$draws[, b])
  adult_b <- lapply(adult_v20_targets, function(x) x$draws[, b])
  white20_b <- draw_published_2020()
  Wb <- make_weights(sb, pew = pew_b, anes_v20 = anes_b, adult = adult_b, white20 = white20_b)
  list(main = sapply(c(Wb, extra_weights(sb, anes_b)), estimate_county, d = sb),
       recall = recall_county(sb, recall_weights(sb, Wb)))
}
boot_all <- mclapply(seq_len(B), boot_one, mc.cores = n_cores)
stopifnot(all(vapply(boot_all, is.list, TRUE)))
boot <- simplify2array(lapply(boot_all, `[[`, "main"))
boot_recall <- simplify2array(lapply(boot_all, `[[`, "recall"))
boot_se <- apply(boot, 1:2, sd)

# Paired differences between weightings, which the marginal standard errors cannot judge
paired <- function(a, b, stat, mult = 1) {
  d <- boot[stat, a, ] - boot[stat, b, ]
  data.frame(statistic = stat, first = a, second = b, difference = (est[stat, a] - est[stat, b]) * mult, se = sd(d) * mult,
             lo = quantile(d, 0.025, names = FALSE) * mult, hi = quantile(d, 0.975, names = FALSE) * mult)
}
paired_tab <- bind_rows(paired("pums_cps", "demo_v20_cal", "gradient"), paired("pums_cps_v20", "pums_cps", "gradient"), paired("w7_state", "pums_cps", "gradient"),
                        paired("pums_cps_v20", "w7_state", "gradient"), paired("w8_state", "w7_state", "gradient"), paired("ces", "pums_cps", "gradient"),
                        paired("adult_gss", "pums_cps", "gradient"), paired("adult_anes", "pums_cps", "gradient"), paired("pums_cps_v20", "pums_cps", "fe_slope"))

# How far the gradient can discriminate: W7's raking with the individual gap forced to a value, with and without the
# certified vote of each state. Point estimates; the standard error of the gradient is about 1.1.
gap_grid <- seq(0.06, 0.30, by = 0.03)
power_curve <- do.call(rbind, lapply(gap_grid, function(g) {
  w_pums <- rake_ipf(s, targets_pums)
  a <- rake_domain(s, w_pums, list(edu_race = targets_cps_voters, edu_trump = edu_trump_cells(g)))
  b <- rake_domain(s, w_pums, list(edu_race = targets_cps_voters, edu_trump = edu_trump_cells(g), state_vote = state_vote_target))
  data.frame(gap = g, gradient = estimate_county(s, a)[["gradient"]], fe_slope = estimate_county(s, a)[["fe_slope"]],
             gradient_state_vote = estimate_county(s, b)[["gradient"]], fe_slope_state_vote = estimate_county(s, b)[["fe_slope"]])
}))
slope_gradient <- unname(coef(lm(gradient ~ gap, power_curve))[2])
slope_gradient_sv <- unname(coef(lm(gradient_state_vote ~ gap, power_curve))[2])
gap_where <- function(y, value) approx(y, power_curve$gap, xout = value)$y
power_summary <- c(slope_gradient = slope_gradient, slope_gradient_state_vote = slope_gradient_sv,
                   gap_matching_gradient = gap_where(power_curve$gradient, truth_stats[["gradient"]]),
                   gap_matching_gradient_state_vote = gap_where(power_curve$gradient_state_vote, truth_stats[["gradient"]]),
                   gap_matching_fe_slope = gap_where(power_curve$fe_slope, truth_slopes[["fe_slope"]]),
                   gap_95_halfwidth_from_gradient = 1.96 * boot_se["gradient", "pums_cps"] / slope_gradient)
degree_gap <- with(cty %>% group_by(group) %>% summarise(deg = sum(degree_share * (harris + trump)) / sum(harris + trump), .groups = "drop"), deg[n_groups] - deg[1])

# Other numbers of groups, and state-level errors
group_robust <- bind_rows(lapply(c(3, 4, 5, 10), function(n) {
  g <- pmin(n, ceiling(n * cty$cum - 1e-9))
  tr <- tapply(cty$trump, g, sum) / tapply(cty$harris + cty$trump, g, sum)
  s_g <- g[match(s$countyfips, cty$county_fips)]
  grad <- function(w) { i <- s$domain & !is.na(s_g); wmean(s$trump[i & s_g == 1], w[i & s_g == 1]) - wmean(s$trump[i & s_g == n], w[i & s_g == n]) }
  data.frame(groups = n, truth = tr[[1]] - tr[[n]], t(sapply(c(W, WX)[c("demo_v20_cal", "ces", "pums_v20_cal", "pums_cps", "pums_cps_v20", "pums_cps_v20w", "adult_gss", "adult_anes", "w7_state")], grad)))
}))
state_errors <- t(sapply(c(W, WX), function(w) {
  i <- s$domain
  x <- (tapply(w[i] * (1 - s$trump[i]), s$state[i], sum) / tapply(w[i], s$state[i], sum))[state_truth$state_po]
  e <- x - state_truth$harris_share
  c(mean_abs_error = mean(abs(e)), vote_weighted_mae = sum(state_truth$vote_share * abs(e)), max_abs_error = max(abs(e)))
}))

# ---- Write ----
known <- c(paste0("county_group_", seq_len(n_groups)), "gradient", "topline_trump")
err_tab <- do.call(rbind, lapply(known, function(stat) data.frame(
  statistic = stat, truth = truth_stats[[stat]], weighting = colnames(est), estimate = est[stat, ],
  error = est[stat, ] - truth_stats[[stat]], se = boot_se[stat, ], z = (est[stat, ] - truth_stats[[stat]]) / boot_se[stat, ],
  row.names = NULL)))
out <- c("# CES 2024: county-group Trump shares against certified county returns", "",
         sprintf("- Counties used: %d; they hold %.4f of the certified two-party vote and %.4f of CES domain respondents",
                 nrow(cty), coverage[["two_party_votes"]], coverage[["domain_respondents"]]),
         sprintf("- States left out: %s", paste(setdiff(state_cov$state_po, used_states), collapse = ", ")), "",
         md_table(state_cov %>% filter(!state_po %in% used_states)), "",
         "- States whose county sums differ from the certified state returns by more than 0.1%:", "",
         md_table(st_check %>% filter(rel_diff > 0.001)), "",
         sprintf("- Bootstrap: B = %d, %d cores", B, n_cores), "",
         "## Known answers: education groups of counties (certified returns, ACS five-year education)", "",
         md_table(truth), "",
         sprintf("- gradient (least minus most educated group): %.4f; Trump two-party share in covered counties: %.4f",
                 truth_stats[["gradient"]], truth_stats[["topline_trump"]]), "",
         "## CES estimates and errors by weighting (bootstrap se; z = error / se)", "", md_table(err_tab), "",
         "## Individual-level raw education gap within each county group (no known answer)", "",
         md_table(data.frame(weighting = colnames(est), t(est[paste0("gap_raw_in_group_", seq_len(n_groups)), ]),
                             n = est["n", ], row.names = NULL)), "",
         "## Rival explanation: individual gaps, gradient and slopes by weighting", "",
         "w2_state, w7_state, w8_state: W2, W7, W8 with each state's certified vote in place of the national split; w7_anes_gap: W7's raking with the gap set directly to the ANES's, no recalled vote", "",
         sprintf("- truth: gradient %.4f, slope on county degree share %.4f, within states %.4f", truth_stats[["gradient"]], truth_slopes[["raw_slope"]], truth_slopes[["fe_slope"]]), "",
         md_table(data.frame(weighting = colnames(est), gap_raw = est["gap_raw", ], gap_white = est["gap_white", ], gradient = est["gradient", ], gradient_se = boot_se["gradient", ],
                             gradient_error = est["gradient", ] - truth_stats[["gradient"]], fe_slope = est["fe_slope", ], fe_slope_se = boot_se["fe_slope", ],
                             fe_slope_error = est["fe_slope", ] - truth_slopes[["fe_slope"]], raw_slope = est["raw_slope", ], row.names = NULL)), "",
         "Paired bootstrap differences:", "", md_table(paired_tab), "",
         "## How much the gradient can say about the individual gap", "",
         sprintf("- Degree-share difference between the most and least educated groups: %.4f; an individual gap of 0.11 or 0.22 times this is %.4f or %.4f of the gradient",
                 degree_gap, degree_gap * 0.11, degree_gap * 0.22), "",
         md_table(power_curve), "", md_table(data.frame(quantity = names(power_summary), value = power_summary, row.names = NULL)), "",
         "## Other numbers of groups of counties (gradient)", "", md_table(group_robust), "",
         "## State-level errors in Harris's two-party share (51 states; domain)", "",
         md_table(data.frame(weighting = rownames(state_errors), state_errors, row.names = NULL)), "",
         "## Recalled 2020 vote against certified 2020 returns in the same groups of counties", "",
         md_table(data.frame(group = c(paste0("recall_group_", seq_len(n_groups)), "gradient"),
                             certified_2020 = c(truth_2020$trump_2p, truth_2020$trump_2p[1] - truth_2020$trump_2p[n_groups]), recall_est, row.names = NULL)), "",
         "Bootstrap se:", "", md_table(data.frame(group = rownames(recall_est), apply(boot_recall, 1:2, sd), row.names = NULL)), "")
writeLines(out, out_file)
saveRDS(list(truth = truth, truth_stats = truth_stats, truth_slopes = truth_slopes, est = est, boot_se = boot_se, err_tab = err_tab,
             coverage = coverage, schemes = schemes, paired_tab = paired_tab, power_curve = power_curve, power_summary = power_summary,
             degree_gap = degree_gap, group_robust = group_robust, state_errors = state_errors, truth_2020 = truth_2020,
             recall_est = recall_est, recall_se = apply(boot_recall, 1:2, sd)), rds_file)
cat(out, sep = "\n")
