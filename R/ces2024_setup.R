# Shared setup for the full set of CES 2024 analyses: the core setup, plus ACS PUMS joint cells, CPS voter composition,
# the Pew and Catalist benchmarks and the weighting schemes W0 to W14. Sourced by the CES 2024 scripts in R/; run
# them from the repo root, after R/external_benchmarks_2024.R has written the PUMS, CPS, ANES and GSS tables to results/.
source("R/ces2024_setup_core.R")

# ACS 2023 PUMS adult citizens by education x race x age x sex, and the CPS November 2024 education x race composition
# of self-reported voters, as tabulated by R/external_benchmarks_2024.R. The joint cells (no degree x race x age x sex)
# and the education margin both come from the PUMS, so that the no-degree shares they imply agree, as raking requires.
pums_cells <- read_csv("results/acs2023_pums_cvap_cells.csv", show_col_types = FALSE, progress = FALSE) %>%
  mutate(no_degree = as.integer(educ6 %in% c("No HS", "HS", "Some college", "2-year")))
targets_pums <- list(cell = prop(with(pums_cells, tapply(cvap, paste(no_degree, race5, age4, sex), sum))),
                     educ6 = prop(tapply(pums_cells$cvap, pums_cells$educ6, sum)),
                     state = targets_demo$state, vote20 = targets_v20$vote20)
cps_cells <- read_csv("results/cps2024_voter_cells.csv", show_col_types = FALSE, progress = FALSE)
targets_cps_voters <- setNames(cps_cells$share, paste(cps_cells$no_degree, cps_cells$race5))
# Recalled 2020 vote within education (W8) and education x White (W9) groups of 2024 Harris/Trump voters, from the
# ANES raked to certified votes (point estimates and bootstrap replicates, R/external_benchmarks_2024.R)
anes_v20_targets <- readRDS("results/external_benchmarks_2024.rds")$anes_v20_targets
anes_v20_point <- lapply(anes_v20_targets, `[[`, "point")
cps_group <- list(edu = sub(" .*", "", names(targets_cps_voters)),
                  edu_white = paste(sub(" .*", "", names(targets_cps_voters)),
                                    ifelse(grepl(" White$", names(targets_cps_voters)), "White", "Not White")))
# domain cells "group|vote": the CPS voter share of the group times the ANES share of the recalled vote within it, so
# that the group margin agrees with the CPS education x race target
v20_domain_targets <- function(cond, grp) {
  g <- tapply(targets_cps_voters, grp, sum)
  x <- cond * g[sub("\\|.*", "", names(cond))]
  setNames(x / sum(x), names(cond))
}

# Recalled 2020 vote within education x White groups of adult citizens, from the GSS 2024 (W10) and the ANES (W11), raked
# to the PUMS composition of those groups and the certified 2020 vote (R/external_benchmarks_2024.R).
adult_v20_targets <- readRDS("results/external_benchmarks_2024.rds")$adult_v20_targets
adult_v20_point <- lapply(adult_v20_targets, `[[`, "point")
pums_group <- with(pums_cells, tapply(cvap, paste(no_degree, ifelse(race5 == "White", "White", "Not White")), sum))
pums_group <- pums_group / sum(pums_group)
# Published 2020 vote of White voters with ("0 White") and without ("1 White") a four-year degree, as two-party Trump
# shares (W12 to W14): Pew validated voters, 2024 report p. 28 (revised 2020 estimates), Biden / Trump 57 / 42 and
# 33 / 65; national exit poll (ABC News table of Edison Research data, Wayback snapshot 20211231220044) 51 / 48 and
# 32 / 67; Catalist, What Happened in 2024, Table 1, two-way Democratic support 54 and 38. Uncertainty: rounding of the
# published integers, plus for Pew
# a normal draw with the approximate 2024 standard errors, since no 2020 subgroup errors are published.
published_2020_raw <- list(pew = rbind(harris = c(57, 33), trump = c(42, 65)), exit = rbind(harris = c(51, 32), trump = c(48, 67)),
                           catalist = rbind(harris = c(54, 38), trump = c(46, 62)))
published_2020_share <- function(x) setNames(x["trump", ] / (x["harris", ] + x["trump", ]), c("0 White", "1 White"))
published_2020 <- lapply(published_2020_raw, published_2020_share)
draw_published_2020 <- function() {
  noisy <- lapply(published_2020_raw, function(x) published_2020_share(x + runif(4, -0.5, 0.5)))
  noisy$pew <- noisy$pew + rnorm(2, 0, pew_white_se)
  noisy
}

# Catalist, What Happened in 2024 (voter-file model; two-way support, Table 1), and the other comparisons in Pew's 2024
# report (pp. 23, 25, 32; % Harris, % Trump), as two-party Trump shares.
catalist_2024 <- c(no_degree = 0.55, degree = 0.44, white_no_degree = 0.64, white_degree = 0.49)
pew_two_party <- function(h, t) t / (h + t)
pew_other <- c(gap_men_women = pew_two_party(43, 55) - pew_two_party(53, 46), gap_age50 = pew_two_party(45, 54) - pew_two_party(52, 45),
               gap_white_black = pew_two_party(43, 55) - pew_two_party(83, 15), gap_white_hispanic = pew_two_party(43, 55) - pew_two_party(51, 48),
               gap_white_asian = pew_two_party(43, 55) - pew_two_party(57, 40), gap_rural_city = pew_two_party(29, 69) - pew_two_party(65, 33))

# Pew Research Center, "Behind Trump's 2024 Victory" (June 26, 2025), validated voters, ATP Wave 159 (n = 7,100),
# chart "Wide divide between voters with and without college degrees" (report p. 28): % Harris, % Trump in 2024.
pew_table <- data.frame(
  group = c("Total", "College grad+", "No college degree", "White, college grad+", "White, no college degree",
            "Black, college grad+", "Black, no college degree", "Hispanic, college grad+", "Hispanic, no college degree"),
  harris = c(48, 57, 42, 55, 35, 82, 83, 56, 49),
  trump = c(50, 41, 56, 43, 64, 16, 14, 42, 50)) %>%
  mutate(trump_2p = trump / (harris + trump))
pew_2p <- setNames(pew_table$trump_2p, pew_table$group)
pew_trump_2p <- c(no_degree = pew_2p[["No college degree"]], degree = pew_2p[["College grad+"]])
pew_gap <- unname(pew_trump_2p["no_degree"] - pew_trump_2p["degree"])
pew_race_gap <- c(White = pew_2p[["White, no college degree"]] - pew_2p[["White, college grad+"]],
                  Black = pew_2p[["Black, no college degree"]] - pew_2p[["Black, college grad+"]],
                  Hispanic = pew_2p[["Hispanic, no college degree"]] - pew_2p[["Hispanic, college grad+"]])
# Pew's margin of error for all validated voters is +/-1.5 points (p. 53), implying a design effect of about 1.66.
# Applying it to education groups of 59% and 41% of the 7,100 voters, and to White graduates and non-graduates as
# 33% and 38% of voters (the exit-poll composition), approximates standard errors that Pew does not publish.
pew_deff <- (0.015 / 1.96)^2 * 7100 / 0.25
pew_se <- sqrt(pew_deff * pew_trump_2p * (1 - pew_trump_2p) / (7100 * c(0.59, 0.41)))
pew_gap_se <- sqrt(sum(pew_se^2))
pew_white_se <- sqrt(pew_deff * pew_2p[c("White, college grad+", "White, no college degree")] *
                       (1 - pew_2p[c("White, college grad+", "White, no college degree")]) / (7100 * c(0.33, 0.38)))
pew_white_gap_se <- sqrt(sum(pew_white_se^2))

# ---- Weighting schemes ----
# Post-stratify the analysis domain to target shares of its education x vote cells (names "no_degree trump");
# rows outside the domain keep their weights.
calibrate_domain <- function(d, w, cells) {
  k <- d$domain
  cell <- paste(d$no_degree[k], d$trump[k])
  cur <- tapply(w[k], cell, sum) / sum(w[k])
  w[k] <- w[k] * cells[cell] / cur[cell]
  w
}
# Rake the analysis domain to target margins, keeping its total; rows outside the domain keep their weights.
rake_domain <- function(d, w, targets) {
  k <- d$domain
  w[k] <- rake_ipf(d[k, ], targets, w[k]) * mean(w[k])
  w
}
# cells that keep the current education composition of the domain and set the two-party split to the certified result
cells_topline <- function(d, w) {
  k <- d$domain
  nd <- wmean(d$no_degree[k], w[k])
  h_nd <- wmean(d$trump[k][d$no_degree[k] == 1], w[k][d$no_degree[k] == 1])
  h_d <- wmean(d$trump[k][d$no_degree[k] == 0], w[k][d$no_degree[k] == 0])
  # one common odds multiplier for a Trump vote in both education groups, solved so the total equals the certified share
  f <- function(lor) nd * plogis(qlogis(h_nd) + lor) + (1 - nd) * plogis(qlogis(h_d) + lor) - (1 - cert_harris)
  lor <- uniroot(f, c(-5, 5), tol = 1e-12)$root
  p_nd <- plogis(qlogis(h_nd) + lor); p_d <- plogis(qlogis(h_d) + lor)
  c("1 1" = nd * p_nd, "1 0" = nd * (1 - p_nd), "0 1" = (1 - nd) * p_d, "0 0" = (1 - nd) * (1 - p_d))
}
# cells implied by Pew's within-education Trump shares and the certified two-party split
cells_pew <- function(p = pew_trump_2p) {
  nd <- unname(((1 - cert_harris) - p["degree"]) / (p["no_degree"] - p["degree"]))
  c("1 1" = nd * p[["no_degree"]], "1 0" = nd * (1 - p[["no_degree"]]),
    "0 1" = (1 - nd) * p[["degree"]], "0 0" = (1 - nd) * (1 - p[["degree"]]))
}

schemes <- c(unweighted = "Unweighted",
             demo = "Raked: ACS demographics + state",
             demo_v20 = "Raked: + recalled 2020 vote",
             demo_v20_cal = "Raked + 2020 vote, calibrated to certified result",
             demo_v20_pew = "Raked + 2020 vote, calibrated to certified result and Pew education split",
             ces = "CES vvweight_post (uses 2024 vote)",
             pums_v20_cal = "Raked: PUMS education x race x age x sex + state + 2020 vote, calibrated to certified result",
             pums_cps = "PUMS raking, domain raked to CPS voters' education x race and the certified result",
             pums_cps_v20 = "W7 + domain raked to ANES recalled 2020 vote within education",
             pums_cps_v20w = "W7 + domain raked to ANES recalled 2020 vote within education x White",
             adult_gss = "PUMS raking with GSS recalled 2020 vote within education x White, then W7's domain raking",
             adult_anes = "PUMS raking with ANES recalled 2020 vote within education x White, then W7's domain raking",
             adult_pew20 = "PUMS raking with Pew's 2020 vote of White voters by education, then W7's domain raking",
             adult_catalist20 = "PUMS raking with Catalist's 2020 vote of White voters by education, then W7's domain raking",
             adult_exit20 = "PUMS raking with the exit poll's 2020 vote of White voters by education, then W7's domain raking")
# Rake adult citizens to a source's recalled 2020 vote within all four education x White groups (cond: shares within
# group), in place of the national 2020 margin, which the source's targets already imply.
rake_adult_cond <- function(d, cond) {
  tg <- cond * pums_group[sub("\\|.*", "", names(cond))]
  rake_ipf(d, list(cell = targets_pums$cell, educ6 = targets_pums$educ6, state = targets_pums$state,
                   v20_edu_white = setNames(as.vector(tg) / sum(tg), names(cond))))
}
# Add to the PUMS raking a source's two-party split of the 2020 vote among White voters in each education group, keeping
# each group's size and share who recall neither Biden nor Trump as they are under that raking.
rake_adult_white <- function(d, w_pums, split) {
  groups <- c("0 White", "1 White")
  tg <- unlist(lapply(groups, function(g) {
    i <- d$race5 == "White" & d$no_degree == as.integer(substr(g, 1, 1))
    other <- sum(w_pums[i & d$vote20_3 == "Other or did not vote"]) / sum(w_pums[i])
    p <- pums_group[[g]]
    setNames(c(p * (1 - other) * (1 - split[[g]]), p * (1 - other) * split[[g]], p * other),
             paste0(g, "|", c("Biden", "Trump", "Other or did not vote")))
  }))
  tg <- c(tg, "Not White" = 1 - sum(tg))
  rake_ipf(d, c(targets_pums, list(v20_white_only = tg)), w = w_pums)
}
# anes_v20, adult, white20: recalled-2020-vote targets as in their point versions (the bootstrap passes replicates)
make_weights <- function(d, pew = pew_trump_2p, anes_v20 = anes_v20_point, adult = adult_v20_point, white20 = published_2020) {
  w_v20 <- rake_ipf(d, targets_v20)
  w_pums <- rake_ipf(d, targets_pums)
  topline <- c("1" = 1 - cert_harris, "0" = cert_harris)
  voters <- list(edu_race = targets_cps_voters, trump = topline)
  list(unweighted = rep(1, nrow(d)),
       demo = rake_ipf(d, targets_demo),
       demo_v20 = w_v20,
       demo_v20_cal = calibrate_domain(d, w_v20, cells_topline(d, w_v20)),
       demo_v20_pew = calibrate_domain(d, w_v20, cells_pew(pew)),
       ces = d$vvweight_post,
       pums_v20_cal = calibrate_domain(d, w_pums, cells_topline(d, w_pums)),
       pums_cps = rake_domain(d, w_pums, list(edu_race = targets_cps_voters, trump = topline)),
       pums_cps_v20 = rake_domain(d, w_pums, list(edu_race = targets_cps_voters, trump = topline,
                                                  v20_edu = v20_domain_targets(anes_v20$edu, cps_group$edu))),
       pums_cps_v20w = rake_domain(d, w_pums, list(edu_race = targets_cps_voters, trump = topline,
                                                   v20_edu_white = v20_domain_targets(anes_v20$edu_white,
                                                                                      cps_group$edu_white))),
       adult_gss = rake_domain(d, rake_adult_cond(d, adult$gss), voters),
       adult_anes = rake_domain(d, rake_adult_cond(d, adult$anes), voters),
       adult_pew20 = rake_domain(d, rake_adult_white(d, w_pums, white20$pew), voters),
       adult_catalist20 = rake_domain(d, rake_adult_white(d, w_pums, white20$catalist), voters),
       adult_exit20 = rake_domain(d, rake_adult_white(d, w_pums, white20$exit), voters))
}
