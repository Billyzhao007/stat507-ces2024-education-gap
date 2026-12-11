# Framework B: certified results in small areas as information that no survey selection touches.
# B1  How much can an area-level known answer say about the individual education gap? CES respondents are placed in
#     their ZIP Code Tabulation Area (ZCTA), ZCTAs are ordered within each state by the share of adult citizens with a
#     four-year degree and cut into fifths of the state's adult citizens; the CES Trump share is computed in each fifth.
#     The individual gap is then forced up and down with tilt() and the response of the between-fifth gradient is
#     measured, against the county version of R/ces2024_county_truth.R (0.23 points of gradient per point of gap).
# B2  The known answer: NYT precinct votes allocated to block groups (R/framework_B_build.R) and summed to the same
#     fifths, against the CES under the primary weight, the course's alternative weight and tilted primary weights.
# B3  An estimate of the individual gap that uses no survey: Goodman's ecological regression of Trump and Harris votes
#     on adult citizens by education across precincts, block groups and tracts, within strata, with Duncan-Davis bounds,
#     and a simulation of how contextual effects bias it.
#
# CES geography: lookupzip (five-digit ZIP of the pre-wave residence, used by the CES for its geographic lookups;
# filled for every respondent) and countyfips (five-digit county FIPS, from the same lookup). A ZIP is mapped to a
# ZCTA with the UDS Mapper crosswalk; a ZIP missing from the crosswalk is taken as its own ZCTA if one exists.
# Block-group sources and codes: see the header of R/framework_B_build.R, which must be run first.
# Survey gaps for comparison: CES gap_raw under vvweight_post (est_one), Pew validated voters and Catalist from
# results/ces_multiyear.rds (bench, 2024), ANES raked to certified votes from results/external_benchmarks_2024.rds.
# Run from the repo root: Rscript R/framework_B_analysis.R   (about 10 minutes with B = 500; FRAMEWORK_B_BOOT=20 for a test)
set.seed(507)
source("R/ces2024_setup_core.R")
source("R/ces2024_estimators.R")
suppressPackageStartupMessages(library(parallel))

der <- "data/raw/derived_framework_B"
out_file <- "results/framework_B_output.txt"
rds_file <- "results/framework_B.rds"
fig_dir <- "results/figures"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
B <- as.integer(Sys.getenv("FRAMEWORK_B_BOOT", "500"))
n_cores <- 2      # shared machine; per-replicate seeds make the results independent of the core count
n_groups <- 5
cov_min <- 0.95      # an area counts as covered if precinct polygons cover at least 95% of its land (CVAP-weighted)
min_cvap <- 50       # ecological units with fewer adult citizens carry ratios too noisy for weights of 1 / N
t_start <- Sys.time()
elapsed <- function() as.numeric(difftime(Sys.time(), t_start, units = "mins"))
md_table <- function(df, digits = 4) {
  df[] <- lapply(df, function(x) if (is.numeric(x)) format(round(x, digits), big.mark = ",") else as.character(x))
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}
wslope <- function(x, y, w) {
  xc <- x - sum(w * x) / sum(w); yc <- y - sum(w * y) / sum(w)
  sum(w * xc * yc) / sum(w * xc^2)
}
fe_slope <- function(x, y, w, st) {
  xm <- ave(w * x, st, FUN = sum) / ave(w, st, FUN = sum); ym <- ave(w * y, st, FUN = sum) / ave(w, st, FUN = sum)
  wslope(x - xm, y - ym, w)
}

# ---- Inputs from R/framework_B_build.R ----
bg <- readRDS(file.path(der, "bg.rds"))
xwalk <- readRDS(file.path(der, "zip_zcta.rds"))
zcta_host <- readRDS(file.path(der, "zcta_host.rds"))
bg_votes <- readRDS(file.path(der, "bg_votes.rds"))
prec_tab <- readRDS(file.path(der, "precincts.rds"))
pieces <- readRDS(file.path(der, "precinct_bg_pieces.rds"))
bgv <- bg %>% left_join(bg_votes, by = "GEOID")
stopifnot(nrow(bgv) == nrow(bg), !anyNA(bgv$area_coverage))

# ---- Data quality: NYT precinct votes against certified state returns (MEDSL) ----
state_cmp <- prec_tab %>% group_by(state_po) %>%
  summarise(harris_nyt = sum(harris), trump_nyt = sum(trump), precincts = n(),
            generated_share = sum((harris + trump) * !official) / sum(harris + trump),
            unplaced_share = sum((harris + trump) * (n_bg == 0)) / sum(harris + trump),
            point_fallback_share = sum((harris + trump) * fallback) / sum(harris + trump), .groups = "drop") %>%
  right_join(medsl %>% filter(year == 2024) %>% group_by(state_po) %>%
               summarise(harris_cert = sum(candidatevotes[grepl("HARRIS", candidate)]),
                         trump_cert = sum(candidatevotes[grepl("TRUMP", candidate)]), .groups = "drop"), by = "state_po") %>%
  mutate(ratio_2p = (harris_nyt + trump_nyt) / (harris_cert + trump_cert),
         trump_2p_nyt = trump_nyt / (harris_nyt + trump_nyt), trump_2p_cert = trump_cert / (harris_cert + trump_cert),
         share_error = trump_2p_nyt - trump_2p_cert)

# ---- Areas: ZCTAs and counties built from block groups, with precinct coverage ----
unit_table <- function(key) bgv %>% group_by(state_po, unit_id = .data[[key]]) %>%
  summarise(cvap = sum(cvap), n_degree = sum(n_degree), n_no_degree = sum(n_no_degree),
            harris = sum(harris), trump = sum(trump), harris_area = sum(harris_area), trump_area = sum(trump_area),
            generated_2p = sum(generated_2p), coverage = sum(cvap * area_coverage) / max(sum(cvap), 1e-9), .groups = "drop") %>%
  mutate(key = paste(state_po, unit_id), degree_share = n_degree / cvap, votes = harris + trump,
         generated_share = generated_2p / pmax(votes, 1e-9),
         covered = cvap > 0 & coverage >= cov_min & votes > 0)
units <- list(zcta = unit_table("zcta"), county = unit_table("county"))

# Fifths of each state's (or the nation's) covered adult citizens, ordered by the degree share. Fifths of CVAP rather
# than of votes: they need no vote allocation, so B1 could be set up before any votes were placed, and the groups do
# not move with the allocation method. Their vote shares differ (turnout rises with education); see the B2 table.
assign_groups <- function(u, within_state, wt) {
  u %>% group_by(across(all_of(if (within_state) "state_po" else character(0)))) %>%
    arrange(degree_share, .by_group = TRUE) %>%
    mutate(cum = cumsum(.data[[wt]]) / sum(.data[[wt]]), group = pmin(n_groups, ceiling(n_groups * cum - 1e-9))) %>%
    ungroup()
}
groupings <- list(
  zcta_state = list(unit = "zcta", within = TRUE, wt = "cvap", keep = function(u) u$covered),
  zcta_state_votes = list(unit = "zcta", within = TRUE, wt = "votes", keep = function(u) u$covered),
  zcta_state_official = list(unit = "zcta", within = TRUE, wt = "cvap", keep = function(u) u$covered & u$generated_share <= 0.05),
  zcta_national = list(unit = "zcta", within = FALSE, wt = "cvap", keep = function(u) u$covered),
  county_state = list(unit = "county", within = TRUE, wt = "cvap", keep = function(u) u$covered),
  county_national = list(unit = "county", within = FALSE, wt = "cvap", keep = function(u) u$covered))
grouped <- lapply(groupings, function(g) assign_groups(units[[g$unit]][g$keep(units[[g$unit]]), ], g$within, g$wt))

# ---- CES respondents: ZIP -> ZCTA -> area ----
geo <- read_csv(file.path(raw_dir, "CCES24_Common_OUTPUT_vv_topost_final.csv"), col_select = c(caseid, lookupzip, lookupzip_post),
                col_types = cols(.default = "c"), progress = FALSE)
s$lookupzip <- geo$lookupzip[match(format(s$caseid, scientific = FALSE, trim = TRUE), geo$caseid)]
stopifnot(!anyNA(s$lookupzip))
xz <- xwalk$zcta[match(s$lookupzip, xwalk$zip)]
s$zip_match <- ifelse(!is.na(xz), ifelse(s$lookupzip == xz, "crosswalk, ZIP = ZCTA", "crosswalk, ZIP -> other ZCTA"),
                      ifelse(s$lookupzip %in% zcta_host$zcta, "not in crosswalk, ZIP taken as ZCTA", "unmatched"))
s$zcta <- coalesce(xz, ifelse(s$lookupzip %in% zcta_host$zcta, s$lookupzip, NA))
s$key_zcta <- paste(s$state, zcta_host$host_zcta[match(s$zcta, zcta_host$zcta)])
s$key_county <- paste(s$state, sprintf("%05d", as.integer(s$countyfips)))
for (nm in names(groupings)) {
  g <- grouped[[nm]]; key <- s[[paste0("key_", groupings[[nm]]$unit)]]
  s[[paste0("g_", nm)]] <- g$group[match(key, g$key)]
  s[[paste0("x_", nm)]] <- g$degree_share[match(key, g$key)]
}
zip_match_tab <- s %>% filter(domain) %>% count(zip_match) %>% mutate(share = n / sum(n))
geo_cov <- s %>% filter(domain) %>%
  summarise(zcta_found = mean(paste(state, zcta_host$host_zcta[match(zcta, zcta_host$zcta)]) %in% units$zcta$key),
            zcta_covered = mean(!is.na(g_zcta_state)), county_covered = mean(!is.na(g_county_national)),
            lookupzip_equals_post = mean(lookupzip == geo$lookupzip_post[match(format(caseid, scientific = FALSE, trim = TRUE), geo$caseid)], na.rm = TRUE))
coverage <- c(two_party_votes_certified = sum(grouped$zcta_state$votes) / (b24$harris + b24$trump),
              two_party_votes_nyt = sum(grouped$zcta_state$votes) / sum(prec_tab$harris + prec_tab$trump),
              cvap = sum(grouped$zcta_state$cvap) / sum(bg$cvap), unlist(geo_cov))

# ---- Statistics: Trump share by fifth, the gradient (least minus most educated fifth), the same in log odds, and
# the within-state slope on the area's degree share. The log-odds gradient does not move if Trump voters are
# under-represented by an odds factor common to all areas, so it isolates selection that differs across areas. ----
gstats <- function(d, w, nm) {
  g <- d[[paste0("g_", nm)]]; x <- d[[paste0("x_", nm)]]
  k <- d$domain & !is.na(g); y <- d$trump[k]; gk <- g[k]; wk <- w[k]
  sh <- vapply(seq_len(n_groups), function(q) wmean(y[gk == q], wk[gk == q]), 0)
  c(setNames(sh, paste0("group_", seq_len(n_groups))), gradient = sh[1] - sh[n_groups],
    logit_gradient = qlogis(sh[1]) - qlogis(sh[n_groups]), fe_slope = fe_slope(x[k], y, wk, d$state[k]),
    topline = wmean(y, wk), n = sum(k))
}
all_stats <- function(d, w) {
  a <- d$domain; nd <- d$no_degree == 1
  c(gap_raw = wmean(d$trump[a & nd], w[a & nd]) - wmean(d$trump[a & !nd], w[a & !nd]),
    unlist(lapply(setNames(names(groupings), names(groupings)), function(nm) gstats(d, w, nm))))
}
truth_stats <- function(u, h = "harris", t = "trump") {
  v <- u[[h]] + u[[t]]; y <- u[[t]] / v
  sh <- vapply(seq_len(n_groups), function(q) sum(u[[t]][u$group == q]) / sum(v[u$group == q]), 0)
  c(setNames(sh, paste0("group_", seq_len(n_groups))), gradient = sh[1] - sh[n_groups],
    logit_gradient = qlogis(sh[1]) - qlogis(sh[n_groups]), fe_slope = fe_slope(u$degree_share, y, v, u$state_po),
    topline = sum(u[[t]]) / sum(v), n = nrow(u))
}
truth <- lapply(grouped, truth_stats)
truth_area <- lapply(grouped, truth_stats, h = "harris_area", t = "trump_area")
group_tab <- bind_rows(lapply(names(grouped), function(nm) grouped[[nm]] %>% group_by(group) %>%
  summarise(units = n(), degree_share = sum(n_degree) / sum(cvap), cvap_share = sum(cvap), vote_share = sum(votes),
            turnout_2p = sum(votes) / sum(cvap), trump_2p = sum(trump) / sum(votes), trump_2p_areal = sum(trump_area) / sum(harris_area + trump_area),
            generated_share = sum(generated_2p) / sum(votes), .groups = "drop") %>%
  mutate(cvap_share = cvap_share / sum(cvap_share), vote_share = vote_share / sum(vote_share), grouping = nm, .before = 1)))

# ---- Weightings: primary, the course's alternative (ACS demographics, state, certified 2020 vote), and tilts ----
w_alt <- rake_ipf(s, targets_v20)
tilt_list <- c(0.625, 0.8, 1.2, 1.25, 1.65)
weight_set <- function(d, w0, wa) c(
  list(primary = w0), setNames(lapply(tilt_list, function(p) tilt(d, w0, p)), paste0("primary_phi", tilt_list)),
  list(alternative = wa, alternative_phi0.8 = tilt(d, wa, 0.8), alternative_phi1.25 = tilt(d, wa, 1.25)))
est <- sapply(weight_set(s, s$vvweight_post, w_alt), all_stats, d = s)

# Point curves in phi (primary and alternative), with the APC from est_one to translate phi into the estimand
phi_grid <- exp(seq(log(0.5), log(2), length.out = 15))
curve <- bind_rows(lapply(phi_grid, function(p) bind_rows(
  data.frame(weight = "primary", phi = p, t(all_stats(s, tilt(s, s$vvweight_post, p))), apc = est_one(s, tilt(s, s$vvweight_post, p))[["apc"]], check.names = FALSE),
  data.frame(weight = "alternative", phi = p, t(all_stats(s, tilt(s, w_alt, p))), apc = est_one(s, tilt(s, w_alt, p))[["apc"]], check.names = FALSE))))
cat(sprintf("Point estimates and curves done, %.1f min\n", elapsed()))

# ---- Bootstrap: resample adult citizens, re-rake the alternative, redo every tilt ----
boot_seeds <- sample.int(.Machine$integer.max, B)
boot_one <- function(b) {
  set.seed(boot_seeds[b])
  sb <- s[sample.int(nrow(s), replace = TRUE), ]
  sapply(weight_set(sb, sb$vvweight_post, rake_ipf(sb, targets_v20)), all_stats, d = sb)
}
boot_all <- mclapply(seq_len(B), boot_one, mc.cores = n_cores)
stopifnot(all(vapply(boot_all, is.matrix, TRUE)))
boot <- simplify2array(boot_all)
boot_se <- apply(boot, 1:2, sd)
cat(sprintf("Bootstrap done (B = %d), %.1f min\n", B, elapsed()))

# ---- B1: discrimination. Response of each statistic to the individual gap (slope over the phi curve, and per
# replicate between phi = 0.8 and 1.25), its bootstrap se at phi = 1, and the individual gap it could pin down ----
disc_one <- function(nm, stat, wt) {
  r <- paste0(nm, ".", stat)
  cv <- curve[curve$weight == wt, ]
  slope <- unname(coef(lm(cv[[r]] ~ cv$gap_raw))[2])
  lo <- paste0(wt, "_phi0.8"); hi <- paste0(wt, "_phi1.25")
  sb <- (boot[r, hi, ] - boot[r, lo, ]) / (boot["gap_raw", hi, ] - boot["gap_raw", lo, ])
  se <- boot_se[r, wt]
  data.frame(grouping = nm, statistic = stat, weight = wt, estimate = est[r, wt], se = se, slope = slope,
             slope_lo = quantile(sb, 0.025, names = FALSE), slope_hi = quantile(sb, 0.975, names = FALSE),
             gap_halfwidth = 1.96 * se / abs(slope),
             gap_halfwidth_lo = quantile(1.96 * se / abs(sb), 0.025, names = FALSE),
             gap_halfwidth_hi = quantile(1.96 * se / abs(sb), 0.975, names = FALSE))
}
disc_tab <- bind_rows(lapply(names(groupings), function(nm) bind_rows(lapply(c("gradient", "logit_gradient", "fe_slope"), function(st)
  bind_rows(disc_one(nm, st, "primary"), disc_one(nm, st, "alternative"))))))

# ---- B2: CES against certified, and the phi values the certified answer allows ----
b2_weights <- c("primary", "alternative", paste0("primary_phi", c(0.625, 0.8, 1.2, 1.65)))
b2_stats <- c(paste0("group_", seq_len(n_groups)), "gradient", "logit_gradient", "fe_slope", "topline")
err_tab <- function(nm) bind_rows(lapply(b2_stats, function(st) bind_rows(lapply(b2_weights, function(wn) {
  r <- paste0(nm, ".", st)
  data.frame(grouping = nm, statistic = st, certified = truth[[nm]][[st]], certified_areal = truth_area[[nm]][[st]],
             weighting = wn, ces = est[r, wn], difference = est[r, wn] - truth[[nm]][[st]], se = boot_se[r, wn],
             lo = est[r, wn] - truth[[nm]][[st]] - quantile(boot[r, wn, ] - est[r, wn], 0.975, names = FALSE),
             hi = est[r, wn] - truth[[nm]][[st]] - quantile(boot[r, wn, ] - est[r, wn], 0.025, names = FALSE),
             z = (est[r, wn] - truth[[nm]][[st]]) / boot_se[r, wn])
}))))
b2_tab <- bind_rows(lapply(c("zcta_state", "zcta_state_votes", "zcta_state_official", "zcta_national", "county_national"), err_tab))
# Paired differences between weightings, which the marginal se cannot judge
paired <- function(nm, st, a, b) {
  r <- paste0(nm, ".", st); dv <- boot[r, a, ] - boot[r, b, ]
  data.frame(grouping = nm, statistic = st, first = a, second = b, difference = est[r, a] - est[r, b], se = sd(dv),
             lo = quantile(dv, 0.025, names = FALSE), hi = quantile(dv, 0.975, names = FALSE))
}
paired_tab <- bind_rows(lapply(c("gradient", "logit_gradient", "fe_slope"), function(st) bind_rows(
  paired("zcta_state", st, "alternative", "primary"), paired("zcta_state", st, "primary_phi0.8", "primary"),
  paired("zcta_state", st, "primary_phi1.65", "primary"), paired("zcta_state", st, "primary_phi0.625", "primary"))))
# phi at which the CES curve meets the certified value, and the phi values whose CES value lies within 1.96 se of
# it (se at phi = 1); the same with the areal allocation as the certified value
phi_consistent <- function(nm, st, wt, value) {
  cv <- curve[curve$weight == wt, ]; y <- cv[[paste0(nm, ".", st)]]; se <- boot_se[paste0(nm, ".", st), wt]
  ok <- abs(y - value) <= 1.96 * se
  fine <- exp(seq(log(0.5), log(2), length.out = 301)); yf <- approx(log(cv$phi), y, xout = log(fine))$y
  okf <- abs(yf - value) <= 1.96 * se
  cross <- if (diff(range(sign(yf - value))) > 0) fine[which.min(abs(yf - value))] else NA
  data.frame(grouping = nm, statistic = st, weight = wt, certified = value, ces_phi1 = est[paste0(nm, ".", st), wt],
             phi_match = cross, phi_lo = if (any(okf)) min(fine[okf]) else NA, phi_hi = if (any(okf)) max(fine[okf]) else NA,
             range_open_below = okf[1], range_open_above = okf[length(okf)])
}
phi_tab <- bind_rows(lapply(c("zcta_state", "zcta_state_official", "zcta_national", "county_national"), function(nm)
  bind_rows(lapply(c("gradient", "logit_gradient", "fe_slope"), function(st) bind_rows(
    phi_consistent(nm, st, "primary", truth[[nm]][[st]]) %>% mutate(allocation = "dasymetric"),
    phi_consistent(nm, st, "primary", truth_area[[nm]][[st]]) %>% mutate(allocation = "areal"),
    phi_consistent(nm, st, "alternative", truth[[nm]][[st]]) %>% mutate(allocation = "dasymetric"))))))
phi_to_apc <- curve %>% filter(weight == "primary") %>% select(phi, gap_raw, apc)
cat(sprintf("B1 and B2 done, %.1f min\n", elapsed()))

# ==== B3: ecological regression ====
# Units: precincts (votes exact, education interpolated by area from block groups), block groups (votes allocated
# from precincts in proportion to CVAP, education exact) and tracts (block groups summed). Votes are Harris and
# Trump; N_e = adult citizens without / with a four-year degree; the third column (third parties and non-voters) is
# left as the residual. Bands: CVAP density (national CVAP-weighted quartiles of block groups) and the not-Hispanic
# White share of the population.
bgv <- bgv %>% mutate(dens = cvap / pmax(ALAND / 1e6, 1e-3), white = ifelse(pop > 0, pop_white / pop, NA))
dens_cuts <- with(bgv %>% filter(cvap > 0), {
  o <- order(dens); cw <- cumsum(cvap[o]) / sum(cvap)
  vapply(c(0.25, 0.5, 0.75), function(q) dens[o][which(cw >= q)[1]], 0)
})
band <- function(dens, white) data.frame(
  dens_band = cut(dens, c(-Inf, dens_cuts, Inf), labels = paste0("D", 1:4)),
  race_band = cut(coalesce(white, 0.5), c(-Inf, 0.5, 0.75, 0.9, Inf), labels = c("W<50", "W50-75", "W75-90", "W90+"), right = FALSE))
covered_bg <- bgv$area_coverage >= cov_min & bgv$state_po %in% prec_tab$state_po
eco_bg <- bgv %>% filter(covered_bg) %>%
  transmute(id = GEOID, state = state_po, county, T = trump, H = harris, N_nd = n_no_degree, N_d = n_degree, dens, white)
# Sums by tract and by precinct with rowsum(): grouped summarise over 85,000 tracts and 160,000 precincts is slow
tract_ok <- tapply(bgv$area_coverage >= cov_min & bgv$state_po %in% prec_tab$state_po, bgv$tract, all)
ts <- rowsum(as.matrix(bgv[, c("trump", "harris", "n_no_degree", "n_degree", "cvap", "ALAND", "pop", "pop_white")]), bgv$tract)
first_bg <- bgv[match(rownames(ts), bgv$tract), ]
eco_tract <- tibble(id = rownames(ts), state = first_bg$state_po, county = first_bg$county, T = ts[, "trump"], H = ts[, "harris"],
                    N_nd = ts[, "n_no_degree"], N_d = ts[, "n_degree"], dens = ts[, "cvap"] / pmax(ts[, "ALAND"] / 1e6, 1e-3),
                    white = ifelse(ts[, "pop"] > 0, ts[, "pop_white"] / ts[, "pop"], NA))[tract_ok[rownames(ts)], ]
bg_area_m2 <- setNames(bg_votes$bg_area, bg_votes$GEOID)
# A precinct's county (for the county bootstrap) is the county of the block group holding most of its area: the NYT
# GEOID prefix is a county FIPS code almost everywhere, but not for every state's precinct ids.
pc <- pieces %>% mutate(f = area / bg_area_m2[GEOID], i = match(GEOID, bg$GEOID))
ps <- rowsum(with(pc, cbind(N_nd = f * bg$n_no_degree[i], N_d = f * bg$n_degree[i], pop = f * bg$pop[i],
                            pop_white = f * bg$pop_white[i], land = area / 1e6)), pc$pid)
pc <- pc[order(pc$pid, -pc$area), ]
eco_prec <- tibble(pid = as.integer(rownames(ps)), as_tibble(ps), county = bg$county[pc$i[match(as.integer(rownames(ps)), pc$pid)]]) %>%
  inner_join(prec_tab %>% select(pid, state = state_po, T = trump, H = harris), by = "pid") %>%
  transmute(id = as.character(pid), state, county, T, H, N_nd, N_d, dens = (N_nd + N_d) / pmax(land, 1e-3),
            white = ifelse(pop > 0, pop_white / pop, NA))
eco <- lapply(list(precinct = eco_prec, block_group = eco_bg, tract = eco_tract), function(u) {
  u <- u %>% filter(N_nd + N_d >= min_cvap)
  bind_cols(u, band(u$dens, u$white)) %>% mutate(N = N_nd + N_d, x = N_nd / N)
})
eco_units <- bind_rows(lapply(names(eco), function(l) with(eco[[l]], data.frame(level = l, units = length(T),
  two_party_votes = sum(T + H), share_of_certified = sum(T + H) / (b24$harris + b24$trump),
  share_votes_over_cvap = mean((T + H) > N), counties = length(unique(county))))))

# Strata; small strata (< 30 units) are pooled with the other small strata of their state
strata_of <- function(u, spec) {
  st <- switch(spec, national = rep("all", nrow(u)), state = u$state, state_x_density = paste(u$state, u$dens_band),
               state_x_race = paste(u$state, u$race_band), state_x_density_x_race = paste(u$state, u$dens_band, u$race_band),
               state_contextual = u$state)
  small <- ave(seq_along(st), st, FUN = length) < 30
  ifelse(small, paste(u$state, "pooled"), st)
}
# Design: N_nd and N_d (votes per adult citizen constant within a stratum), or, for state_contextual, each rate
# varying linearly with the area's log density and White share (centred within state), which lets the rates move
# with these area traits but not with the education share itself.
design <- function(u, spec) {
  X <- cbind(u$N_nd, u$N_d)
  if (spec == "state_contextual") {
    z1 <- log(u$dens) - ave(log(u$dens), u$state); z2 <- coalesce(u$white, 0.5); z2 <- z2 - ave(z2, u$state)
    X <- cbind(X, u$N_nd * z1, u$N_d * z1, u$N_nd * z2, u$N_d * z2)
  }
  nd_cols <- if (ncol(X) == 2) 1 else c(1, 3, 5)
  list(X = X, nd_cols = nd_cols)
}
# Goodman by weighted least squares, V_i = X_i beta + e_i with Var(e_i) proportional to N_i, in each stratum. All
# sums are kept by stratum x county so the county bootstrap only reweights them.
goodman_prep <- function(u, spec) {
  ds <- design(u, spec); X <- ds$X; k <- ncol(X); wi <- 1 / u$N
  cell <- paste(strata_of(u, spec), u$county, sep = "|")
  xx <- do.call(cbind, lapply(seq_len(k), function(a) X[, a] * X * wi))
  Xnd <- X; Xnd[, -ds$nd_cols] <- 0
  M <- rowsum(cbind(xx, X * u$T * wi, X * u$H * wi, Xnd, X - Xnd, u$T, u$H, u$N_nd, u$N_d), cell)
  cells <- rownames(M)
  list(M = M, k = k, stratum = sub("\\|[^|]*$", "", cells), county = sub("^.*\\|", "", cells))
}
goodman_fit <- function(p, m = rep(1, nrow(p$M))) {
  S <- rowsum(p$M * m, p$stratum); k <- p$k
  out <- t(vapply(seq_len(nrow(S)), function(r) {
    xx <- matrix(S[r, 1:(k * k)], k, k)
    bT <- tryCatch(solve(xx, S[r, k * k + 1:k]), error = function(e) rep(NA, k))
    bH <- tryCatch(solve(xx, S[r, k * k + k + 1:k]), error = function(e) rep(NA, k))
    And <- S[r, k * k + 2 * k + 1:k]; Ad <- S[r, k * k + 3 * k + 1:k]
    c(T_nd = sum(bT * And), T_d = sum(bT * Ad), H_nd = sum(bH * And), H_d = sum(bH * Ad),
      neg = any(c(bT[1:2], bH[1:2]) < 0))
  }, numeric(5)))
  tot <- colSums(out[, 1:4, drop = FALSE], na.rm = TRUE); N <- colSums(p$M[, ncol(p$M) - 1:0, drop = FALSE] * m)
  p_nd <- tot[["T_nd"]] / (tot[["T_nd"]] + tot[["H_nd"]]); p_d <- tot[["T_d"]] / (tot[["T_d"]] + tot[["H_d"]])
  c(trump_no_degree = p_nd, trump_degree = p_d, gap = p_nd - p_d,
    turnout_2p_no_degree = (tot[["T_nd"]] + tot[["H_nd"]]) / N[1], turnout_2p_degree = (tot[["T_d"]] + tot[["H_d"]]) / N[2],
    strata = nrow(out), strata_negative = sum(out[, "neg"], na.rm = TRUE), strata_failed = sum(is.na(out[, 1])))
}
# County multiplicities for a bootstrap that resamples counties within states
county_draw <- function(p, seed) {
  set.seed(seed)
  cs <- unique(data.frame(state = substr(p$county, 1, 2), county = p$county))   # county FIPS starts with the state's
  draw <- unlist(lapply(split(cs$county, cs$state), function(cc) sample(cc, length(cc), replace = TRUE)))
  m <- table(draw)
  as.numeric(ifelse(p$county %in% names(m), m[p$county], 0))
}
specs <- c("national", "state", "state_x_density", "state_x_race", "state_x_density_x_race", "state_contextual")
eco_seeds <- sample.int(.Machine$integer.max, B)
eco_tab <- bind_rows(lapply(names(eco), function(l) bind_rows(lapply(specs, function(sp) {
  p <- goodman_prep(eco[[l]], sp)
  pt <- goodman_fit(p)
  bt <- simplify2array(mclapply(seq_len(B), function(b) goodman_fit(p, county_draw(p, eco_seeds[b]))[1:5], mc.cores = n_cores))
  data.frame(level = l, spec = sp, t(pt), gap_se = sd(bt["gap", ]),
             gap_lo = quantile(bt["gap", ], 0.025, names = FALSE, na.rm = TRUE), gap_hi = quantile(bt["gap", ], 0.975, names = FALSE, na.rm = TRUE))
}))))
cat(sprintf("Ecological regression done, %.1f min\n", elapsed()))

# Duncan-Davis bounds. In each unit the Trump and Harris votes of adult citizens without a degree (t, h) satisfy
# 0 <= t <= T, 0 <= h <= H, t + h <= N_nd and (T - t) + (H - h) <= N_d. The national gap rises with sum(t) and falls
# with sum(h), and in each unit the largest t and the smallest h are attainable together, so the bounds come from
# two allocations: Trump votes to non-graduates and Harris votes to graduates as far as possible, and the reverse.
# Units with more Harris/Trump votes than adult citizens (allocation and ACS error) have N scaled up to fit.
dd_bounds <- function(u) {
  sc <- pmax(1, (u$T + u$H) / u$N); Nnd <- u$N_nd * sc; Nd <- u$N_d * sc
  gap_of <- function(t, h) sum(t) / sum(t + h) - sum(u$T - t) / sum(u$T + u$H - t - h)
  t1 <- pmin(u$T, Nnd); h1 <- pmax(0, u$T + u$H - Nd - t1)
  h2 <- pmin(u$H, Nnd); t2 <- pmax(0, u$T + u$H - Nd - h2)
  c(gap_lower = gap_of(t2, h2), gap_upper = gap_of(t1, h1), units_rescaled = mean(sc > 1))
}
dd_tab <- bind_rows(lapply(names(eco), function(l) data.frame(level = l, t(dd_bounds(eco[[l]])))))

# Known-answer check of the method: synthetic votes on the real block groups, with a planted individual gap and
# contextual effects of known size. Turnout 0.55 without and 0.75 with a degree (two-party; illustrative, about the
# CPS 2024 pattern); Trump share logit = a + 0.45 * no_degree + kappa_x * (x_i - mean x) + kappa_w * (white_i - mean
# white), with expected counts (no noise); x_i is the area's no-degree share, so kappa_x > 0 means everyone in less
# educated areas leans to Trump. kappa_x is a contextual effect of the area's own education, which no stratification
# can remove; kappa_w works through race composition, which the race bands and covariates can remove. The true gap
# is the raw individual gap of the synthetic population (it includes the part due to where each group lives).
synth <- function(u, kappa_x, kappa_w, b_nd = 0.45) {
  wsh <- coalesce(u$white, 0.5)
  lp <- kappa_x * (u$x - mean(u$x)) + kappa_w * (wsh - mean(wsh))
  p_nd <- plogis(lp + b_nd); p_d <- plogis(lp)
  u$T <- 0.55 * u$N_nd * p_nd + 0.75 * u$N_d * p_d
  u$H <- 0.55 * u$N_nd * (1 - p_nd) + 0.75 * u$N_d * (1 - p_d)
  true_gap <- sum(0.55 * u$N_nd * p_nd) / sum(0.55 * u$N_nd) - sum(0.75 * u$N_d * p_d) / sum(0.75 * u$N_d)
  c(kappa_x = kappa_x, kappa_w = kappa_w, b_nd = b_nd, true_gap = true_gap,
    vapply(c("state", "state_x_race", "state_contextual"), function(sp) goodman_fit(goodman_prep(u, sp))[["gap"]], 0))
}
synth_tab <- as.data.frame(do.call(rbind, list(
  synth(eco$block_group, 0, 0), synth(eco$block_group, 0, 0, b_nd = 0.9), synth(eco$block_group, 1.5, 0),
  synth(eco$block_group, 3, 0), synth(eco$block_group, 0, 2), synth(eco$block_group, 1.5, 2), synth(eco$block_group, 3, 2))))
cat(sprintf("Bounds and synthetic check done, %.1f min\n", elapsed()))

# Survey gaps for comparison (raw gap among 2024 Harris/Trump voters)
multi <- readRDS("results/ces_multiyear.rds")
survey_gaps <- c(CES_vvweight_post = est[["gap_raw", "primary"]],
                 Catalist = multi$bench$gap[multi$bench$source == "Catalist" & multi$bench$year == 2024],
                 Pew_validated = multi$bench$gap[multi$bench$source == "Pew" & multi$bench$year == 2024],
                 ANES_raked = readRDS("results/external_benchmarks_2024.rds")$anes_rk2024["gap_raw", "estimate"])

# ---- Figures ----
png(file.path(fig_dir, "framework_B_groups.png"), width = 1800, height = 800, res = 150)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
nm <- "zcta_state"; gr <- paste0(nm, ".group_", seq_len(n_groups))
cols <- c(primary = "#1b9e77", alternative = "#7570b3", primary_phi0.625 = "#d95f02", primary_phi1.65 = "#e7298a")
plot(seq_len(n_groups), truth[[nm]][paste0("group_", seq_len(n_groups))], type = "b", pch = 19, lwd = 2, ylim = c(0.25, 0.75),
     xlab = "ZCTA fifth within state (1 = fewest graduates)", ylab = "Trump two-party share", main = "Certified (black) and CES by ZCTA education fifth")
for (wn in names(cols)) {
  lines(seq_len(n_groups), est[gr, wn], type = "b", pch = 1, col = cols[wn])
  arrows(seq_len(n_groups), est[gr, wn] - 1.96 * boot_se[gr, wn], seq_len(n_groups), est[gr, wn] + 1.96 * boot_se[gr, wn],
         angle = 90, code = 3, length = 0.02, col = cols[wn])
}
legend("topright", c("certified", names(cols)), col = c("black", cols), pch = c(19, rep(1, 4)), lwd = c(2, rep(1, 4)), bty = "n", cex = 0.8)
cp <- curve[curve$weight == "primary", ]
r <- paste0(nm, ".logit_gradient"); se <- boot_se[r, "primary"]
plot(cp$phi, cp[[r]], log = "x", type = "l", lwd = 2, col = cols["primary"], ylim = range(c(cp[[r]] - 2 * se, cp[[r]] + 2 * se, truth[[nm]][["logit_gradient"]], truth_area[[nm]][["logit_gradient"]])),
     xlab = "phi (tilt of the primary weight)", ylab = "log-odds gradient, fifth 1 minus fifth 5", main = "CES gradient as a function of phi")
polygon(c(cp$phi, rev(cp$phi)), c(cp[[r]] - 1.96 * se, rev(cp[[r]] + 1.96 * se)), col = adjustcolor(cols["primary"], 0.2), border = NA)
abline(h = c(truth[[nm]][["logit_gradient"]], truth_area[[nm]][["logit_gradient"]]), lty = c(1, 3)); abline(v = 1, lty = 2, col = "grey")
legend("topleft", c("CES primary +/- 1.96 se", "certified (dasymetric)", "certified (areal)"), lty = c(1, 1, 3),
       col = c(cols["primary"], "black", "black"), bty = "n", cex = 0.8)
dev.off()

png(file.path(fig_dir, "framework_B_ecological.png"), width = 1500, height = 900, res = 150)
par(mar = c(4.5, 13, 3, 1))
et <- eco_tab %>% mutate(lab = paste(level, spec, sep = ": "))
yy <- rev(seq_len(nrow(et)))
plot(et$gap, yy, xlim = range(c(0, et$gap_lo, et$gap_hi, survey_gaps), na.rm = TRUE) + c(-0.02, 0.02), yaxt = "n", pch = 19,
     xlab = "Trump two-party share, no degree minus degree", ylab = "", main = "Goodman ecological estimates of the education gap (95% county bootstrap)")
segments(et$gap_lo, yy, et$gap_hi, yy)
axis(2, yy, et$lab, las = 1, cex.axis = 0.7)
abline(v = survey_gaps, lty = 2, col = c("#1b9e77", "#7570b3", "#d95f02", "#e7298a"))
legend("bottomright", paste0(names(survey_gaps), " ", round(100 * survey_gaps, 1)), lty = 2, col = c("#1b9e77", "#7570b3", "#d95f02", "#e7298a"), bty = "n", cex = 0.7)
dev.off()

# ---- Write ----
fmt_cov <- function(x) sprintf("%.4f", x)
show_disc <- disc_tab %>% filter(statistic %in% c("gradient", "logit_gradient", "fe_slope"))
out <- c("# Framework B: certified results in small areas against the CES, and an ecological estimate of the gap", "",
         sprintf("- Runtime %.1f min; bootstrap B = %d (respondents for B1/B2, counties within states for B3), %d cores", elapsed(), B, n_cores),
         sprintf("- Coverage (precinct polygons cover >= %.0f%% of an area's land, CVAP-weighted): %s of certified two-party votes, %s of NYT precinct votes, %s of adult citizens; %s of CES domain respondents fall in a covered ZCTA (%s in a covered county)",
                 100 * cov_min, fmt_cov(coverage[["two_party_votes_certified"]]), fmt_cov(coverage[["two_party_votes_nyt"]]), fmt_cov(coverage[["cvap"]]),
                 fmt_cov(coverage[["zcta_covered"]]), fmt_cov(coverage[["county_covered"]])),
         sprintf("- CES lookupzip equals lookupzip_post for %s of domain respondents", fmt_cov(coverage[["lookupzip_equals_post"]])), "",
         "CES ZIP to ZCTA (domain respondents):", "", md_table(zip_match_tab), "",
         "NYT precinct votes against certified state returns (MEDSL); states with |ratio - 1| > 0.01 or |share error| > 0.002:", "",
         md_table(state_cmp %>% filter(is.na(ratio_2p) | abs(ratio_2p - 1) > 0.01 | abs(share_error) > 0.002) %>%
                    select(state_po, precincts, ratio_2p, trump_2p_nyt, trump_2p_cert, share_error, generated_share, unplaced_share, point_fallback_share)), "",
         sprintf("- Nationally: NYT two-party votes / certified %.4f; Trump share NYT %.4f vs certified %.4f; generated-boundary precincts hold %.4f of NYT two-party votes",
                 sum(state_cmp$harris_nyt + state_cmp$trump_nyt, na.rm = TRUE) / sum(state_cmp$harris_cert + state_cmp$trump_cert),
                 sum(state_cmp$trump_nyt, na.rm = TRUE) / sum(state_cmp$harris_nyt + state_cmp$trump_nyt, na.rm = TRUE),
                 b24$trump / (b24$harris + b24$trump), sum((prec_tab$harris + prec_tab$trump) * !prec_tab$official) / sum(prec_tab$harris + prec_tab$trump)), "",
         "## Groups (certified side)", "",
         "zcta_state: ZCTAs within each state, fifths of covered adult citizens by degree share (primary); _votes: fifths of two-party votes; _official: only ZCTAs with <= 5% of votes from NYT-generated precinct boundaries; national: fifths of the nation; county_*: counties instead of ZCTAs. trump_2p uses the dasymetric allocation, trump_2p_areal the areal one.", "",
         md_table(group_tab), "",
         "## B1: how much the gradient moves with the individual gap", "",
         "slope: change in the statistic per unit change of the CES raw individual gap when phi moves (curve over phi in [0.5, 2]; interval: per-replicate slope between phi = 0.8 and 1.25). gap_halfwidth = 1.96 se / |slope|: half-width of the individual gap a perfectly unbiased area comparison could pin down. County script reference: slope 0.234, half-width 0.091 (gradient, counties nationally, raking-forced gaps).", "",
         md_table(show_disc), "",
         "Raw gap and APC along phi (primary weight):", "", md_table(phi_to_apc), "",
         "## B2: CES against certified (difference = CES - certified; interval from the respondent bootstrap, certified fixed)", "",
         md_table(b2_tab %>% filter(statistic %in% c("gradient", "logit_gradient", "fe_slope", "topline")) %>% select(-certified_areal)), "",
         "By group (zcta_state):", "", md_table(b2_tab %>% filter(grouping == "zcta_state", grepl("group_", statistic)) %>% select(-certified_areal)), "",
         "Allocation sensitivity of the certified values (dasymetric vs areal):", "",
         md_table(bind_rows(lapply(names(truth), function(nm) data.frame(grouping = nm, statistic = c("gradient", "logit_gradient", "fe_slope"),
           dasymetric = unlist(truth[[nm]][c("gradient", "logit_gradient", "fe_slope")]), areal = unlist(truth_area[[nm]][c("gradient", "logit_gradient", "fe_slope")]))))), "",
         "Paired bootstrap differences between weightings:", "", md_table(paired_tab), "",
         "phi values consistent with the certified value (CES within 1.96 se of it; phi searched in [0.5, 2]; open_below/above = range reaches the end of the search):", "",
         md_table(phi_tab), "",
         "## B3: ecological (Goodman) estimates of Trump's two-party share by education", "",
         "Units:", "", md_table(eco_units), "",
         "Estimates (gap interval: county bootstrap within states; strata_negative = strata with a negative vote rate):", "",
         md_table(eco_tab), "",
         "Duncan-Davis bounds on the national gap:", "", md_table(dd_tab), "",
         "Synthetic check on the real block groups (expected counts; true_gap planted; columns = Goodman estimate by stratification):", "",
         md_table(synth_tab), "",
         "Survey raw gaps for comparison:", "", md_table(data.frame(source = names(survey_gaps), gap_raw = survey_gaps)), "")
writeLines(out, out_file)
saveRDS(list(coverage = coverage, zip_match = zip_match_tab, state_cmp = state_cmp, group_tab = group_tab, truth = truth,
             truth_area = truth_area, est = est, boot_se = boot_se, curve = curve, disc_tab = disc_tab, b2_tab = b2_tab,
             paired_tab = paired_tab, phi_tab = phi_tab, eco_units = eco_units, eco_tab = eco_tab, dd_tab = dd_tab,
             synth_tab = synth_tab, survey_gaps = survey_gaps, dens_cuts = dens_cuts, B = B, runtime_min = elapsed()), rds_file)
cat(out, sep = "\n")
