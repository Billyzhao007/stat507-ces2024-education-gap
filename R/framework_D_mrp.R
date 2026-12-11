# Framework D: multilevel regression and poststratification (MRP) of the 2024 education gap among Harris/Trump voters,
# with the logit shift of Ghitza and Gelman (2013) to certified returns. Two multilevel logistic models are fit to the
# CES (validated turnout among post-wave adult citizens; Trump vote among validated two-party voters), their
# predictions are poststratified to a county frame of adult citizens by education x race x sex x age, and the county
# turnout and Trump logits are then shifted so that each county (or, in a comparison, each state) reproduces its
# certified presidential votes and Trump two-party share. A common logit shift within a county keeps every
# within-county log-odds difference (the calibration theorem of this project), so the shift moves the national gap only
# through between-county composition and the nonlinearity of the logistic scale; the script measures both, and shows
# what the shift cannot do: an education-specific selection on the vote (phi != 1) passes through it untouched.
#
# Sources and the real variable names / codes used:
# - ACS 2019-2023 five-year table-based summary files (data/raw/acs2023_5yr_county/acsdt5y2023-<table>.dat, pipe-
#   delimited, GEO_ID 0500000USssccc counties, 0400000USss states, 1400000USssccctttttt tracts; labels checked against
#   ACS20235YR_Table_Shells.txt in the same folder):
#   B29001 citizens 18+ by age: _E002 18-29, _E003 30-44, _E004 45-64, _E005 65+.
#   B29002 citizens 18+ by education: _E002 <9th, _E003 9-12 no diploma, _E004 HS, _E005 some college, _E006
#     associate's (no degree = _E002.._E006), _E007 bachelor's, _E008 graduate (degree).
#   B05003 and race iterations B05003B (Black alone), B05003D (Asian alone), B05003H (White alone, not Hispanic),
#     B05003I (Hispanic): sex by age by citizenship; citizens 18+ = _E009 + _E011 (male native + naturalized),
#     _E020 + _E022 (female).
#   C15002B/D/H/I: sex by education, residents 25+, same race iterations; male _E003 <HS, _E004 HS, _E005 some college
#     or associate's, _E006 bachelor's or higher; female _E008.._E011 in the same order.
#   B15002: sex by education, all residents 25+; male _E003.._E014 below a bachelor's, _E015.._E018 bachelor's or
#     higher; female _E020.._E031 and _E032.._E035.
# - ACS 2023 1-year PUMS persons (data/raw/acs2023_pums/psam_pusa.csv, psam_pusb.csv): STATE, PUMA (2020 PUMAs), AGEP,
#   CIT 1-4 citizen, SCHL <= 20 no bachelor's, RAC1P 1 White alone, 2 Black alone, 6 Asian alone, HISP 1 not Hispanic,
#   SEX 1 male 2 female, PWGTP (codes as in R/external_benchmarks_2024.R).
# - Census 2020 tract-to-PUMA relationship file (data/raw/census_rel2020/2020_Census_Tract_to_2020_PUMA.txt, public,
#   downloaded below): STATEFP, COUNTYFP, TRACTCE, PUMA5CE.
# - MEDSL county returns (data/raw/medsl_county2024/countypres_2000-2024.tab): state_po, county_fips, year, candidate
#   (2024: KAMALA D HARRIS, DONALD J TRUMP, CHASE OLIVER, OTHER, plus OVERVOTES, UNDERVOTES, SPOILED, TOTAL VOTES CAST,
#   which are not presidential votes), candidatevotes, mode; the TOTAL-mode rule of R/ces2024_county_truth.R.
# - CES 2024: s from R/ces2024_setup_core.R (validated_voter = TS_g2024 1-6, domain, no_degree, race5, age4, female,
#   state, countyfips, vvweight_post).
#
# Geography. Units are counties, except Alaska (MEDSL reports election districts) and Connecticut (the ACS 2023 uses
# planning regions, the returns and the CES the old counties), which are single state units. Kansas City, MO, which
# MEDSL reports apart (county_fips 36000 in 2024, 2938000 in 2020), is the Jackson County part of the city (the Clay
# and Platte parts are counted by those counties) and is added to Jackson County (29095); MEDSL's Shannon
# County, SD (46113) is Oglala Lakota (46102); Kalawao, HI (15005; about 60 adult citizens, no MEDSL row) is left out.
#
# Run from the repo root: Rscript R/framework_D_mrp.R   (15.5 minutes on a shared 8-core machine with 2 cores for the
# draws; FWD_DRAWS=20 for a quick end-to-end run)
set.seed(507)
source("R/ces2024_setup_core.R")
source("R/ces2024_estimators.R")
suppressPackageStartupMessages(library(lme4))

S_draws <- as.integer(Sys.getenv("FWD_DRAWS", "500"))
draw_seeds <- sample.int(.Machine$integer.max, S_draws)
out_file <- "results/framework_D_output.txt"
rds_file <- "results/framework_D.rds"
fig_dir <- "results/figures"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
t_start <- Sys.time()

md_table <- function(df, digits = 4) {
  df[] <- lapply(df, function(x) if (is.numeric(x)) format(round(x, digits), big.mark = ",") else as.character(x))
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}

# ---- Downloads (public files, no login) ----
acs5_dir <- "data/raw/acs2023_5yr_county"
acs5_url <- "https://www2.census.gov/programs-surveys/acs/summary_file/2023/table-based-SF/data/5YRData"
acs5_tables <- c("b29001", "b29002", "b05003", "b05003b", "b05003d", "b05003h", "b05003i",
                 "b15002", "c15002b", "c15002d", "c15002h", "c15002i")
dir.create(acs5_dir, recursive = TRUE, showWarnings = FALSE)
for (t in acs5_tables) {
  f <- file.path(acs5_dir, sprintf("acsdt5y2023-%s.dat", t))
  if (!file.exists(f)) download.file(sprintf("%s/acsdt5y2023-%s.dat", acs5_url, t), f, quiet = TRUE, mode = "wb")
}
rel_file <- "data/raw/census_rel2020/2020_Census_Tract_to_2020_PUMA.txt"
dir.create(dirname(rel_file), recursive = TRUE, showWarnings = FALSE)
if (!file.exists(rel_file))
  download.file("https://www2.census.gov/geo/docs/maps-data/data/rel2020/2020_Census_Tract_to_2020_PUMA.txt",
                rel_file, quiet = TRUE, mode = "wb")

# ---- Units and certified returns ----
state_units <- c(AK = 2L, CT = 9L)
read_acs5 <- function(t) read_delim(file.path(acs5_dir, sprintf("acsdt5y2023-%s.dat", t)), delim = "|",
                                    col_types = cols(GEO_ID = "c", .default = "d"), progress = FALSE)
# only county and state rows are used; other summary levels (non-numeric codes) would only raise coercion warnings
geo_unit <- function(geo) suppressWarnings(case_when(
  substr(geo, 1, 9) == "0500000US" ~ as.integer(substr(geo, 10, 14)),
  substr(geo, 1, 9) == "0400000US" ~ as.integer(substr(geo, 10, 11)) * 1000L,
  TRUE ~ NA_integer_))
b29002_all <- read_acs5("b29002")
units <- b29002_all %>% filter(substr(GEO_ID, 1, 9) == "0500000US") %>% transmute(unit = geo_unit(GEO_ID)) %>%
  filter(!(unit %/% 1000L) %in% c(state_units, 72L), unit != 15005L) %>%
  bind_rows(tibble(unit = state_units * 1000L)) %>%
  mutate(state_fips = unit %/% 1000L) %>% inner_join(fips %>% transmute(state_fips = as.integer(state_fips), state_po),
                                                       by = "state_fips") %>% arrange(unit)
U <- nrow(units)
acs_units <- function(d) { d <- d[match(units$unit, geo_unit(d$GEO_ID)), ]; stopifnot(!anyNA(d$GEO_ID)); d }

unit_of <- function(st, f) {
  f <- as.integer(f)
  f <- ifelse(st == "MO" & f %in% c(36000L, 2938000L), 29095L, ifelse(f == 46113L, 46102L, f))
  ifelse(st %in% names(state_units), state_units[st] * 1000L, f)
}
non_candidates <- c("OVERVOTES", "UNDERVOTES", "SPOILED", "TOTAL VOTES CAST")
cty_raw <- read_tsv("data/raw/medsl_county2024/countypres_2000-2024.tab", show_col_types = FALSE, progress = FALSE) %>%
  filter(year %in% c(2020, 2024), !is.na(county_fips))
votes_by_unit <- function(yr, dem) cty_raw %>% filter(year == yr) %>% group_by(county_fips) %>%
  filter(if (any(mode %in% "TOTAL")) mode %in% "TOTAL" else TRUE) %>%
  summarise(state_po = first(state_po), dem = sum(candidatevotes[grepl(dem, candidate)], na.rm = TRUE),
            trump = sum(candidatevotes[grepl("TRUMP", candidate)], na.rm = TRUE),
            pres = sum(candidatevotes[!candidate %in% non_candidates], na.rm = TRUE), .groups = "drop") %>%
  mutate(unit = unit_of(state_po, county_fips)) %>% group_by(unit) %>%
  summarise(across(c(dem, trump, pres), sum), .groups = "drop")
v24 <- votes_by_unit(2024, "HARRIS"); v20 <- votes_by_unit(2020, "BIDEN")
unit_match <- list(frame_only_2024 = setdiff(units$unit, v24$unit), returns_only_2024 = setdiff(v24$unit, units$unit),
                   frame_only_2020 = setdiff(units$unit, v20$unit), returns_only_2020 = setdiff(v20$unit, units$unit))
stopifnot(lengths(unit_match) == 0)
v24 <- v24[match(units$unit, v24$unit), ]; v20 <- v20[match(units$unit, v20$unit), ]

# ---- Poststratification frame: adult citizens by unit x education x race5 x sex x age4 ----
# The ACS publishes no county table that crosses education with race, sex and age for adult citizens. The frame is
# therefore built in two steps. (1) Seed: C15002 race iterations give, for each county, residents 25+ by race x sex x
# degree; a PUMA-allocated PUMS ratio converts each of these 20 counts into adult citizens of each age group (it
# carries the citizenship rate and the 18-24 share by race, sex and degree, and the age profile of degree holders).
# (2) Raking within each unit to three exact county margins of adult citizens: race5 x sex (B05003 iterations), age4
# (B29001) and degree (B29002). Raking keeps the seed's interactions in odds-ratio form, so the county's own
# education-by-race association (from C15002) survives while every margin is exact for adult citizens.
# Approximations: the education-by-race association is that of residents 25+, not citizens 18+ (the PUMS ratio
# corrects it only at the level of the PUMAs a county lies in); the ACS race iterations count Hispanic Black and
# Hispanic Asian people in "Black alone" and "Asian alone", so their Hispanic share is removed with the PUMA-allocated
# PUMS share; the PUMS is 2023 1-year while the tables are 2019-2023 5-year.
cells <- expand.grid(no_degree = 0:1, race5 = races, female = 0:1, age4 = c("18-29", "30-44", "45-64", "65+"),
                     stringsAsFactors = FALSE)
cell_key <- with(cells, paste(no_degree, race5, female, age4))
ers_key <- unique(with(cells, paste(no_degree, race5, female)))           # education x race x sex, 20 combinations
cell_ers <- match(with(cells, paste(no_degree, race5, female)), ers_key)
K <- nrow(cells)

pums <- bind_rows(lapply(c("psam_pusa.csv", "psam_pusb.csv"), function(f)
  read_csv(file.path("data/raw/acs2023_pums", f), col_select = c(STATE, PUMA, AGEP, CIT, SCHL, RAC1P, HISP, SEX, PWGTP),
           col_types = cols(.default = "i"), progress = FALSE))) %>%
  filter(AGEP >= 18)
stopifnot(!anyNA(pums))
pums_agg <- pums %>%
  transmute(STATE, PUMA, w = PWGTP, cit18 = CIT %in% 1:4, res25 = AGEP >= 25, no_degree = as.integer(SCHL <= 20),
            race5 = case_when(HISP != 1 ~ "Hispanic", RAC1P == 1 ~ "White", RAC1P == 2 ~ "Black", RAC1P == 6 ~ "Asian",
                              TRUE ~ "Other"),
            female = as.integer(SEX == 2), age4 = as.character(cut(AGEP, c(17, 29, 44, 64, Inf), labels = c("18-29", "30-44", "45-64", "65+"))),
            alone = case_when(RAC1P == 2 ~ "Black", RAC1P == 6 ~ "Asian", TRUE ~ "")) %>%
  group_by(STATE, PUMA, cit18, res25, no_degree, race5, female, age4, alone) %>% summarise(w = sum(w), .groups = "drop") %>%
  group_by(STATE, PUMA) %>% mutate(puma_cit18 = sum(w[cit18])) %>% ungroup()
rm(pums); invisible(gc())

# Allocation of PUMAs to units by adult citizens of their tracts (B29002 tract rows); state units take all their PUMAs
rel <- read_csv(rel_file, col_types = cols(.default = "c"), progress = FALSE) %>%
  transmute(tract = paste0(STATEFP, COUNTYFP, TRACTCE), STATE = as.integer(STATEFP), PUMA = as.integer(PUMA5CE))
tract_cvap <- b29002_all %>% filter(substr(GEO_ID, 1, 9) == "1400000US") %>%
  transmute(tract = substr(GEO_ID, 10, 20), cvap = B29002_E001)
unit_puma <- bind_rows(
  tract_cvap %>% inner_join(rel, by = "tract") %>% mutate(unit = as.integer(substr(tract, 1, 5))) %>%
    filter(unit %in% units$unit) %>% group_by(unit, STATE, PUMA) %>% summarise(a = sum(cvap), .groups = "drop"),
  pums_agg %>% filter(STATE %in% state_units) %>% distinct(STATE, PUMA, puma_cit18) %>%
    transmute(unit = STATE * 1000L, STATE, PUMA, a = puma_cit18))
cvap_unit <- acs_units(b29002_all)$B29002_E001
# share of each county's adult citizens (ACS county total) reached by its tracts' allocation; state units excluded
alloc_cov <- (unit_puma %>% group_by(unit) %>% summarise(a = sum(a)))
alloc_cov <- (alloc_cov$a[match(units$unit, alloc_cov$unit)] / cvap_unit)[!units$state_fips %in% state_units]
stopifnot(!anyNA(alloc_cov))
alloc <- unit_puma %>% inner_join(pums_agg, by = c("STATE", "PUMA"), relationship = "many-to-many") %>%
  mutate(v = a * w / puma_cit18) %>%
  group_by(unit, cit18, res25, no_degree, race5, female, age4, alone) %>% summarise(v = sum(v), .groups = "drop")
to_mat <- function(df, keys, key) {
  m <- matrix(0, U, length(keys)); i <- cbind(match(df$unit, units$unit), match(key, keys))
  stopifnot(!anyNA(i)); m[i] <- df$v; m
}
S_cit <- alloc %>% filter(cit18) %>% group_by(unit, no_degree, race5, female, age4) %>% summarise(v = sum(v), .groups = "drop")
S_cit <- to_mat(S_cit, cell_key, with(S_cit, paste(no_degree, race5, female, age4)))
R_res <- alloc %>% filter(res25) %>% group_by(unit, no_degree, race5, female) %>% summarise(v = sum(v), .groups = "drop")
R_res <- to_mat(R_res, ers_key, with(R_res, paste(no_degree, race5, female)))
hisp_share <- function(univ, grp, by) {   # Hispanic share among "Black alone" or "Asian alone", per unit and `by`
  d <- alloc %>% filter(.data[[univ]], alone == grp) %>% group_by(unit, across(all_of(by))) %>%
    summarise(v = sum(v[race5 == "Hispanic"]) / sum(v), .groups = "drop")
  keys <- if (length(by) == 1) c("0", "1") else c("0 0", "0 1", "1 0", "1 1")
  to_mat(d, keys, do.call(paste, d[by]))
}
hc <- list(Black = hisp_share("cit18", "Black", "female"), Asian = hisp_share("cit18", "Asian", "female"))
hr <- list(Black = hisp_share("res25", "Black", c("no_degree", "female")),
           Asian = hisp_share("res25", "Asian", c("no_degree", "female")))

# Residents 25+ by degree x race5 x sex (C15002 race iterations, B15002 total)
edu_sex <- function(t) {
  d <- acs_units(read_acs5(t)); g <- function(i) rowSums(as.matrix(d[sprintf("%s_E%03d", toupper(t), i)]))
  if (t == "b15002") return(cbind(g(15:18), g(3:14), g(32:35), g(20:31)))    # degree/no degree, male then female
  cbind(g(6), g(3:5), g(11), g(8:10))
}
c15 <- lapply(c(White = "c15002h", Hispanic = "c15002i", Black = "c15002b", Asian = "c15002d", Total = "b15002"), edu_sex)
es_cols <- c("0 0", "1 0", "0 1", "1 1")                                  # "no_degree female" order of the columns
c15$Black <- c15$Black * (1 - hr$Black[, match(es_cols, c("0 0", "0 1", "1 0", "1 1"))])
c15$Asian <- c15$Asian * (1 - hr$Asian[, match(es_cols, c("0 0", "0 1", "1 0", "1 1"))])
c15$Other <- pmax(c15$Total - c15$White - c15$Hispanic - c15$Black - c15$Asian, 0)   # matrix first: pmax keeps its dim
C15 <- matrix(0, U, length(ers_key))
for (r in races) for (j in seq_along(es_cols)) {
  ed <- substr(es_cols[j], 1, 1); fe <- substr(es_cols[j], 3, 3)
  C15[, match(paste(ed, r, fe), ers_key)] <- c15[[r]][, j]
}

# Seed: C15 count x (adult citizens of the age group per resident 25+), PUMA-allocated; state ratio where the
# allocation has no PUMS residents in the combination; plus a negligible national prior so no margin is unreachable
ratio <- S_cit / R_res[, cell_ers]
st_idx <- match(units$state_po, sort(unique(units$state_po)))
ratio_st <- rowsum(S_cit, st_idx) / rowsum(R_res, st_idx)[, cell_ers]
bad <- !is.finite(ratio)
ratio[bad] <- ratio_st[st_idx, ][bad]
ratio[!is.finite(ratio)] <- 0
nat_share <- colSums(S_cit) / sum(S_cit)
seed <- C15[, cell_ers] * ratio + 1e-4 * outer(cvap_unit, nat_share)

# Margins of adult citizens
b29001 <- acs_units(read_acs5("b29001")); b29002 <- acs_units(b29002_all)
cit18_sex <- function(t) { d <- acs_units(read_acs5(t)); T <- toupper(t)
  cbind(d[[paste0(T, "_E009")]] + d[[paste0(T, "_E011")]], d[[paste0(T, "_E020")]] + d[[paste0(T, "_E022")]]) }
rs <- lapply(c(White = "b05003h", Hispanic = "b05003i", Black = "b05003b", Asian = "b05003d", Total = "b05003"), cit18_sex)
rs$Black <- rs$Black * (1 - hc$Black); rs$Asian <- rs$Asian * (1 - hc$Asian)
rs$Other <- pmax(rs$Total - rs$White - rs$Hispanic - rs$Black - rs$Asian, 0)
race_sex_key <- c(outer(races, 0:1, paste))
T_race <- do.call(cbind, lapply(0:1, function(fe) sapply(races, function(r) rs[[r]][, fe + 1])))
T_race <- T_race * cvap_unit / rowSums(T_race)          # B05003 and B29002 totals differ by sampling only
T_age <- as.matrix(b29001[sprintf("B29001_E%03d", 2:5)])
T_age <- T_age * cvap_unit / rowSums(T_age)
T_edu <- cbind(rowSums(as.matrix(b29002[sprintf("B29002_E%03d", 7:8)])), rowSums(as.matrix(b29002[sprintf("B29002_E%03d", 2:6)])))
stopifnot(abs(rowSums(T_edu) - cvap_unit) < 1e-6, abs(b29001$B29001_E001 / cvap_unit - 1) < 1e-3)
margins <- list(race_sex = list(map = match(with(cells, paste(race5, female)), race_sex_key), target = T_race),
                age = list(map = match(cells$age4, c("18-29", "30-44", "45-64", "65+")), target = T_age),
                edu = list(map = cells$no_degree + 1L, target = T_edu))
rake_units <- function(N, margins, maxit = 5000, tol = 1e-8) {
  ind <- lapply(margins, function(m) outer(m$map, seq_len(ncol(m$target)), "=="))
  for (it in seq_len(maxit)) {
    for (k in seq_along(margins)) {
      f <- margins[[k]]$target / (N %*% ind[[k]]); f[!is.finite(f)] <- 0
      N <- N * f[, margins[[k]]$map]
    }
    err <- max(vapply(seq_along(margins), function(k) max(abs(N %*% ind[[k]] - margins[[k]]$target) / cvap_unit), 0))
    if (err < tol) return(list(N = N, iterations = it, max_rel_error = err))
  }
  list(N = N, iterations = maxit, max_rel_error = err)
}
rk <- rake_units(seed, margins)
Nmat <- rk$N
frame_check <- c(units = U, ipf_iterations = rk$iterations, ipf_max_rel_error = rk$max_rel_error,
                 frame_cvap = sum(Nmat), acs5_us_cvap = b29002_all$B29002_E001[b29002_all$GEO_ID == "0100000US"],
                 frame_over_us = sum(Nmat) / b29002_all$B29002_E001[b29002_all$GEO_ID == "0100000US"],
                 max_abs_unit_total_diff = max(abs(rowSums(Nmat) - cvap_unit)),
                 alloc_coverage_min = min(alloc_cov), alloc_coverage_max = max(alloc_cov),
                 seed_share_from_prior = sum(1e-4 * cvap_unit) / sum(seed),
                 other_race_clamped_units = sum(rs$Total - rs$White - rs$Hispanic - rs$Black - rs$Asian < 0))

# Validation of the national cross-classification: frame against the 2023 1-year PUMS (citizens 18+) and the frame's
# degree share by race against C15002 (residents 25+, a different universe, shown for scale)
pums_nat <- pums_agg %>% filter(cit18) %>% group_by(no_degree, race5) %>% summarise(v = sum(w), .groups = "drop")
frame_nat <- tibble(no_degree = cells$no_degree, race5 = cells$race5, v = colSums(Nmat)) %>%
  group_by(no_degree, race5) %>% summarise(v = sum(v), .groups = "drop")
frame_val <- frame_nat %>% rename(frame = v) %>% inner_join(pums_nat %>% rename(pums_1yr = v), by = c("no_degree", "race5")) %>%
  mutate(frame_share = frame / sum(frame), pums_share = pums_1yr / sum(pums_1yr)) %>%
  group_by(race5) %>% mutate(frame_degree_share_in_race = frame[no_degree == 0] / sum(frame),
                             pums_degree_share_in_race = pums_1yr[no_degree == 0] / sum(pums_1yr)) %>% ungroup() %>%
  mutate(c15_degree_share_25plus = vapply(race5, function(r) sum(c15[[r]][, c(1, 3)]) / sum(c15[[r]]), 0)) %>%
  arrange(race5, no_degree)
# county-level: degree share of adult citizens by race in the frame against residents 25+ in C15002 (correlation)
deg_by_race <- sapply(races, function(r) {
  fr <- rowSums(Nmat[, cells$race5 == r & cells$no_degree == 0]) / rowSums(Nmat[, cells$race5 == r])
  cc <- rowSums(c15[[r]][, c(1, 3)]) / rowSums(c15[[r]])
  ok <- is.finite(fr) & is.finite(cc) & rowSums(Nmat[, cells$race5 == r]) > 1000
  c(counties_over_1000 = sum(ok), cor_with_c15 = cor(fr[ok], cc[ok]), mean_frame = mean(fr[ok]), mean_c15 = mean(cc[ok]))
})

# ---- Unit covariates (group-level predictors of the multilevel models) ----
unit_cov <- tibble(unit = units$unit, state_po = units$state_po, cvap = cvap_unit, deg = T_edu[, 1],
                   d20 = v20$dem, t20 = v20$trump, p20 = v20$pres)
# shares clamped because a few tiny counties sit at the edge (Loving, TX: 54 adult citizens, no degree holder in the
# ACS, more 2020 votes than 2023 adult citizens)
cov_tab <- function(d) d %>% mutate(z_deg_raw = qlogis(pmax(deg / cvap, 0.02)), z_rep20_raw = qlogis(t20 / (d20 + t20)),
                                    z_turn20_raw = qlogis(pmin(p20 / cvap, 0.95)))
cu <- cov_tab(unit_cov)
mu <- sapply(cu[c("z_deg_raw", "z_rep20_raw", "z_turn20_raw")], mean); sdv <- sapply(cu[c("z_deg_raw", "z_rep20_raw", "z_turn20_raw")], sd)
std_cov <- function(d) d %>% transmute(unit, z_deg = (z_deg_raw - mu[1]) / sdv[1], z_rep20 = (z_rep20_raw - mu[2]) / sdv[2],
                                        z_turn20 = (z_turn20_raw - mu[3]) / sdv[3])
# respondents whose county is not a frame unit get a per-state "unknown" unit with their state's covariates
unknown_cov <- unit_cov %>% group_by(state_po) %>% summarise(across(c(cvap, deg, d20, t20, p20), sum), .groups = "drop") %>%
  inner_join(fips %>% transmute(state_po, unit = as.integer(state_fips) * 1000L + 999L), by = "state_po")
covs <- bind_rows(std_cov(cu), std_cov(cov_tab(unknown_cov)))

# ---- CES model data ----
# Unweighted MRP with the design variables (education, race, age, sex, state, county) in the model, as is standard:
# the cells are then poststratified to the population, which is what the weights would do. The CES weight also
# carries recalled 2020 vote and other political variables that no county frame by education has, so a weighted
# vote model is shown as a sensitivity. Turnout: unmatched respondents count as non-voters (CES convention, as in
# validated_voter); the logit shift to certified totals absorbs the level of over-reporting and over-participation.
s$unit <- with(s, ifelse(state %in% names(state_units), state_units[state] * 1000L,
                         ifelse(countyfips %in% 46113, 46102L, as.integer(countyfips))))
s$unit[is.na(s$unit) | !s$unit %in% units$unit] <- as.integer(s$inputstate[is.na(s$unit) | !s$unit %in% units$unit]) * 1000L + 999L
unknown_resp <- c(all = sum(s$unit %% 1000 == 999), domain = sum(s$unit[s$domain] %% 1000 == 999))
agg <- function(d, y, w = rep(1, nrow(d))) {
  d$.y <- y * w; d$.n <- w
  d %>% group_by(unit, state, no_degree, race5, age4, female) %>% summarise(resp = n(), y = sum(.y), n = sum(.n), .groups = "drop") %>%
    mutate(state_edu = paste(state, no_degree), unit = as.character(unit)) %>%
    left_join(covs %>% mutate(unit = as.character(unit)), by = "unit")
}
md_turn <- agg(s, as.integer(s$validated_voter))
dom <- s[s$domain, ]
md_vote <- agg(dom, dom$trump)
stopifnot(!anyNA(md_turn), !anyNA(md_vote))
fixed_rhs <- ~ no_degree * (race5 + age4 + female + z_deg + z_rep20) + z_turn20
form <- update(fixed_rhs, cbind(y, n - y) ~ . + (1 | state) + (1 | unit) + (1 | state_edu))
# nloptwrap: a Laplace fit takes well under a minute (bobyqa ran for over ten minutes on the four fits)
ctrl <- glmerControl(optimizer = "nloptwrap")
fit_glmer <- function(d) {
  t0 <- Sys.time()
  f <- suppressWarnings(glmer(form, data = d, family = binomial, control = ctrl))  # warnings are read from optinfo below
  attr(f, "seconds") <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  f
}
fit_turn <- fit_glmer(md_turn)
fit_vote <- fit_glmer(md_vote)
# sensitivity: vote model with the CES weight vvweight_post (normalised to mean 1; pseudo-likelihood, non-integer counts)
w_dom <- dom$vvweight_post / mean(dom$vvweight_post)
fit_vote_w <- fit_glmer(agg(dom, dom$trump, w_dom))
# check of the offset representation of phi below: refit with tilt() weights at phi = 0.625 (Delta = 0 tipping point)
w_tilt <- tilt(s, rep(1, nrow(s)), 0.625)[s$domain]
fit_vote_tilt <- fit_glmer(agg(dom, dom$trump, w_tilt))

diag_fit <- function(f, nm) {
  vc <- sapply(VarCorr(f), function(v) unname(attr(v, "stddev")))
  msg <- c(f@optinfo$conv$lme4$messages, f@optinfo$warnings)
  data.frame(model = nm, rows = nrow(f@frame), respondents = sum(f@frame[[1]][, 1] + f@frame[[1]][, 2]),
             units_with_resp = nlevels(f@flist$unit), sd_unit = vc[["unit"]], sd_state = vc[["state"]],
             sd_state_edu = vc[["state_edu"]], singular = isSingular(f), seconds = attr(f, "seconds"),
             converged = if (length(msg)) paste(unlist(msg), collapse = "; ") else "ok", row.names = NULL)
}
diag_tab <- bind_rows(diag_fit(fit_turn, "turnout"), diag_fit(fit_vote, "vote"),
                      diag_fit(fit_vote_w, "vote, vvweight_post"), diag_fit(fit_vote_tilt, "vote, tilt phi=0.625"))
fe_tab <- data.frame(term = names(fixef(fit_vote)), turnout = fixef(fit_turn), se_t = sqrt(diag(as.matrix(vcov(fit_turn)))),
                     vote = fixef(fit_vote), se_v = sqrt(diag(as.matrix(vcov(fit_vote)))), row.names = NULL)
# in-sample calibration by education x race (respondent counts; unweighted)
calib <- function(f, d) d %>% mutate(fit = fitted(f) * n) %>% group_by(no_degree, race5) %>%
  summarise(observed = sum(y) / sum(n), fitted = sum(fit) / sum(n), .groups = "drop")
calib_tab <- calib(fit_turn, md_turn) %>% rename(turnout_obs = observed, turnout_fit = fitted) %>%
  inner_join(calib(fit_vote, md_vote) %>% rename(trump_obs = observed, trump_fit = fitted), by = c("no_degree", "race5"))

# ---- Frame in long form and linear predictors ----
row_unit <- rep(seq_len(U), each = K)
row_cell <- rep(seq_len(K), U)
frame <- tibble(no_degree = cells$no_degree[row_cell], race5 = factor(cells$race5[row_cell], levels = races),
                age4 = factor(cells$age4[row_cell], levels = levels(s$age4)), female = cells$female[row_cell]) %>%
  bind_cols(covs[match(units$unit, covs$unit), c("z_deg", "z_rep20", "z_turn20")][row_unit, ])
N <- as.vector(t(Nmat))
X <- model.matrix(fixed_rhs, frame)
stopifnot(setequal(colnames(X), names(fixef(fit_vote))), identical(names(fixef(fit_vote)), names(fixef(fit_turn))))
X <- X[, names(fixef(fit_vote))]
nd <- frame$no_degree == 1
white <- frame$race5 == "White"
row_state <- st_idx[row_unit]
state_lv <- sort(unique(units$state_po))
row_se <- row_state + length(state_lv) * frame$no_degree
i_d <- which(cells$no_degree[row_cell] == 0); i_nd <- i_d + 1L      # degree / no-degree cells of the same stratum
stopifnot(all(row_unit[i_d] == row_unit[i_nd]), all(nd[i_nd]), !any(nd[i_d]))

# Linear predictor of a fitted model on the frame: plug-in (fixed effects and conditional modes) or one parametric
# draw (fixed effects from N(beta, vcov), each random effect from N(mode, conditional variance), as arm::sim does;
# frame units without respondents get N(0, sd_unit^2)). Omitted: uncertainty in the variance components, the
# correlation between fixed and random effects, the frame's ACS sampling error, and any selection bias.
make_lp <- function(f) {
  b <- fixef(f); Lb <- t(chol(as.matrix(vcov(f))))
  rr <- ranef(f, condVar = TRUE); vc <- sapply(VarCorr(f), function(v) unname(attr(v, "stddev")))
  term <- function(nm, lv) {
    r <- rr[[nm]]; i <- match(lv, rownames(r)); pv <- attr(r, "postVar")[1, 1, ]
    list(mode = ifelse(is.na(i), 0, r[i, 1]), sd = ifelse(is.na(i), vc[[nm]], sqrt(pv[i])))
  }
  tu <- term("unit", as.character(units$unit)); ts <- term("state", state_lv)
  tse <- term("state_edu", c(paste(state_lv, 0), paste(state_lv, 1)))
  xb <- drop(X %*% b)
  function(draw = FALSE) {
    if (!draw) return(xb + tu$mode[row_unit] + ts$mode[row_state] + tse$mode[row_se])
    bb <- b + drop(Lb %*% rnorm(length(b)))
    drop(X %*% bb) + (tu$mode + tu$sd * rnorm(U))[row_unit] + (ts$mode + ts$sd * rnorm(length(state_lv)))[row_state] +
      (tse$mode + tse$sd * rnorm(2 * length(state_lv)))[row_se]
  }
}
lp_turn <- make_lp(fit_turn); lp_vote <- make_lp(fit_vote)

# ---- Logit shift ----
# Frame rows are unit-major (K cells per unit), so group sums are column sums of a K x U matrix
usum <- function(x) .colSums(x, K, U)
levels_sh <- list(unit = list(sum = usum, rows = function(d) rep(d, each = K)),
                  state = list(sum = function(x) rowsum(usum(x), st_idx)[, 1], rows = function(d) rep(d[st_idx], each = K)),
                  nation = list(sum = sum, rows = function(d) d))
# Newton steps for one additive logit shift per group, so that the group sums of w * plogis(eta + d) hit the targets
newton_shift <- function(eta, w, level, target) {
  L <- levels_sh[[level]]; d <- numeric(length(target))
  for (it in 1:100) {
    p <- plogis(eta + L$rows(d))
    step <- (L$sum(w * p) - target) / L$sum(w * p * (1 - p))
    step <- pmax(-2, pmin(2, step)); d <- d - step
    if (max(abs(step)) < 1e-10) return(d)
  }
  stop("logit shift did not converge")
}
# In small counties the 2019-2023 ACS count of adult citizens is noisy and certified votes can exceed it (25 counties
# above 90%, Loving, TX at 395%); the turnout target is capped at 95% of the frame's adult citizens there, which
# leaves those counties' Trump-share targets untouched. States are never capped.
cert_unit <- tibble(pres = v24$pres, pres_t = pmin(v24$pres, 0.95 * cvap_unit), two = v24$dem + v24$trump, trump = v24$trump)
cert_state <- cert_unit %>% mutate(g = st_idx) %>% group_by(g) %>% summarise(across(everything(), sum)) %>% arrange(g) %>%
  mutate(pres_t = pres)
stopifnot(nrow(cert_state) == length(state_lv))
turnout_cap <- c(units_capped = sum(cert_unit$pres_t < cert_unit$pres),
                 votes_removed_share = sum(cert_unit$pres - cert_unit$pres_t) / sum(cert_unit$pres))
# Scenario: "none" (i), "state" (ii) or "unit" (iii). Turnout logits are shifted so predicted voters match certified
# presidential votes; two-party voters are those voters times the group's certified two-party fraction (assumed equal
# across cells within the group; in (i) no fraction is applied); Trump logits are then shifted to the certified share.
scenario <- function(eta_t, eta_v, level) {
  if (level == "none") return(list(V = N * plogis(eta_t), P = plogis(eta_v), eta = eta_v, dT = 0, dV = 0))
  L <- levels_sh[[level]]
  ct <- if (level == "state") cert_state else cert_unit
  dT <- newton_shift(eta_t, N, level, ct$pres_t)
  V <- N * plogis(eta_t + L$rows(dT)) * L$rows(ct$two / ct$pres)
  dV <- newton_shift(eta_v, V, level, ct$trump / ct$two * L$sum(V))
  list(V = V, P = plogis(eta_v + L$rows(dV)), eta = eta_v + L$rows(dV), dT = dT, dV = dV)
}
ndn <- as.numeric(nd); whn <- as.numeric(white)
gap_of <- function(V, P, m_nd = ndn, m_d = 1 - ndn) {
  vp <- V * P
  sum(vp * m_nd) / sum(V * m_nd) - sum(vp * m_d) / sum(V * m_d)
}
stats_of <- function(sc) {
  V <- sc$V; P <- sc$P; W <- V[i_nd] + V[i_d]; wh <- whn[i_d]; dp <- P[i_nd] - P[i_d]
  c(trump_no_degree = sum(V * P * ndn) / sum(V * ndn), trump_degree = sum(V * P * (1 - ndn)) / sum(V * (1 - ndn)),
    gap = gap_of(V, P), gap_white = gap_of(V, P, ndn * whn, (1 - ndn) * whn),
    apc = sum(W * dp) / sum(W), apc_white = sum(W * dp * wh) / sum(W * wh),
    mean_logodds_diff = sum(W * (sc$eta[i_nd] - sc$eta[i_d])) / sum(W),
    topline_trump = sum(V * P) / sum(V), no_degree_share = sum(V * ndn) / sum(V), voters_over_cvap = sum(V) / sum(N))
}
# Decomposition of the change in the gap from scenario A to B: the turnout shift (B's voters, A's vote probabilities),
# then the vote shift with B's voters, split into a between-county part (each county's change in Trump share times
# the difference between the shares of no-degree and degree voters living there) and a within-county remainder, which
# is zero on the log-odds scale and comes only from the nonlinearity of the logistic function.
decomp <- function(A, B) {
  g_AA <- gap_of(A$V, A$P); g_BA <- gap_of(B$V, A$P); g_BB <- gap_of(B$V, B$P)
  vnd <- usum(B$V * ndn); vd <- usum(B$V * (1 - ndn))
  dp <- (usum(B$V * B$P) - usum(B$V * A$P)) / usum(B$V)
  between <- sum(dp * (vnd / sum(vnd) - vd / sum(vd)))
  c(total = g_BB - g_AA, turnout_composition = g_BA - g_AA, vote_between_county = between,
    vote_within_nonlinear = g_BB - g_BA - between)
}
unit_fit <- function(sc) {   # county predictions against certified returns
  v <- usum(sc$V); tr <- usum(sc$V * sc$P) / v
  cert_t <- cert_unit$trump / cert_unit$two; wv <- cert_unit$two / sum(cert_unit$two)
  turn_pred <- v / cvap_unit; turn_cert <- cert_unit$pres / cvap_unit
  c(share_rmse = sqrt(sum(wv * (tr - cert_t)^2)), share_bias = sum(wv * (tr - cert_t)), share_cor = cov.wt(cbind(tr, cert_t), wv, cor = TRUE)$cor[1, 2],
    turnout_rmse = sqrt(sum(wv * (turn_pred - turn_cert)^2)), turnout_bias = sum(wv * (turn_pred - turn_cert)))
}
run_all <- function(eta_t, eta_v) {
  sc <- lapply(c(i_none = "none", ii_state = "state", iii_county = "unit"), function(l) scenario(eta_t, eta_v, l))
  list(sc = sc, stats = sapply(sc, stats_of),
       dec = cbind(ii_minus_i = decomp(sc$i_none, sc$ii_state), iii_minus_ii = decomp(sc$ii_state, sc$iii_county),
                   iii_minus_i = decomp(sc$i_none, sc$iii_county)),
       fit_i = unit_fit(sc$i_none), fit_ii = unit_fit(sc$ii_state))
}

# ---- Plug-in estimates ----
eta_t0 <- lp_turn(); eta_v0 <- lp_vote()
pt <- run_all(eta_t0, eta_v0)
shift_summary <- with(pt$sc, rbind(
  turnout_state = c(mean = mean(ii_state$dT), sd = sd(ii_state$dT), min = min(ii_state$dT), max = max(ii_state$dT)),
  turnout_county = c(mean = weighted.mean(iii_county$dT, cvap_unit), sd = sd(iii_county$dT), min = min(iii_county$dT), max = max(iii_county$dT)),
  vote_state = c(mean = mean(ii_state$dV), sd = sd(ii_state$dV), min = min(ii_state$dV), max = max(ii_state$dV)),
  vote_county = c(mean = weighted.mean(iii_county$dV, cert_unit$two), sd = sd(iii_county$dV), min = min(iii_county$dV), max = max(iii_county$dV))))
# state-level fit of (i): predicted presidential turnout (validated-vote model) and Trump share against certified
st_i <- with(pt$sc$i_none, tibble(state = state_lv, cvap = rowsum(N, row_state)[, 1], pred_votes = rowsum(V, row_state)[, 1],
                                  pred_trump = rowsum(V * P, row_state)[, 1] / pred_votes)) %>%
  mutate(cert_turnout = cert_state$pres / cvap, pred_turnout = pred_votes / cvap, cert_trump = cert_state$trump / cert_state$two)
state_fit_i <- with(st_i, c(nat_pred_turnout = sum(pred_votes) / sum(cvap), nat_cert_turnout = sum(cert_state$pres) / sum(cvap),
                            turnout_mae = mean(abs(pred_turnout - cert_turnout)), turnout_cor = cor(pred_turnout, cert_turnout),
                            trump_mae = mean(abs(pred_trump - cert_trump)), trump_cor = cor(pred_trump, cert_trump),
                            nat_pred_trump = sum(pred_votes * pred_trump) / sum(pred_votes),
                            nat_cert_trump = sum(cert_state$trump) / sum(cert_state$two)))

# Weighted vote model and the tilt refit (plug-in)
pt_w <- run_all(eta_t0, make_lp(fit_vote_w)())
pt_tilt_refit <- run_all(eta_t0, make_lp(fit_vote_tilt)())

# ---- What the shift cannot see: education-specific selection (phi) ----
# Correcting a selection that leaves Trump voters under-represented by an odds factor phi times larger without a
# degree than with one adds +log(phi)/2 to the Trump logit of no-degree cells and -log(phi)/2 to degree cells (plus a
# common constant): the offset form of tilt(). In (i) the constant keeps the national Trump share; in (ii)/(iii) the
# shift absorbs it. The certified returns would discriminate phi only through how county results co-vary with county
# education beyond the model's county predictors (an ecological signal): the county fit under the state shift is
# tracked against phi and compared with its spread across parametric draws.
phi_eta <- function(eta_v, phi) eta_v + ifelse(nd, 0.5, -0.5) * log(phi)
phi_run <- function(phi, eta_t = eta_t0, eta_v = eta_v0) {
  ev <- phi_eta(eta_v, phi)
  base <- scenario(eta_t, eta_v, "none"); top <- sum(base$V * base$P)
  c0 <- newton_shift(ev, base$V, "nation", top)
  i_sc <- list(V = base$V, P = plogis(ev + c0), eta = ev + c0)
  ii <- scenario(eta_t, ev, "state"); iii <- scenario(eta_t, ev, "unit")
  c(phi = phi, gap_i = gap_of(i_sc$V, i_sc$P), gap_ii = gap_of(ii$V, ii$P), gap_iii = gap_of(iii$V, iii$P),
    apc_iii = stats_of(iii)[["apc"]], county_rmse_ii = unit_fit(ii)[["share_rmse"]], county_cor_ii = unit_fit(ii)[["share_cor"]])
}
phi_grid <- c(0.5, 0.625, 0.8, 1, 1.25, 1.6, 2)
phi_tab <- as.data.frame(t(sapply(phi_grid, phi_run)))
phi_fine <- as.data.frame(t(sapply(exp(seq(log(0.4), log(2.5), length.out = 41)), phi_run)))
slope_logphi <- sapply(c("gap_i", "gap_ii", "gap_iii"), function(v) unname(coef(lm(phi_fine[[v]] ~ log(phi_fine$phi)))[2]))
offset_vs_refit <- c(gap_iii_offset = phi_tab$gap_iii[phi_tab$phi == 0.625], gap_iii_refit = pt_tilt_refit$stats["gap", "iii_county"],
                     apc_iii_offset = phi_tab$apc_iii[phi_tab$phi == 0.625], apc_iii_refit = pt_tilt_refit$stats["apc", "iii_county"])
# Rival explanation for the ecological signal: a contextual effect of county education on the Trump logit, equal for
# voters with and without a degree (kappa x standardised county degree logit). For each phi, kappa is chosen to
# minimise the county RMSE under the state shift. If the profile is flat in phi, the county returns cannot tell an
# individual-level gap (phi) from a county-level contextual effect. Under the county shift kappa is absorbed exactly,
# so the gap in (iii) depends on phi alone.
zdeg_row <- frame$z_deg
ctx_rmse <- function(kappa, phi) unit_fit(scenario(eta_t0, phi_eta(eta_v0, phi) + kappa * zdeg_row, "state"))[["share_rmse"]]
ctx_profile <- as.data.frame(t(sapply(c(0.5, 0.625, 0.8, 1, 1.25, 1.6, 2, 2.5), function(phi) {
  o <- optimize(function(k) ctx_rmse(k, phi), c(-1.5, 1.5), tol = 1e-4)
  c(phi = phi, best_kappa = o$minimum, county_rmse_ii = o$objective, rmse_kappa0 = ctx_rmse(0, phi))
})))

# ---- Parametric draws ----
n_cores <- if (.Platform$OS.type == "windows") 1L else min(2, max(1, parallel::detectCores() - 1))   # results do not depend on it (one seed per draw)
t_draw <- Sys.time()
draws <- parallel::mclapply(seq_len(S_draws), function(k) {
  set.seed(draw_seeds[k])
  r <- run_all(lp_turn(TRUE), lp_vote(TRUE))
  list(stats = r$stats, dec = r$dec, fit_ii = r$fit_ii)
}, mc.cores = n_cores)
stopifnot(all(vapply(draws, is.list, TRUE)))
draw_seconds <- as.numeric(difftime(Sys.time(), t_draw, units = "secs"))
D_stats <- simplify2array(lapply(draws, `[[`, "stats"))
D_dec <- simplify2array(lapply(draws, `[[`, "dec"))
D_fit <- sapply(draws, `[[`, "fit_ii")
interval_tab <- function(point, D, rows, scale = 100) bind_rows(lapply(rows, function(r) bind_rows(lapply(colnames(point), function(sc)
  data.frame(quantity = r, scenario = sc, estimate = scale * point[r, sc], draw_mean = scale * mean(D[r, sc, ]),
             lo95 = scale * quantile(D[r, sc, ], 0.025), hi95 = scale * quantile(D[r, sc, ], 0.975), row.names = NULL)))))
main_rows <- c("trump_no_degree", "trump_degree", "gap", "gap_white", "apc", "apc_white", "mean_logodds_diff",
               "topline_trump", "no_degree_share", "voters_over_cvap")
main_tab <- interval_tab(pt$stats, D_stats, main_rows)
main_tab[main_tab$quantity == "mean_logodds_diff", c("estimate", "draw_mean", "lo95", "hi95")] <-
  main_tab[main_tab$quantity == "mean_logodds_diff", c("estimate", "draw_mean", "lo95", "hi95")] / 100   # logit units
dec_tab <- interval_tab(pt$dec, D_dec, rownames(pt$dec))
paired_diff <- function(a, b, stat) { d <- 100 * (D_stats[stat, a, ] - D_stats[stat, b, ])
  data.frame(stat = stat, contrast = paste(a, "-", b), estimate = 100 * (pt$stats[stat, a] - pt$stats[stat, b]),
             lo95 = quantile(d, 0.025), hi95 = quantile(d, 0.975), row.names = NULL) }
paired_tab <- bind_rows(lapply(c("gap", "gap_white", "apc"), function(st) bind_rows(
  paired_diff("ii_state", "i_none", st), paired_diff("iii_county", "ii_state", st), paired_diff("iii_county", "i_none", st))))
# discriminating power of the county returns for phi: change in county RMSE (state shift) across phi in [0.625, 1.6]
# against its draw-to-draw spread at phi = 1
rmse_range <- range(phi_tab$county_rmse_ii[phi_tab$phi >= 0.625 & phi_tab$phi <= 1.6])
phi_power <- c(rmse_at_phi1 = phi_tab$county_rmse_ii[phi_tab$phi == 1], rmse_min_over_grid = min(phi_fine$county_rmse_ii),
               phi_at_min_rmse = phi_fine$phi[which.min(phi_fine$county_rmse_ii)],
               rmse_change_0.625_to_1.6 = diff(rmse_range), rmse_draw_sd = sd(D_fit["share_rmse", ]))

# ---- CES design-based reference (R/ces2024_estimators.R) ----
ref <- rbind(vvweight_post = est_one(s, s$vvweight_post), unweighted = est_one(s, rep(1, nrow(s))))[, c("gap_raw", "gap_white", "apc", "apc_white", "topline_harris")]

# ---- Figures ----
png(file.path(fig_dir, "framework_D_phi.png"), width = 1600, height = 700, res = 150)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2, 1))
matplot(log(phi_fine$phi), 100 * as.matrix(phi_fine[c("gap_i", "gap_ii", "gap_iii")]), type = "l", lty = 1:3, col = c(1, 2, 4),
        xaxt = "n", xlab = expression(phi), ylab = "Gap in Trump share (points)", main = "MRP gap against phi")
axis(1, at = log(phi_grid), labels = phi_grid); abline(h = 0, col = "grey"); abline(v = 0, col = "grey", lty = 3)
legend("topleft", c("(i) no shift", "(ii) state shift", "(iii) county shift"), lty = 1:3, col = c(1, 2, 4), bty = "n")
plot(log(phi_fine$phi), 100 * phi_fine$county_rmse_ii, type = "l", xaxt = "n", xlab = expression(phi),
     ylab = "County RMSE of Trump share (points)", main = "County fit after state shift")
axis(1, at = log(phi_grid), labels = phi_grid)
abline(h = 100 * (phi_power["rmse_at_phi1"] + c(-1, 1) * phi_power["rmse_draw_sd"]), lty = 3, col = "grey40")
dev.off()
png(file.path(fig_dir, "framework_D_county_fit.png"), width = 1600, height = 800, res = 150)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2, 1))
for (sc in c("i_none", "ii_state")) {
  x <- pt$sc[[sc]]; tr <- rowsum(x$V * x$P, row_unit)[, 1] / rowsum(x$V, row_unit)[, 1]
  plot(cert_unit$trump / cert_unit$two, tr, pch = 16, cex = 0.3 + 2 * sqrt(cert_unit$two / max(cert_unit$two)), col = rgb(0, 0, 0, 0.3),
       xlab = "Certified Trump two-party share", ylab = "MRP prediction", main = c(i_none = "(i) no shift", ii_state = "(ii) state shift")[sc])
  abline(0, 1, col = 2)
}
dev.off()

# ---- Write ----
runtime_min <- as.numeric(difftime(Sys.time(), t_start, units = "mins"))
out <- c("# Framework D: MRP with county logit shift (CES 2024, ACS 2019-2023, certified county returns)", "",
         sprintf("Runtime %.1f minutes (%d parametric draws, %.0f seconds). Percentages in points unless noted.", runtime_min, S_draws, draw_seconds), "",
         "## Frame", "", "Construction checks (units: counties, AK and CT as single units):", "",
         md_table(data.frame(check = names(frame_check), value = unname(frame_check)), 6), "",
         "Unit matching between the ACS frame and MEDSL returns (empty = all matched):", "",
         paste0("- ", names(unit_match), ": ", vapply(unit_match, function(x) if (length(x)) paste(x, collapse = ", ") else "none", "")), "",
         "National adult citizens by degree x race: frame (ACS 2019-2023 margins) against the 2023 1-year PUMS; degree share within race also against C15002 (residents 25+):", "",
         md_table(frame_val %>% transmute(race5, no_degree, frame_millions = frame / 1e6, pums_millions = pums_1yr / 1e6,
                                          frame_share, pums_share, frame_degree_share_in_race, pums_degree_share_in_race, c15_degree_share_25plus)), "",
         "County degree share by race, frame (adult citizens) against C15002 (residents 25+), counties with over 1,000 adult citizens of the race:", "",
         md_table(data.frame(stat = rownames(deg_by_race), deg_by_race, row.names = NULL)), "",
         "## Models (lme4::glmer, binomial logit, Laplace; unweighted unless stated)", "",
         paste("Fixed effects:", deparse(fixed_rhs), "; random intercepts: state, unit (county), state x education."), "",
         sprintf("CES respondents whose county is not a frame unit (put in a per-state unknown unit): %d of %d (domain %d).",
                 unknown_resp[["all"]], nrow(s), unknown_resp[["domain"]]), "",
         md_table(diag_tab), "", "Fixed effects (turnout and vote models):", "", md_table(fe_tab, 3), "",
         "In-sample calibration (unweighted respondents):", "", md_table(calib_tab), "",
         "## Validation of the unshifted MRP (i) against certified returns", "",
         "Turnout = presidential votes over adult citizens. The turnout model predicts validated vote with unmatched respondents as non-voters: over-participation of panelists pushes (i) up, failed voter-file matches push it down.", "",
         md_table(data.frame(stat = names(state_fit_i), value = unname(state_fit_i))), "",
         "County level (weighted by certified two-party votes):", "",
         md_table(data.frame(stat = names(pt$fit_i), i_none = pt$fit_i, ii_state = pt$fit_ii, row.names = NULL)), "",
         sprintf("County turnout targets capped at 95%% of adult citizens: %d units, %.4f%% of presidential votes.",
                 turnout_cap[["units_capped"]], 100 * turnout_cap[["votes_removed_share"]]), "",
         "Logit shifts (unit-level means weighted by CVAP for turnout and two-party votes for the vote):", "",
         md_table(data.frame(shift = rownames(shift_summary), shift_summary, row.names = NULL)), "",
         "## Main estimates", "",
         "estimate = plug-in (fixed effects and conditional modes); draw mean and 95% interval from the parametric draws. mean_logodds_diff in logit units. voters_over_cvap: validated voters in (i), two-party voters in (ii)/(iii).", "",
         md_table(main_tab, 2), "",
         "Paired differences between scenarios (same draws):", "", md_table(paired_tab, 2), "",
         "CES design-based reference (R/ces2024_estimators.R est_one, proportions):", "",
         md_table(data.frame(weighting = rownames(ref), ref, row.names = NULL)), "",
         "## Decomposition of the change in the gap", "",
         "total = turnout_composition + vote_between_county + vote_within_nonlinear. The within-county log-odds differences are unchanged by the vote shift (see mean_logodds_diff), so vote_within_nonlinear is only the logistic nonlinearity.", "",
         md_table(dec_tab, 2), "",
         "## Education-specific selection (phi)", "",
         "Gap under each scenario after the offset correction for phi (plug-in). county_rmse_ii: county Trump-share RMSE after the state shift.", "",
         md_table(phi_tab, 4), "",
         "Slope of the gap on log(phi):", "", md_table(data.frame(scenario = names(slope_logphi), slope = slope_logphi, row.names = NULL)), "",
         "Discriminating power of the county returns for phi (ecological):", "",
         md_table(data.frame(stat = names(phi_power), value = unname(phi_power)), 5), "",
         "Rival for the ecological signal: county contextual effect kappa x z_deg (same for both education groups), kappa chosen per phi to minimise the county RMSE under the state shift:", "",
         md_table(ctx_profile, 5), "",
         "Offset correction against a refit with tilt() weights at phi = 0.625:", "",
         md_table(data.frame(stat = names(offset_vs_refit), value = unname(offset_vs_refit))), "",
         "## Sensitivity: vote model weighted by vvweight_post (plug-in)", "",
         md_table(data.frame(quantity = rownames(pt_w$stats), 100 * pt_w$stats, row.names = NULL) %>% filter(quantity %in% main_rows[1:6]), 2), "")
writeLines(out, out_file)
saveRDS(list(frame_check = frame_check, unit_match = unit_match, frame_val = frame_val, deg_by_race = deg_by_race,
             frame = list(units = units, cells = cells, N = Nmat), diag = diag_tab, fixef = fe_tab, calib = calib_tab,
             state_fit_i = state_fit_i, state_table_i = st_i, county_fit = rbind(i_none = pt$fit_i, ii_state = pt$fit_ii),
             shift_summary = shift_summary, turnout_cap = turnout_cap, point = pt$stats, decomposition = pt$dec, main = main_tab, decomposition_tab = dec_tab,
             paired = paired_tab, draws_stats = D_stats, draws_dec = D_dec, phi = phi_tab, phi_fine = phi_fine,
             slope_logphi = slope_logphi, phi_power = phi_power, ctx_profile = ctx_profile, offset_vs_refit = offset_vs_refit,
             weighted_vote = pt_w$stats, weighted_vote_dec = pt_w$dec, ces_reference = ref, unknown_resp = unknown_resp,
             runtime_min = runtime_min, S_draws = S_draws), rds_file)
cat(out, sep = "\n")
