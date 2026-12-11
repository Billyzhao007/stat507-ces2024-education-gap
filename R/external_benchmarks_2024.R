# External benchmarks that do not use the CES: (1) ANES 2024 Time Series, a probability sample with its own design,
# for the education gap and for recalled-2020 x 2024 vote; (2) ACS 2023 1-year PUMS, joint education x race x age x
# sex counts of adult citizens (raking targets); (3) CPS November 2024 Voting and Registration Supplement, the
# education x race composition of self-reported voters; (4) recalled 2020 vote and party identification of adult
# citizens by education x White in the GSS 2024 and the ANES, with bootstrap replicates of the targets of W10 and W11;
# (5) the ANES on validated voters, and its 2024 recall of the 2020 vote against the same panel respondents' 2020 reports.
# Writes small derived tables to results/ that R/ces2024_setup.R and the analysis scripts read.
# Run from the repo root: Rscript R/external_benchmarks_2024.R   (about 3 minutes, mostly reading the PUMS files)
set.seed(507)
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(survey)
  library(haven)
})
options(survey.lonely.psu = "adjust")

out_file <- "results/external_benchmarks_2024_output.txt"
rds_file <- "results/external_benchmarks_2024.rds"
md_table <- function(df, digits = 4) {
  df[] <- lapply(df, function(x) if (is.numeric(x)) format(round(x, digits), big.mark = ",") else as.character(x))
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}
race_levels <- c("White", "Black", "Hispanic", "Asian", "Other")
educ6_levels <- c("No HS", "HS", "Some college", "2-year", "4-year", "Post-grad")

# ---- (1) ANES 2024 Time Series (release 2026-05-19) ----
# Codes (User Guide and Codebook, 20260519): V242095x 1 voted in 2024; V242096x 1 Harris, 2 Trump, 3-6 others;
# V241465x 1 < HS, 2 HS, 3 some post-HS no bachelor's, 4 bachelor's, 5 graduate; V241501x 1 White, 2 Black,
# 3 Hispanic, 4 Asian/NHPI, 5 Native American/other, 6 multiple (all non-Hispanic except 3); V241106x recalled 2020
# vote 1 did not vote, 2 Biden, 3 Trump, 4 other; V241227x party identification 1 strong Democrat ... 4 independent ...
# 7 strong Republican; negative codes are missing. Full-sample post-election weight V240107b (pre-election V240107a)
# with PSU V240107c and stratum V240107d (User Guide p. 14); V240103b is the fresh-sample-only weight; V240003 sample
# type 1 panel, 2 fresh web, 3 fresh face to face, with arm weights V240106b, V240102b and V240101b.
anes <- read_csv("data/raw/anes2024/anes_timeseries_2024_csv_20260519.csv",
                 col_select = c(V240001, V240003, V240107a, V240107b, V240107c, V240107d, V240103b, V240103c, V240103d,
                                V240101b, V240101c, V240101d, V240102b, V240102c, V240102d,
                                V240106b, V240106c, V240106d,
                                V242095x, V242096x, V241465x, V241501x, V241106x, V241227x),
                 show_col_types = FALSE, progress = FALSE) %>%
  mutate(no_degree = ifelse(V241465x %in% 1:5, as.integer(V241465x <= 3), NA),
         race5 = factor(c("White", "Black", "Hispanic", "Asian", "Other", "Other")[ifelse(V241501x %in% 1:6, V241501x, NA)],
                        levels = race_levels),
         vote20 = c("Did not vote", "Biden", "Trump", "Other")[ifelse(V241106x %in% 1:4, V241106x, NA)],
         vote24 = case_when(V242095x == 0 ~ "Did not vote", V242096x == 1 ~ "Harris", V242096x == 2 ~ "Trump",
                            V242096x %in% 3:6 ~ "Other"),
         trump = as.integer(V242096x == 2),
         domain = V242095x == 1 & V242096x %in% 1:2 & !is.na(no_degree),
         recall_trump = ifelse(vote20 %in% c("Biden", "Trump"), as.integer(vote20 == "Trump"), NA),
         rep_id = ifelse(V241227x %in% c(1:3, 5:7), as.integer(V241227x >= 5), NA))

anes_design <- function(wt, psu, stratum, rows = !is.na(anes[[wt]])) {
  svydesign(ids = as.formula(paste0("~", psu)), strata = as.formula(paste0("~", stratum)),
            weights = as.formula(paste0("~", wt)), nest = TRUE, data = anes[rows, ])
}
anes_estimates <- function(des) {
  a <- des$variables
  # domain estimates via subset() keep the full design, as the User Guide (p. 15) asks
  gap <- function(sub) {
    f <- suppressWarnings(svyglm(trump ~ no_degree, design = sub))   # zero weights outside the domain
    c(estimate = coef(f)[["no_degree"]], se = SE(f)[["no_degree"]])
  }
  share <- function(sub) { m <- svymean(~trump, sub); c(estimate = coef(m)[[1]], se = SE(m)[[1]]) }
  dom <- subset(des, domain)
  rbind(topline_harris = c(1, 0) + c(-1, 1) * share(dom),
        trump_no_degree = share(subset(des, domain & no_degree == 1)),
        trump_degree = share(subset(des, domain & no_degree == 0)),
        gap_raw = gap(dom),
        gap_white = gap(subset(des, domain & race5 %in% "White")),
        gap_black = gap(subset(des, domain & race5 %in% "Black")),
        gap_hispanic = gap(subset(des, domain & race5 %in% "Hispanic")),
        trump_white_no_degree = share(subset(des, domain & race5 %in% "White" & no_degree == 1)),
        trump_white_degree = share(subset(des, domain & race5 %in% "White" & no_degree == 0)),
        n = c(sum(a$domain), NA), n_white = c(sum(a$domain & a$race5 %in% "White"), NA))
}
anes_full <- anes_estimates(anes_design("V240107b", "V240107c", "V240107d"))
anes_fresh <- anes_estimates(anes_design("V240103b", "V240103c", "V240103d"))

# ANES raked further (from its full-sample weight) to certified 2020 votes over 2023 CVAP, and additionally to certified
# 2024 votes, the same targets as the CES raking; cases with recalled 2020 vote or 2024 vote missing are dropped.
medsl <- read_csv("data/raw/ces2024/benchmark_medsl/1976-2024-president.csv", show_col_types = FALSE, progress = FALSE)
cvap <- read_delim("data/raw/ces2024/acs2023/acsdt1y2023-b29001.dat", delim = "|",
                   col_types = cols(GEO_ID = "c", .default = "d"), progress = FALSE) %>%
  filter(grepl("^0400000US", GEO_ID)) %>% pull(B29001_E001) %>% sum()   # 50 states + DC
cert_votes <- function(yr, dem) {
  v <- medsl %>% filter(year == yr) %>% group_by(state_po) %>%
    summarise(dem = sum(candidatevotes[grepl(dem, candidate)]), trump = sum(candidatevotes[grepl("TRUMP", candidate)]),
              total = max(totalvotes), .groups = "drop")
  c(sum(v$dem), sum(v$trump), sum(v$total) - sum(v$dem) - sum(v$trump))
}
v20 <- cert_votes(2020, "BIDEN"); v24 <- cert_votes(2024, "HARRIS")
pop_v20 <- data.frame(vote20 = c("Biden", "Trump", "Other", "Did not vote"), Freq = c(v20, cvap - sum(v20)) / cvap)
pop_v24 <- data.frame(vote24 = c("Harris", "Trump", "Other", "Did not vote"), Freq = c(v24, cvap - sum(v24)) / cvap)
rows_rk <- !is.na(anes$V240107b) & !is.na(anes$vote20) & !is.na(anes$vote24)
des_rk <- anes_design("V240107b", "V240107c", "V240107d", rows_rk)
tot <- sum(weights(des_rk))
scale_pop <- function(p) { p$Freq <- p$Freq * tot; p }
anes_rk20 <- anes_estimates(rake(des_rk, list(~vote20), list(scale_pop(pop_v20))))
des_rk2024 <- rake(des_rk, list(~vote20, ~vote24), list(scale_pop(pop_v20), scale_pop(pop_v24)),
                   control = list(maxit = 100, epsilon = 1e-7))
anes_rk2024 <- anes_estimates(des_rk2024)
anes_rk_dropped <- sum(!is.na(anes$V240107b)) - sum(rows_rk)

# Recalled 2020 vote and 2024 Trump share by group: composition (share of each recalled vote) and retention
anes_des <- svydesign(ids = ~V240107c, strata = ~V240107d, weights = ~V240107b, nest = TRUE,
                      data = anes[!is.na(anes$V240107b), ])
groups <- list(All = quote(TRUE), "No degree" = quote(no_degree == 1), Degree = quote(no_degree == 0),
               "White, no degree" = quote(race5 %in% "White" & no_degree == 1),
               "White, degree" = quote(race5 %in% "White" & no_degree == 0))
transitions <- function(des) bind_rows(lapply(names(groups), function(g) {
  keep <- with(des$variables, eval(groups[[g]]) & domain & !is.na(vote20))
  sub <- des[keep, ]   # survey keeps excluded rows with zero weight, so counts come from the data
  comp <- svymean(~vote20, sub)
  tr <- svyby(~trump, ~vote20, sub, svymean)
  data.frame(group = g, vote20 = sub("^vote20", "", names(coef(comp))), share = as.vector(coef(comp)),
             share_se = as.vector(SE(comp))) %>%
    left_join(data.frame(vote20 = tr$vote20, trump_2p = tr$trump, trump_2p_se = SE(tr)), by = "vote20") %>%
    mutate(n = as.vector(table(factor(des$variables$vote20[keep], levels = vote20))))
}))
anes_transitions <- transitions(anes_des)
anes_transitions_rk2024 <- transitions(des_rk2024)
anes_vote20_missing <- with(anes[anes$domain & !is.na(anes$V240107b), ], mean(is.na(vote20)))

# Targets for the CES weightings W8 and W9: among 2024 Harris/Trump voters, recalled 2020 vote (Biden, Trump, other
# or did not vote; "other" alone has 3 to 19 cases per group) within education groups (W8) and within education x
# White groups (W9, cases with race missing left out), under the weight raked to certified 2020 and 2024 votes.
# Rao-Wu bootstrap replicates, re-raked to the same targets, carry the ANES sampling error into the CES bootstrap,
# which uses replicate b in its replicate b; B_anes must equal B in R/ces2024_main_analysis.R.
B_anes <- 500
rep_rk2024 <- rake(as.svrepdesign(des_rk, type = "subbootstrap", replicates = B_anes), list(~vote20, ~vote24),
                   list(scale_pop(pop_v20), scale_pop(pop_v24)), control = list(maxit = 100, epsilon = 1e-7))
v20_target_cells <- function(w, a, by) {
  k <- a$domain & !is.na(by)
  v3 <- ifelse(a$vote20[k] %in% c("Biden", "Trump"), a$vote20[k], "Other or did not vote")
  tot <- rowsum(w[k, , drop = FALSE], paste(by[k], v3, sep = "|"))
  grp <- rowsum(w[k, , drop = FALSE], by[k])
  tot / grp[sub("\\|.*", "", rownames(tot)), , drop = FALSE]   # share of each recalled vote within its group
}
anes_v20_by <- list(edu = function(a) as.character(a$no_degree),
                    edu_white = function(a) ifelse(is.na(a$race5), NA,
                                                   paste(a$no_degree, ifelse(a$race5 == "White", "White", "Not White"))))
anes_v20_targets <- lapply(anes_v20_by, function(f) list(
  point = v20_target_cells(as.matrix(weights(des_rk2024)), des_rk2024$variables, f(des_rk2024$variables))[, 1],
  draws = v20_target_cells(weights(rep_rk2024, "analysis"), rep_rk2024$variables, f(rep_rk2024$variables))))
stopifnot(identical(des_rk2024$variables$V240001, rep_rk2024$variables$V240001),
          vapply(anes_v20_targets, function(x) ncol(x$draws) == B_anes && !anyNA(x$draws) && all(x$draws > 0), TRUE))
anes_v20_target_tab <- bind_rows(lapply(names(anes_v20_targets), function(g) {
  x <- anes_v20_targets[[g]]
  data.frame(target = g, cell = names(x$point), share = x$point, se_bootstrap = apply(x$draws, 1, sd), row.names = NULL)
}))

# ---- (2) ACS 2023 1-year PUMS: adult citizens by education x race x age x sex ----
# Codes (PUMS Data Dictionary 2023): CIT 1-4 citizen, 5 not a citizen; SCHL 1-15 no diploma, 16-17 high school or
# GED, 18-19 some college, 20 associate's, 21 bachelor's, 22-24 graduate; HISP 1 not Hispanic; RAC1P 1 White alone,
# 2 Black alone, 6 Asian alone; SEX 1 male, 2 female; person weight PWGTP. Race follows the CES recode: Hispanic of
# any race first, then single races, others (including multiracial) as Other.
pums <- bind_rows(lapply(c("psam_pusa.csv", "psam_pusb.csv"), function(f)
  read_csv(file.path("data/raw/acs2023_pums", f), col_select = c(AGEP, CIT, SCHL, RAC1P, HISP, SEX, PWGTP),
           col_types = cols(.default = "i"), progress = FALSE))) %>%
  filter(AGEP >= 18, CIT %in% 1:4)
stopifnot(!anyNA(pums))
pums_cells <- pums %>%
  mutate(educ6 = cut(SCHL, c(0, 15, 17, 19, 20, 21, 24), labels = educ6_levels),
         race5 = case_when(HISP != 1 ~ "Hispanic", RAC1P == 1 ~ "White", RAC1P == 2 ~ "Black", RAC1P == 6 ~ "Asian",
                           TRUE ~ "Other"),
         age4 = as.character(cut(AGEP, c(17, 29, 44, 64, Inf), labels = c("18-29", "30-44", "45-64", "65+"))),
         sex = ifelse(SEX == 1, "Male", "Female")) %>%
  group_by(educ6, race5, age4, sex) %>%
  summarise(n = n(), cvap = sum(PWGTP), .groups = "drop")
stopifnot(nrow(pums_cells) == 6 * 5 * 4 * 2)
write_csv(pums_cells, "results/acs2023_pums_cvap_cells.csv")

# ---- (3) CPS November 2024 Voting and Registration Supplement ----
# Codes (technical documentation cpsnov24.pdf): PES1 1 voted on Nov 5, 2024 (universe PRTAGE >= 18 and PRCITSHP
# 1-4); PEEDUCA 31-42 below a bachelor's, 43-46 bachelor's or more; PEHSPNON 1 Hispanic; PTDTRACE 1 White only,
# 2 Black only, 4 Asian only; PWSSWGT is the weight to use, since the supplement has no weight of its own (p. 1-2).
cps <- read_csv("data/raw/cps2024_nov/nov24pub.csv",
                col_select = c(PRTAGE, PRCITSHP, PES1, PEEDUCA, PEHSPNON, PTDTRACE, PWSSWGT),
                col_types = cols(.default = "d"), progress = FALSE) %>%
  filter(PRTAGE >= 18, PRCITSHP %in% 1:4)
cps_voters <- cps %>% filter(PES1 == 1) %>%
  mutate(no_degree = as.integer(PEEDUCA <= 42),
         race5 = case_when(PEHSPNON == 1 ~ "Hispanic", PTDTRACE == 1 ~ "White", PTDTRACE == 2 ~ "Black",
                           PTDTRACE == 4 ~ "Asian", TRUE ~ "Other"))
stopifnot(all(cps_voters$PEEDUCA %in% 31:46))
cps_cells <- cps_voters %>% group_by(no_degree, race5) %>%
  summarise(n = n(), voters = sum(PWSSWGT), .groups = "drop") %>%
  mutate(share = voters / sum(voters))
write_csv(cps_cells, "results/cps2024_voter_cells.csv")
cps_turnout <- sum(cps$PWSSWGT[cps$PES1 == 1]) / sum(cps$PWSSWGT)
cps_nd_by_race <- cps_cells %>% group_by(race5) %>% summarise(no_degree_share = sum(voters[no_degree == 1]) / sum(voters))

# ---- (4) Adult citizens: recalled 2020 vote and party identification by education x White (GSS 2024 and ANES) ----
# GSS 2024 (Release 3a; Codebook pp. 43-44): degree 0-2 no four-year degree, 3 bachelor's, 4 graduate; hispanic 1 not
# Hispanic; race 1 white; vote20 voted / did not vote / ineligible, pres20 biden / trump / other candidate / didn't
# vote for president; partyid 0 strong Democrat ... 3 independent ... 6 strong Republican, 7 other party; whovote24a
# vote intention after July 25, 2024. Weight wtssnrps_as, recommended when the AmeriSpeak oversample is included, with
# vpsu and vstrat. The GSS cases that also joined the ANES (V240003 = 4 in the codebook) are not in this ANES release,
# so the two samples used here do not overlap. Interviews ran from April to December 2024.
gss_lab <- function(x) trimws(as.character(as_factor(x)))
gss <- read_dta("data/raw/gss2024/2024/GSS2024.dta") %>%
  transmute(no_degree = ifelse(as.numeric(zap_labels(degree)) %in% 0:4, as.integer(as.numeric(zap_labels(degree)) <= 2), NA),
            white = as.numeric(zap_labels(race)) == 1 & as.numeric(zap_labels(hispanic)) == 1,
            non_citizen = gss_lab(uscitzn) == "not a u.s. citizen" | gss_lab(citizen) == "no",
            vote20 = case_when(gss_lab(pres20) == "biden" ~ "Biden", gss_lab(pres20) == "trump" ~ "Trump",
                               gss_lab(pres20) %in% c("other candidate", "didn't vote for president") |
                                 gss_lab(vote20) %in% c("did not vote", "ineligible") ~ "Other or did not vote"),
            recall_trump = ifelse(vote20 %in% c("Biden", "Trump"), as.integer(vote20 == "Trump"), NA),
            rep_id = ifelse(as.numeric(zap_labels(partyid)) %in% c(0:2, 4:6), as.integer(as.numeric(zap_labels(partyid)) >= 4), NA),
            intent_trump = case_when(gss_lab(whovote24a) == "donald trump" ~ 1L, gss_lab(whovote24a) == "kamala harris" ~ 0L),
            wt = as.numeric(wtssnrps_as), psu = as.numeric(vpsu), stratum = as.numeric(vstrat)) %>%
  filter(!non_citizen | is.na(non_citizen), !is.na(no_degree))
adult_group <- function(no_degree, white) paste(no_degree, ifelse(white, "White", "Not White"))
pums_group <- pums_cells %>%
  mutate(group = adult_group(as.integer(educ6 %in% educ6_levels[1:4]), race5 == "White")) %>%
  group_by(group) %>% summarise(Freq = sum(cvap), .groups = "drop") %>% mutate(Freq = Freq / sum(Freq))
adult_v3 <- c(pop_v20$Freq[pop_v20$vote20 == "Biden"], pop_v20$Freq[pop_v20$vote20 == "Trump"])
pop_v3 <- data.frame(vote3 = c("Biden", "Trump", "Other or did not vote"), Freq = c(adult_v3, 1 - sum(adult_v3)))
# Raked to the PUMS education x White composition and the certified 2020 vote over CVAP, so that the group shares and
# recalled votes implied by the target add up to what the CES adult-citizen raking already uses.
gss_rows <- gss %>% filter(!is.na(white), !is.na(vote20), !is.na(wt)) %>%
  mutate(group = adult_group(no_degree, white), vote3 = vote20)
anes_rows <- anes %>% filter(!is.na(V240107a), !is.na(no_degree), !is.na(race5), !is.na(vote20)) %>%
  mutate(white = race5 == "White", group = adult_group(no_degree, white),
         vote3 = ifelse(vote20 %in% c("Biden", "Trump"), vote20, "Other or did not vote"),
         wt = V240107a, psu = V240107c, stratum = V240107d)
adult_des <- function(d) svydesign(ids = ~psu, strata = ~stratum, weights = ~wt, nest = TRUE, data = d)
adult_rake <- function(des, tot) {
  rake(des, list(~group, ~vote3),
       list(transform(pums_group, Freq = Freq * tot), transform(pop_v3, Freq = Freq * tot)),
       control = list(maxit = 100, epsilon = 1e-7))
}
cond_cells <- function(w, a) {
  tot <- rowsum(w, paste(a$group, a$vote3, sep = "|"))
  tot / rowsum(w, a$group)[sub("\\|.*", "", rownames(tot)), , drop = FALSE]
}
adult_target <- function(d) {
  des <- adult_des(d); tot <- sum(weights(des))
  rk <- adult_rake(des, tot)
  rp <- adult_rake(as.svrepdesign(des, type = "subbootstrap", replicates = B_anes), tot)
  stopifnot(identical(rk$variables$group, rp$variables$group))
  list(point = cond_cells(as.matrix(weights(rk)), rk$variables)[, 1], draws = cond_cells(weights(rp, "analysis"), rp$variables),
       design = des, raked = rk)
}
adult_targets_full <- list(gss = adult_target(gss_rows), anes = adult_target(anes_rows))
adult_v20_targets <- lapply(adult_targets_full, `[`, c("point", "draws"))
stopifnot(identical(sort(names(adult_v20_targets$gss$point)), sort(names(adult_v20_targets$anes$point))),
          vapply(adult_v20_targets, function(x) ncol(x$draws) == B_anes && !anyNA(x$draws) && all(x$draws > 0), TRUE))
adult_target_tab <- bind_rows(lapply(names(adult_v20_targets), function(g) {
  x <- adult_v20_targets[[g]]
  data.frame(source = g, cell = names(x$point), share = x$point, se_bootstrap = apply(x$draws, 1, sd), row.names = NULL)
}))

# Trump's two-party share of recalled 2020 vote and Republicans' share of partisans (leaners included), by group
adult_groups <- list("White, degree" = quote(white %in% TRUE & no_degree == 0), "White, no degree" = quote(white %in% TRUE & no_degree == 1),
                     Degree = quote(no_degree == 0), "No degree" = quote(no_degree == 1), All = quote(TRUE))
group_means <- function(des, y) bind_rows(lapply(names(adult_groups), function(g) {
  v <- des$variables
  keep <- (eval(adult_groups[[g]], v) & !is.na(v[[y]])) %in% TRUE
  m <- svymean(as.formula(paste0("~", y)), des[keep, ], na.rm = TRUE)   # calibrated designs keep excluded rows
  data.frame(group = g, estimate = coef(m)[[1]], se = SE(m)[[1]], n = sum(keep))
}))
pid_des <- list(gss = adult_des(gss %>% filter(!is.na(wt))),
                anes = adult_des(anes %>% filter(!is.na(V240107a)) %>%
                                   mutate(white = race5 == "White", wt = V240107a, psu = V240107c, stratum = V240107d)))
adult_tab <- bind_rows(
  bind_rows(lapply(names(adult_targets_full), function(g) mutate(group_means(adult_targets_full[[g]]$design, "recall_trump"),
                                                                 source = g, measure = "recall_trump", version = "own weight"))),
  bind_rows(lapply(names(adult_targets_full), function(g) mutate(group_means(adult_targets_full[[g]]$raked, "recall_trump"),
                                                                 source = g, measure = "recall_trump", version = "raked to certified 2020"))),
  bind_rows(lapply(names(pid_des), function(g) mutate(group_means(pid_des[[g]], "rep_id"),
                                                      source = g, measure = "rep_id", version = "own weight"))))
gss_intent <- group_means(pid_des$gss, "intent_trump")

# ANES by sample arm, each with its own weight and design; mode was not randomized, so differences are descriptive
anes_arm <- function(type, wt, psu, stratum) {
  d <- anes[anes$V240003 == type & !is.na(anes[[wt]]), ]
  d$race_white <- d$race5 %in% "White"
  des <- svydesign(ids = as.formula(paste0("~", psu)), strata = as.formula(paste0("~", stratum)),
                   weights = as.formula(paste0("~", wt)), nest = TRUE, data = d)
  gp <- function(sub) { f <- suppressWarnings(svyglm(trump ~ no_degree, design = sub)); c(coef(f)[["no_degree"]], SE(f)[["no_degree"]]) }
  rbind(gap_raw = gp(subset(des, domain)), gap_white = gp(subset(des, domain & race_white))) %>%
    as.data.frame() %>% setNames(c("estimate", "se")) %>% mutate(statistic = rownames(.), n = sum(d$domain), .before = 1)
}
anes_arms <- bind_rows(panel = anes_arm(1, "V240106b", "V240106c", "V240106d"), web = anes_arm(2, "V240102b", "V240102c", "V240102d"),
                       face_to_face = anes_arm(3, "V240101b", "V240101c", "V240101d"), .id = "arm")

# The certified total does not say which group holds a survey's level error: the gap if all of it sits in graduates or
# in non-graduates, against the common-odds allocation
allocation_bound <- function(pi_nd, t_nd, t_d, target) {
  err <- target - (pi_nd * t_nd + (1 - pi_nd) * t_d)
  lor <- uniroot(function(l) pi_nd * plogis(qlogis(t_nd) + l) + (1 - pi_nd) * plogis(qlogis(t_d) + l) - target, c(-3, 3), tol = 1e-10)$root
  c(level_error = err, gap_as_is = t_nd - t_d, gap_all_in_graduates = t_nd - t_d - err / (1 - pi_nd),
    gap_all_in_non_graduates = t_nd - t_d + err / pi_nd, gap_common_odds = plogis(qlogis(t_nd) + lor) - plogis(qlogis(t_d) + lor))
}
anes_dom <- anes[anes$domain & !is.na(anes$V240107b), ]
anes_wm <- function(x, w) sum(x * w) / sum(w)
anes_allocation <- allocation_bound(anes_wm(anes_dom$no_degree, anes_dom$V240107b),
                                    anes_wm(anes_dom$trump[anes_dom$no_degree == 1], anes_dom$V240107b[anes_dom$no_degree == 1]),
                                    anes_wm(anes_dom$trump[anes_dom$no_degree == 0], anes_dom$V240107b[anes_dom$no_degree == 0]),
                                    v24[2] / sum(v24[1:2]))

# ---- (5) ANES vote validation (June 23, 2026 release) and the 2016-2020-2024 panel merged file (May 19, 2026) ----
# Validation guide pp. 12-13, L2 voter file: val_turnout24 and val_turnout20: 1 linkage not attempted, 2 no record found,
# 3 linked, not voting, 4 linked, voting. Unlinked cases are left out of the validated domain, the guide's conservative
# choice and the same treatment as CES respondents with no voter-file match.
val <- read_csv("data/raw/anes2024/anes_timeseries_2024_csv_VoterValidation.csv",
                col_select = c(V240001, val_turnout24, val_turnout20), show_col_types = FALSE, progress = FALSE)
stopifnot(all(anes$V240001 %in% val$V240001), !anyDuplicated(val$V240001))
anes_v <- anes %>% left_join(val, by = "V240001") %>%
  mutate(self_domain = domain, domain = self_domain & val_turnout24 == 4, white = race5 %in% "White",
         recall_dnv = ifelse(!is.na(vote20), as.numeric(vote20 == "Did not vote"), NA),
         val20_no_vote = ifelse(val_turnout20 %in% 3:4, as.numeric(val_turnout20 == 3), NA))
des_val <- svydesign(ids = ~V240107c, strata = ~V240107d, weights = ~V240107b, nest = TRUE, data = anes_v[!is.na(anes_v$V240107b), ])
anes_validated <- anes_estimates(des_val)
val_dom <- des_val$variables %>% filter(domain)
anes_val_allocation <- allocation_bound(anes_wm(val_dom$no_degree, val_dom$V240107b),
                                        anes_wm(val_dom$trump[val_dom$no_degree == 1], val_dom$V240107b[val_dom$no_degree == 1]),
                                        anes_wm(val_dom$trump[val_dom$no_degree == 0], val_dom$V240107b[val_dom$no_degree == 0]),
                                        v24[2] / sum(v24[1:2]))
# Share of self-reported Harris/Trump voters by validation status; recalled and validated 2020 non-voting among validated 2024 voters
val_status <- bind_rows(lapply(names(adult_groups), function(g) {
  x <- des_val$variables; i <- eval(adult_groups[[g]], x) & x$self_domain
  i <- i %in% TRUE
  w <- x$V240107b[i]; st <- x$val_turnout24[i]
  data.frame(group = g, n = sum(i), linked_voting = sum(w[st == 4]) / sum(w), linked_not_voting = sum(w[st == 3]) / sum(w), not_linked = sum(w[st %in% 1:2]) / sum(w))
}))
val_2020 <- bind_rows(lapply(names(adult_groups), function(g) {
  sub <- des_val[(des_val$variables$domain & eval(adult_groups[[g]], des_val$variables)) %in% TRUE, ]
  r <- svymean(~recall_dnv, sub[!is.na(sub$variables$recall_dnv), ]); v <- svymean(~val20_no_vote, sub[!is.na(sub$variables$val20_no_vote), ])
  data.frame(group = g, recall_did_not_vote = coef(r)[[1]], recall_se = SE(r)[[1]], validated_did_not_vote = coef(v)[[1]], validated_se = SE(v)[[1]])
}))

# Panel respondents: the 2020 post-election report (V202110x 1 Biden, 2 Trump, 3-5 others; V202109x 0 did not vote,
# 1 voted; labels from the 2020 codebook and checked against the 2024 recall below) and the 2024 recall (V241106x), weighted by
# the 2024 pre-election panel weight V240106a with V240106c and V240106d (User Guide p. 14). Same people, two measurements.
panel <- read_csv("data/raw/anes2024/anes_mergedfile_2016-2020-2024panel_20260519.csv",
                  col_select = c(V240001, V202109x, V202110x, V241106x, V242095x, V242096x, V241465x, V241501x, V240106a, V240106c, V240106d),
                  show_col_types = FALSE, progress = FALSE) %>%
  filter(!is.na(V240106a)) %>%
  mutate(no_degree = ifelse(V241465x %in% 1:5, as.integer(V241465x <= 3), NA), white = V241501x == 1,
         report_vote = case_when(V202110x == 1 ~ "Biden", V202110x == 2 ~ "Trump", V202110x %in% 3:5 ~ "Other", V202109x == 0 ~ "Did not vote"),
         recall_vote = c("Did not vote", "Biden", "Trump", "Other")[ifelse(V241106x %in% 1:4, V241106x, NA)],
         report_trump = ifelse(report_vote %in% c("Biden", "Trump"), as.integer(report_vote == "Trump"), NA),
         recall_trump = ifelse(recall_vote %in% c("Biden", "Trump"), as.integer(recall_vote == "Trump"), NA),
         both = !is.na(report_trump) & !is.na(recall_trump), recall_minus_report = recall_trump - report_trump,
         vote24 = case_when(V242096x == 1 ~ "Harris", V242096x == 2 ~ "Trump"), voter24 = V242095x == 1 & !is.na(vote24))
stopifnot(nrow(panel) == sum(anes$V240003 == 1),
          with(panel[panel$both, ], mean(report_trump == recall_trump)) > 0.9)
panel_des <- svydesign(ids = ~V240106c, strata = ~V240106d, weights = ~V240106a, nest = TRUE, data = panel)
panel_groups <- function(condition) bind_rows(lapply(names(adult_groups), function(g) {
  v <- panel_des$variables; keep <- (eval(adult_groups[[g]], v) & v$both & condition) %in% TRUE
  sub <- panel_des[keep, ]
  a <- svymean(~report_trump, sub); b <- svymean(~recall_trump, sub); d <- svymean(~recall_minus_report, sub)
  data.frame(group = g, n = sum(keep), report_2020 = coef(a)[[1]], report_se = SE(a)[[1]], recall_2024 = coef(b)[[1]], recall_se = SE(b)[[1]],
             recall_minus_report = coef(d)[[1]], difference_se = SE(d)[[1]])
}))
panel_all <- panel_groups(TRUE)
panel_voters <- panel_groups(panel$voter24)
# How the gap in the 2020 vote changes between the 2020 report and the 2024 recall (no degree minus degree), same people
panel_gap <- function(label, condition) {
  sub <- panel_des[(panel_des$variables$both & condition) %in% TRUE, ]
  f <- function(y) { m <- svyglm(as.formula(paste(y, "~ no_degree")), design = sub); c(coef(m)[["no_degree"]], SE(m)[["no_degree"]]) }
  a <- f("report_trump"); b <- f("recall_trump"); d <- f("recall_minus_report")
  data.frame(group = label, gap_report = a[1], gap_report_se = a[2], gap_recall = b[1], gap_recall_se = b[2], change = d[1], change_se = d[2])
}
panel_gap_tab <- bind_rows(panel_gap("All, all respondents", TRUE), panel_gap("White, all respondents", panel$white %in% TRUE),
                           panel_gap("All, 2024 voters", panel$voter24), panel_gap("White, 2024 voters", panel$voter24 & panel$white %in% TRUE))
# Transitions from report to recall, and whether a changed recall leans to the 2024 vote
panel_w <- function(i, y) sum(panel$V240106a[i & y]) / sum(panel$V240106a[i])
panel_transitions <- bind_rows(lapply(c("Biden", "Trump", "Did not vote"), function(r) {
  i <- (panel$report_vote == r & !is.na(panel$recall_vote)) %in% TRUE
  data.frame(report_2020 = r, n = sum(i), recall_biden = panel_w(i, panel$recall_vote == "Biden"), recall_trump = panel_w(i, panel$recall_vote == "Trump"),
             recall_other = panel_w(i, panel$recall_vote == "Other"), recall_did_not_vote = panel_w(i, panel$recall_vote == "Did not vote"))
}))
panel_drift <- bind_rows(lapply(list(c("Biden", "Trump"), c("Biden", "Harris"), c("Trump", "Harris"), c("Trump", "Trump")), function(o) {
  i <- (panel$report_vote == o[1] & panel$vote24 == o[2] & !is.na(panel$recall_vote)) %in% TRUE
  other <- if (o[1] == "Biden") "Trump" else "Biden"
  data.frame(report_2020 = o[1], vote_2024 = o[2], n = sum(i), recall_same = panel_w(i, panel$recall_vote == o[1]), recall_other_party = panel_w(i, panel$recall_vote == other))
}))

# ---- Write ----
fmt_est <- function(m) data.frame(statistic = rownames(m), estimate = m[, "estimate"], se = m[, "se"], row.names = NULL)
out <- c("# External benchmarks (ANES 2024, ACS 2023 PUMS, CPS November 2024)", "",
         "## ANES 2024 Time Series: 2024 Harris/Trump voters (self-reported turnout and vote), design-based se", "",
         "Full sample (V240107b, PSU V240107c, stratum V240107d):", "", md_table(fmt_est(anes_full)), "",
         "Fresh samples only (V240103b, V240103c, V240103d):", "", md_table(fmt_est(anes_fresh)), "",
         sprintf("Full-sample weight raked to certified 2020 votes / 2023 CVAP (%d weighted cases dropped for missing 2020 or 2024 vote):",
                 anes_rk_dropped), "", md_table(fmt_est(anes_rk20)), "",
         "Raked to certified 2020 and 2024 votes / 2023 CVAP:", "", md_table(fmt_est(anes_rk2024)), "",
         sprintf("- recalled 2020 vote missing for %.2f%% of the weighted-sample domain", 100 * anes_vote20_missing), "",
         "Recalled 2020 vote by group (share) and 2024 Trump two-party share within it (full-sample weight):", "",
         md_table(anes_transitions), "",
         "The same, with the weight raked to certified 2020 and 2024 votes:", "", md_table(anes_transitions_rk2024), "",
         sprintf("Targets for CES weightings W8 and W9: recalled 2020 vote within groups of 2024 Harris/Trump voters (raked weight; se from %d Rao-Wu bootstrap replicates, re-raked):",
                 B_anes), "", md_table(anes_v20_target_tab), "",
         "## ACS 2023 PUMS: adult citizens", "",
         sprintf("- person records %s; weighted CVAP %s", format(nrow(pums), big.mark = ","),
                 format(sum(pums$PWGTP), big.mark = ",")),
         sprintf("- share without a four-year degree: %.4f", with(pums, sum(PWGTP[SCHL <= 20]) / sum(PWGTP))), "",
         md_table(pums_cells %>% group_by(race5) %>% summarise(cvap_share = sum(cvap), no_degree_share =
                                                                 sum(cvap[educ6 %in% educ6_levels[1:4]]) / sum(cvap)) %>%
                    mutate(cvap_share = cvap_share / sum(cvap_share))), "",
         "## CPS November 2024: self-reported voters among adult citizens (PWSSWGT)", "",
         sprintf("- adult-citizen records %s; voter records %s; weighted turnout %.4f", format(nrow(cps), big.mark = ","),
                 format(nrow(cps_voters), big.mark = ","), cps_turnout), "",
         md_table(cps_cells %>% select(-voters)), "", md_table(cps_nd_by_race), "",
         "## Adult citizens: recalled 2020 vote and party identification, GSS 2024 and ANES", "",
         sprintf("- Cases: GSS %s, ANES %s (recalled vote, education and race known); both raked to the PUMS education x White composition and the certified 2020 vote",
                 format(nrow(gss_rows), big.mark = ","), format(nrow(anes_rows), big.mark = ",")), "",
         "recall_trump: Trump's share of those recalling Biden or Trump; rep_id: Republicans' share of partisans, leaners included:", "",
         md_table(adult_tab %>% select(source, measure, version, group, estimate, se, n)), "",
         "Targets of W10 (GSS) and W11 (ANES): recalled 2020 vote within education x White groups of adult citizens:", "",
         md_table(adult_target_tab), "",
         "GSS 2024 vote intention (Trump's share of Trump or Harris intenders; whovote24a; before the election, not a vote):", "",
         md_table(gss_intent), "",
         "## ANES by sample arm (own weight and design; design-based se)", "", md_table(anes_arms), "",
         "## ANES: the gap under different allocations of its level error", "",
         md_table(data.frame(quantity = names(anes_allocation), value = anes_allocation, row.names = NULL)), "",
         "## ANES on validated voters: self-reported Harris/Trump voters linked to a voting record (L2; val_turnout24 = 4)", "",
         md_table(fmt_est(anes_validated)), "", "Validation status of self-reported Harris/Trump voters:", "", md_table(val_status), "",
         "Did not vote in 2020 among validated 2024 Harris/Trump voters, recalled and on the voter file (linked cases):", "", md_table(val_2020), "",
         "The gap under different allocations of the level error, validated voters:", "",
         md_table(data.frame(quantity = names(anes_val_allocation), value = anes_val_allocation, row.names = NULL)), "",
         "## ANES panel: the 2020 report against the 2024 recall, same respondents (weight V240106a; those with a Biden or Trump vote on both)", "",
         "All panel respondents:", "", md_table(panel_all), "", "2024 Harris/Trump voters:", "", md_table(panel_voters), "",
         "Education gap in the 2020 vote, report and recall (recall minus report: change):", "", md_table(panel_gap_tab), "",
         "Recall in 2024 by the report in 2020:", "", md_table(panel_transitions), "",
         "Recall by the report in 2020 and the 2024 vote:", "", md_table(panel_drift), "")
writeLines(out, out_file)
saveRDS(list(anes_full = anes_full, anes_fresh = anes_fresh, anes_rk20 = anes_rk20, anes_rk2024 = anes_rk2024,
             anes_rk_dropped = anes_rk_dropped, anes_transitions = anes_transitions,
             anes_transitions_rk2024 = anes_transitions_rk2024, anes_vote20_missing = anes_vote20_missing,
             anes_v20_targets = anes_v20_targets, cps_cells = cps_cells, cps_turnout = cps_turnout,
             cps_nd_by_race = cps_nd_by_race, pums_cells = pums_cells, adult_v20_targets = adult_v20_targets,
             adult_tab = adult_tab, gss_intent = gss_intent, anes_arms = anes_arms, anes_allocation = anes_allocation,
             pums_group = pums_group, anes_validated = anes_validated, anes_val_allocation = anes_val_allocation, val_status = val_status,
             val_2020 = val_2020, panel_all = panel_all, panel_voters = panel_voters, panel_gap_tab = panel_gap_tab,
             panel_transitions = panel_transitions, panel_drift = panel_drift), rds_file)
cat(out, sep = "\n")
