# Framework C: evidence on selection on the vote from inside the CES (response timing) and from political engagement,
# a variable the CES weights leave out.
# C1 Response-propensity gradient. Under the continuum-of-resistance idea, respondents who answer late resemble those
#    who never answer. If the education gap in Trump's share drifts with lateness, the drift hints at how the gap among
#    non-respondents differs, i.e. at phi. Lateness in an opt-in panel is a weak proxy: YouGov invites panelists in
#    batches and fills quotas, so the pre-wave start date mixes reluctance with sample management. The post-wave lag
#    (everyone who completed the pre wave is re-invited after the election) is closer to reluctance, but still opt-in.
# C2 Calibration on engagement. Opt-in panels over-represent politically engaged people, and the CES weights do not
#    use engagement. We add an engagement x education margin with targets from probability samples (ANES 2024, and the
#    CPS September 2023 Civic Engagement and Volunteering Supplement, which disagrees with the ANES on levels) to the
#    course alternative weighting and to the primary weight, and see how far the gap and the topline move.
# C3 How CES and benchmark engagement differ by education, and the change in the gap on the phi scale.
#
# Variables and codes (names checked with names() and against the sources cited):
# CES 2024 (Guide, CCES24_Common_pre/post.docx): starttime, endtime (pre wave, POSIXct, 2024-10-01 to 2024-11-04),
#   starttime_post, endtime_post (post wave, 2024-11-06 to 2024-12-09); page_presvote20post_timing > 0 = recruited
#   from a non-YouGov panel and asked the 2020 vote in 2024 (see R/ces2024_setup_core.R). Post-wave CC24_430a "During
#   the past year did you ... (Check all that apply)", one column per option, 1 selected, 2 not selected, asked of
#   every post-wave respondent: _1 Attend local political meetings (such as school board or city council), _2 Put up a
#   political sign (such as a lawn sign or bumper sticker), _3 Work for a candidate or campaign, _4 Attend a political
#   protest, march or demonstration, _5 Contact a public official, _6 Donate money to a candidate, campaign, or
#   political organization, _7 Donate blood, _8 None of these. Pre-wave newsint "follow what's going on in government
#   and public affairs ..." 1 most of the time, 2 some of the time, 3 only now and then, 4 hardly at all, 7 don't know
#   (asked only if the panel profile value is missing or older than 12 months).
# ANES 2024 (User Guide and Codebook 20260519), post-election, 1 yes 2 no unless noted, negative codes missing:
#   V242034 "In the past 12 months, did you attend a public meeting, such as a zoning or school board meeting, to
#   discuss a local issue?" (one case coded 5, not in the codebook, treated as missing; paper respondents -1);
#   V242013 "Did you wear a campaign button, put a campaign sticker on your car, or place a sign in your window or in
#   front of your house?"; V242014 "Did you do any (other) work for one of the parties or candidates?"; V242029 joined a
#   protest march, rally, or demonstration in the past 12 months (1 done, 2 not done); V242036 contacted a federal
#   elected official in the past 12 months; donations V242015 (to a candidate: 1-2 yes, 3 no), V242020 (to a party),
#   V242024 (to any other group that supported or opposed candidates). Pre-wave V241004 "How often do you pay attention
#   to what's going on in government and politics?" has five categories and a different stem, so newsint is not
#   matched to it. V241465x education (1-3 no bachelor's), V242095x voted, V242096x 1 Harris 2 Trump; weights V240107b
#   (full sample, post), V240102b (fresh web arm), V240101b (fresh face-to-face arm), PSU and stratum suffixes c and d;
#   V240003 sample type 1 panel, 2 fresh web, 3 fresh face to face. Validation file: val_turnout24 4 = linked, voted.
# CPS September 2023 CEV Supplement (technical documentation cpssep23.pdf, Attachment 7): PES12 "did you attend a public
#   meeting, such as a zoning or school board meeting, to discuss a local issue?" (the ANES item is copied from it),
#   PES13 "contact or visit a public official - at any level of government - to express your opinion?", 1 yes 2 no;
#   universe PRSUPINT = 1 (supplement interview), PRSELF 1 self 2 proxy response; PRTAGE, PRCITSHP 1-4 citizen, PEEDUCA
#   31-42 below a bachelor's; supplement weight PWNRWGT with 160 successive-difference replicate weights pwnrwgt1-160
#   in sep23nrrep.csv (variance 4/160 x sum of squared deviations), keyed by QSTNUM and OCCURNUM.
# Downloads (public, no login): https://www2.census.gov/programs-surveys/cps/datasets/2023/supp/sep23pub.csv,
#   .../sep23nrrep.csv and https://www2.census.gov/programs-surveys/cps/techdocs/cpssep23.pdf into data/raw/cps2023_sep/.
# Run from the repo root: Rscript R/framework_C_engagement.R (FRAMEWORK_C_B=20 for a quick end-to-end run).
set.seed(507)
source("R/ces2024_setup_core.R")
source("R/ces2024_estimators.R")   # model_main, est_one(), tilt()
suppressPackageStartupMessages(library(parallel))
options(survey.lonely.psu = "adjust")

out_file <- "results/framework_C_output.txt"
rds_file <- "results/framework_C.rds"
fig_dir <- "results/figures"
B <- as.integer(Sys.getenv("FRAMEWORK_C_B", "200"))
n_cores <- min(2, max(1, detectCores() - 1))   # results do not depend on it (per-replicate seeds)
# per-replicate seeds drawn once, before anything else uses random numbers
boot_seeds <- sample.int(.Machine$integer.max, B)

md_table <- function(df, digits = 4) {
  df[] <- lapply(df, function(x) if (is.numeric(x)) format(round(x, digits), big.mark = ",") else as.character(x))
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}
logit <- function(p) log(p / (1 - p))
q95 <- function(x) quantile(x, c(0.025, 0.975), na.rm = TRUE)
with_domain <- function(d, g) { d$domain <- g; d }

# ---- CES: timing and engagement columns ----
eng_items <- c(meet = "CC24_430a_1", sign = "CC24_430a_2", work = "CC24_430a_3", protest = "CC24_430a_4",
               contact = "CC24_430a_5", donate = "CC24_430a_6", blood = "CC24_430a_7")
extra <- read_csv(file.path(raw_dir, "CCES24_Common_OUTPUT_vv_topost_final.csv"),
                  col_select = c(caseid, starttime, endtime, starttime_post, endtime_post, newsint,
                                 all_of(unname(eng_items)), CC24_430a_8),
                  show_col_types = FALSE, progress = FALSE)
stopifnot(!anyDuplicated(extra$caseid), inherits(extra$starttime, "POSIXct"), inherits(extra$starttime_post, "POSIXct"))
pre_open <- min(extra$starttime)                    # first pre-wave interview of the whole CES
post_open <- min(extra$starttime_post, na.rm = TRUE)  # first post-wave interview
s <- s %>% left_join(extra, by = "caseid")
for (k in names(eng_items)) s[[k]] <- as.integer(s[[eng_items[[k]]]] == 1)
stopifnot(!anyNA(s[, c(names(eng_items), "starttime", "starttime_post")]), all(s$CC24_430a_8 %in% 1:2))
s$active4 <- as.integer(s$meet | s$sign | s$work | s$protest)
s$late_pre <- as.numeric(difftime(s$starttime, pre_open, units = "days"))
s$lag_post <- as.numeric(difftime(s$starttime_post, post_open, units = "days"))
s$asked2024 <- s$page_presvote20post_timing > 0
s$newsint_most <- ifelse(s$newsint %in% 1:4, as.integer(s$newsint == 1), NA)

# ---- C1: response-propensity gradient ----
# Quintiles of each timing measure among the validated two-party voters (the domain); labels fixed once and carried
# into the bootstrap, so a replicate re-estimates within the same groups.
dom <- s$domain
quint <- function(x) {
  br <- quantile(x[dom], 0:5 / 5)
  ifelse(dom, as.integer(cut(x, br, include.lowest = TRUE)), NA)
}
s$q_pre <- quint(s$late_pre)
s$q_post <- quint(s$lag_post)
stopifnot(all(table(s$q_pre) > 5000), all(table(s$q_post) > 5000))

# Statistics for the domain members in `rows`, under weight w. Delta is refitted within each quintile (model_main,
# all coefficients free) rather than taken from one model with a lateness interaction: the question is whether the
# whole conditional relationship differs among late responders, and a single interaction would force the age, sex,
# race and area terms to be the same in every quintile. apc averages over the quintile's own voters (as est_one does);
# apc_std averages the quintile's fit over all domain voters, so a drift in apc_std is not a composition effect.
# log_odds_gap is the unadjusted education difference in the log-odds of a Trump vote: its drift across quintiles is
# the lateness analogue of log phi.
group_stats <- function(d, w, rows, fit = TRUE) {
  k <- d$domain & rows
  nd <- d$no_degree[k] == 1; wh <- d$race5[k] == "White"; y <- d$trump[k]; wk <- w[k]
  t_nd <- wmean(y[nd], wk[nd]); t_d <- wmean(y[!nd], wk[!nd])
  out <- c(n = sum(k), trump = wmean(y, wk), gap_raw = t_nd - t_d,
           gap_white = wmean(y[nd & wh], wk[nd & wh]) - wmean(y[!nd & wh], wk[!nd & wh]),
           log_odds_gap = logit(t_nd) - logit(t_d))
  if (!fit) return(out)
  m <- !is.na(d$urban)
  dd <- d[k & m, ]; dd$.w <- w[k & m] / mean(w[k & m])
  f <- suppressWarnings(glm(model_main, data = dd, weights = .w, family = quasibinomial()))
  apc_over <- function(r) {
    p1 <- p0 <- d[r, ]; p1$no_degree <- 1; p0$no_degree <- 0
    wmean(predict(f, p1, type = "response") - predict(f, p0, type = "response"), w[r])
  }
  c(out, apc = apc_over(k & m), apc_std = apc_over(d$domain & m))
}
stopifnot(abs(group_stats(s, s$vvweight_post, TRUE)["apc"] - est_one(s, s$vvweight_post)["apc"]) < 1e-10)

timing_scheme <- list(pre = "q_pre", post = "q_post")
timing_stats <- function(d) {
  w <- d$vvweight_post
  res <- lapply(timing_scheme, function(v) sapply(1:5, function(q) group_stats(d, w, d[[v]] %in% q)))
  # pre-wave lateness among YouGov-profile respondents only: removes the panel-source channel
  res$pre_profile <- sapply(1:5, function(q) group_stats(d, w, d$q_pre %in% q & !d$asked2024, fit = FALSE))
  res
}
slope <- function(x) sum((1:5 - 3) * x) / 10   # OLS slope of five quintile values on 1..5
t0 <- Sys.time()
c1_est <- timing_stats(s)

c1_boot_one <- function(b) {
  set.seed(boot_seeds[b])
  timing_stats(s[sample.int(nrow(s), replace = TRUE), ])
}
c1_boot <- mclapply(seq_len(B), c1_boot_one, mc.cores = n_cores)
stopifnot(all(vapply(c1_boot, is.list, TRUE)))
c1_secs <- as.numeric(Sys.time() - t0, units = "secs")

c1_stats <- list(pre = c("gap_raw", "gap_white", "apc", "apc_std", "log_odds_gap", "trump"),
                 post = c("gap_raw", "gap_white", "apc", "apc_std", "log_odds_gap", "trump"),
                 pre_profile = c("gap_raw", "gap_white", "log_odds_gap", "trump"))
c1_labels <- c(pre = "Pre-wave lateness", post = "Post-wave response lag", pre_profile = "Pre-wave lateness, YouGov-profile respondents only")
c1_quint_tab <- bind_rows(lapply(names(c1_stats), function(sc) bind_rows(lapply(c1_stats[[sc]], function(st) {
  draws <- sapply(c1_boot, function(x) x[[sc]][st, ])   # 5 x B
  data.frame(timing = c1_labels[[sc]], statistic = st, quintile = 1:5, n = c1_est[[sc]]["n", ],
             estimate = c1_est[[sc]][st, ], lo = apply(draws, 1, q95)[1, ], hi = apply(draws, 1, q95)[2, ])
}))))
c1_slope_tab <- bind_rows(lapply(names(c1_stats), function(sc) bind_rows(lapply(c1_stats[[sc]], function(st) {
  sb <- vapply(c1_boot, function(x) slope(x[[sc]][st, ]), 0)
  est <- slope(c1_est[[sc]][st, ]); se <- sd(sb)
  data.frame(timing = c1_labels[[sc]], statistic = st, slope_per_quintile = est, se = se,
             lo = q95(sb)[1], hi = q95(sb)[2], z = est / se, p_two_sided = 2 * pnorm(-abs(est / se)),
             q5_minus_q1 = c1_est[[sc]][st, 5] - c1_est[[sc]][st, 1],
             min_detectable_slope_80 = 2.8 * se, row.names = NULL)
}))))

c1_extrap <- c1_slope_tab %>% filter(statistic == "log_odds_gap") %>%
  transmute(timing, slope_log_odds_gap = slope_per_quintile, lo, hi,
            phi_k3 = exp(3 * slope_per_quintile), phi_k3_lo = exp(3 * lo), phi_k3_hi = exp(3 * hi),
            phi_k5 = exp(5 * slope_per_quintile), phi_k5_lo = exp(5 * lo), phi_k5_hi = exp(5 * hi),
            steps_to_tipping = ifelse(slope_per_quintile < 0, log(0.625) / slope_per_quintile, NA))

# Who responds late (domain, unweighted): panel source, demographics, engagement, and the mean primary weight
who_late <- function(v, tv) {
  dd <- s[s$domain, ]
  bind_rows(lapply(1:5, function(q) {
    x <- dd[dd[[v]] %in% q, ]
    data.frame(quintile = q, n = nrow(x),
               days_from = min(x[[tv]]), days_to = max(x[[tv]]),
               asked_2024 = mean(x$asked2024), no_degree = mean(x$no_degree), age = mean(x$age),
               female = mean(x$female), white = mean(x$race5 == "White"), black = mean(x$race5 == "Black"),
               hispanic = mean(x$race5 == "Hispanic"), rural = mean(x$urban %in% "Rural"),
               newsint_most = mean(x$newsint_most, na.rm = TRUE), meet = mean(x$meet), active4 = mean(x$active4),
               trump_unweighted = mean(x$trump), mean_weight = mean(x$vvweight_post))
  }))
}
c1_who <- list(pre = who_late("q_pre", "late_pre"), post = who_late("q_post", "lag_post"))
c1_timing_cor <- with(s[s$domain, ], cor(late_pre, lag_post, method = "spearman"))
# Pre-wave fielding by start day (domain voters, days with at least 100): YouGov invites panelists in batches to fill
# its sample-matching frame, so the start date tracks which profiles were being sought, not only reluctance.
c1_days <- s[s$domain, ] %>% mutate(day = as.Date(starttime)) %>% group_by(day) %>%
  summarise(n = n(), trump_no_degree = wmean(trump[no_degree == 1], vvweight_post[no_degree == 1]),
            trump_degree = wmean(trump[no_degree == 0], vvweight_post[no_degree == 0]),
            trump_all = wmean(trump, vvweight_post),   # not named `trump`: that would mask the column below
            no_degree = mean(no_degree), republican_id = mean(rep_id, na.rm = TRUE), asked_2024 = mean(asked2024),
            mean_weight = mean(vvweight_post), .groups = "drop") %>%
  mutate(gap_raw = trump_no_degree - trump_degree) %>% filter(n >= 100) %>% mutate(day = format(day))
# Lateness regressed on panel source and demographics (domain, unweighted OLS; descriptive)
lm_late <- lm(late_pre ~ asked2024 + no_degree + race5 + age4 + female + urban, data = s[s$domain, ])
lm_lag <- lm(lag_post ~ asked2024 + no_degree + race5 + age4 + female + urban, data = s[s$domain, ])
c1_lm_tab <- data.frame(term = names(coef(lm_late)), pre_lateness_days = coef(lm_late),
                        se_pre = sqrt(diag(vcov(lm_late))), post_lag_days = coef(lm_lag),
                        se_post = sqrt(diag(vcov(lm_lag))), row.names = NULL)

# ---- C2: benchmark engagement rates by education ----
yn <- function(x) ifelse(x %in% 1, 1L, ifelse(x %in% 2, 0L, NA_integer_))
any_of <- function(...) {   # 1 if any item is 1, 0 if all are 0, otherwise missing
  m <- cbind(...)
  ifelse(rowSums(m == 1, na.rm = TRUE) > 0, 1L, ifelse(rowSums(is.na(m)) == 0, 0L, NA_integer_))
}
anes <- read_csv("data/raw/anes2024/anes_timeseries_2024_csv_20260519.csv",
                 col_select = c(V240001, V240003, V240107b, V240107c, V240107d, V240101b, V240101c, V240101d,
                                V240102b, V240102c, V240102d, V241465x, V242034, V242013, V242014, V242029, V242036,
                                V242015, V242020, V242024, V242095x, V242096x),
                 show_col_types = FALSE, progress = FALSE) %>%
  mutate(no_degree = ifelse(V241465x %in% 1:5, as.integer(V241465x <= 3), NA),
         meet = yn(V242034), sign = yn(V242013), work = yn(V242014), protest = yn(V242029), contact = yn(V242036),
         donate = any_of(ifelse(V242015 %in% 1:2, 1L, ifelse(V242015 %in% 3, 0L, NA)), yn(V242020), yn(V242024)),
         active4 = any_of(meet, sign, work, protest))
val <- read_csv("data/raw/anes2024/anes_timeseries_2024_csv_VoterValidation.csv",
                col_select = c(V240001, val_turnout24), show_col_types = FALSE, progress = FALSE)
stopifnot(!anyDuplicated(val$V240001), all(anes$V240001 %in% val$V240001))
anes <- anes %>% left_join(val, by = "V240001") %>%
  mutate(validated_2p = val_turnout24 %in% 4 & V242096x %in% 1:2)
anes_items <- c("meet", "sign", "work", "protest", "contact", "donate", "active4")
ces_items <- c(anes_items, "blood")

anes_des <- function(wt, psu, stratum, rows) {
  svydesign(ids = as.formula(paste0("~", psu)), strata = as.formula(paste0("~", stratum)),
            weights = as.formula(paste0("~", wt)), nest = TRUE, data = anes[rows, ])
}
ok_edu <- !is.na(anes$no_degree)
des_full <- anes_des("V240107b", "V240107c", "V240107d", !is.na(anes$V240107b) & ok_edu)
des_web <- anes_des("V240102b", "V240102c", "V240102d", anes$V240003 == 2 & !is.na(anes$V240102b) & ok_edu)
des_f2f <- anes_des("V240101b", "V240101c", "V240101d", anes$V240003 == 3 & !is.na(anes$V240101b) & ok_edu)
# Rao-Wu bootstrap replicates (as in R/external_benchmarks_2024.R): replicate b feeds CES bootstrap replicate b
rep_full <- as.svrepdesign(des_full, type = "subbootstrap", replicates = B)
rep_web <- as.svrepdesign(des_web, type = "subbootstrap", replicates = B)
rep_f2f <- as.svrepdesign(des_f2f, type = "subbootstrap", replicates = B)

# rate of item x by education (rows: degree, no degree), one column per weight column
rate_by_edu <- function(W, x, nd) {
  W <- as.matrix(W); ok <- !is.na(x) & !is.na(nd)
  W <- W[ok, , drop = FALSE]; x <- x[ok]; nd <- nd[ok]
  rbind(degree = colSums(W * (x * (nd == 0))) / colSums(W * (nd == 0)),
        no_degree = colSums(W * (x * (nd == 1))) / colSums(W * (nd == 1)))
}
anes_rates <- function(des, rep, rows = TRUE) {
  a <- des$variables; rows <- rep_len(rows, nrow(a))
  lapply(setNames(anes_items, anes_items), function(it) {
    x <- ifelse(rows, a[[it]], NA)
    list(point = rate_by_edu(weights(des), x, a$no_degree)[, 1],
         draws = rate_by_edu(weights(rep, "analysis"), x, a$no_degree))
  })
}
bench <- list(anes_full = anes_rates(des_full, rep_full), anes_web = anes_rates(des_web, rep_web),
              anes_f2f = anes_rates(des_f2f, rep_f2f),
              anes_voters = anes_rates(des_full, rep_full, des_full$variables$validated_2p))

# CPS September 2023 CEV supplement, adult citizens with a supplement interview
cps <- read_csv("data/raw/cps2023_sep/sep23pub.csv",
                col_select = c(QSTNUM, OCCURNUM, PRTAGE, PRCITSHP, PEEDUCA, PRSUPINT, PRSELF, PES12, PES13, PWNRWGT),
                col_types = cols(.default = "d"), progress = FALSE) %>%
  filter(PRTAGE >= 18, PRCITSHP %in% 1:4, PRSUPINT == 1)
cps_rep <- read_csv("data/raw/cps2023_sep/sep23nrrep.csv", col_types = cols(.default = "d"), progress = FALSE)
cps <- cps %>% left_join(cps_rep, by = c("QSTNUM", "OCCURNUM"))
stopifnot(!anyNA(cps$pwnrwgt1), all(abs(cps$pwnrwgt0 - cps$PWNRWGT) < 1e-6 * pmax(1, cps$PWNRWGT)),
          all(cps$PEEDUCA %in% 31:46))
cps <- cps %>% mutate(no_degree = as.integer(PEEDUCA <= 42), meet = yn(PES12), contact = yn(PES13))
cps_W <- as.matrix(cps[, paste0("pwnrwgt", 1:160)])
# Successive-difference replicates are not bootstrap draws; theta + 2 (theta_r - theta) has the SDR variance
# (4/160 sum (theta_r - theta)^2), so it serves as draw b, cycling through the 160 replicates when B > 160.
cps_rates <- function(rows) {
  lapply(c(meet = "meet", contact = "contact"), function(it) {
    x <- ifelse(rep_len(rows, nrow(cps)), cps[[it]], NA)
    p <- rate_by_edu(cps$PWNRWGT, x, cps$no_degree)[, 1]
    r <- rate_by_edu(cps_W, x, cps$no_degree)
    idx <- (seq_len(B) - 1) %% 160 + 1
    list(point = p, draws = p + 2 * (r[, idx, drop = FALSE] - p), sdr_se = sqrt(4 / 160 * rowSums((r - p)^2)))
  })
}
bench$cps_all <- cps_rates(TRUE)
bench$cps_self <- cps_rates(cps$PRSELF == 1)
cps_n <- c(all = sum(!is.na(cps$meet)), self = sum(!is.na(cps$meet) & cps$PRSELF == 1))

# ---- C2: weightings with an engagement x education margin ----
# Primary-weight margins among respondents matched to a voter record, formed as in R/ces2024_course_analysis.R
s$vote24 <- ifelse(s$CC24_410 %in% 1, "Harris", ifelse(s$CC24_410 %in% 2, "Trump", ifelse(s$CC24_410 %in% 3:8, "Other", "No vote reported")))
s$turnout24 <- ifelse(s$validated_voter, "Voted", "Did not vote")
s$born_again_yes <- ifelse(s$born_again == "Yes", "Yes", "Not yes")
matched <- !is.na(s$vvweight_post)
recal_vars <- c("age4", "sex", "educ6", "race5", "born_again_yes", "state", "vote20", "vote24", "turnout24")
targets_recal <- lapply(setNames(recal_vars, recal_vars), function(v) prop(tapply(s$vvweight_post[matched], s[[v]][matched], sum)))
recal <- function(d) {
  k <- !is.na(d$vvweight_post); w <- d$vvweight_post
  w[k] <- rake_ipf(d[k, ], targets_recal, w = w[k])
  w
}
no_deg_levels <- c("No HS", "HS", "Some college", "2-year")
nd_acs <- sum(targets_demo$educ6[no_deg_levels])   # adult citizens without a degree, ACS
nd_vv <- sum(targets_recal$educ6[no_deg_levels])    # the same share under vvweight_post (matched respondents)
for (it in ces_items) s[[paste0("edu_", it)]] <- paste0(s$no_degree, "|", s[[it]])
# The margin is the benchmark's engagement rate within each education group times the education share the base
# weighting already uses, so it adds information on engagement only and does not fight the education margin.
edu_margin <- function(p, nd_share) {
  c("0|0" = (1 - nd_share) * (1 - p[["degree"]]), "0|1" = (1 - nd_share) * p[["degree"]],
    "1|0" = nd_share * (1 - p[["no_degree"]]), "1|1" = nd_share * p[["no_degree"]])
}
# items: one engagement x education margin per item, all from the same source
specs <- list(anes_meet = list(source = "anes_full", items = "meet", label = "Local meeting, ANES full sample"),
              anes_web_meet = list(source = "anes_web", items = "meet", label = "Local meeting, ANES fresh web arm"),
              cps_meet = list(source = "cps_all", items = "meet", label = "Local meeting, CPS 2023 CEV"),
              cps_contact = list(source = "cps_all", items = "contact", label = "Contact official, CPS 2023 CEV"),
              cps_meet_contact = list(source = "cps_all", items = c("meet", "contact"),
                                      label = "Local meeting and contact official (two margins), CPS 2023 CEV"),
              anes_donate = list(source = "anes_full", items = "donate", label = "Donate, ANES full sample"),
              anes_active4 = list(source = "anes_full", items = "active4",
                                  label = "Any of meeting, sign, campaign work, protest, ANES full sample"))
spec_rates <- function(b = NULL) lapply(specs, function(sp) lapply(setNames(sp$items, sp$items), function(it) {
  r <- bench[[sp$source]][[it]]
  if (is.null(b)) r$point else r$draws[, b]
}))
eng_margins <- function(rates_sp, nd_share) {
  setNames(lapply(rates_sp, edu_margin, nd_share = nd_share), paste0("edu_", names(rates_sp)))
}

# Raking the base weight once more with the extra margin equals raking from scratch with all margins (both are the
# projection onto the same constraints within the same product form), so we start from the base weights.
weightings <- function(d, rates) {
  w_alt <- rake_ipf(d, targets_v20)
  w_pri <- recal(d)
  k <- !is.na(d$vvweight_post)
  W <- list(alternative = w_alt, primary = w_pri)
  for (sp in names(specs)) {
    W[[paste0("alternative+", sp)]] <- rake_ipf(d, c(targets_v20, eng_margins(rates[[sp]], nd_acs)), w = w_alt)
    wp <- w_pri
    wp[k] <- rake_ipf(d[k, ], c(targets_recal, eng_margins(rates[[sp]], nd_vv)), w = w_pri[k])
    W[[paste0("primary+", sp)]] <- wp
  }
  W
}
base_of <- function(nm) ifelse(grepl("^alternative", nm), "alternative", "primary")

# Implied phi of a reweighting: the change in Trump's weighted odds among domain voters without a degree over the
# change among those with one. tilt(phi) has exactly this ratio, so a reweighting with ratio phi_w acts on the
# education-specific Trump odds like a correction for selection phi_w.
phi_w <- function(d, w_new, w_base) {
  k <- d$domain; nd <- d$no_degree[k] == 1; tr <- d$trump[k] == 1; a <- w_new[k]; b <- w_base[k]
  odds <- function(w, g) sum(w[g & tr]) / sum(w[g & !tr])
  (odds(a, nd) / odds(b, nd)) / (odds(a, !nd) / odds(b, !nd))
}
# engagement rates by education among adult citizens (rows with a weight) and among domain voters
ces_rates <- function(d, w, rows = TRUE) {
  ok <- !is.na(w) & rows
  sapply(ces_items, function(it) rate_by_edu(w[ok], d[[it]][ok], d$no_degree[ok])[, 1])
}
c2_stats <- c("topline_harris", "gap_raw", "gap_white", "apc", "apc_white")
c2_eval <- function(d, W) {
  est <- sapply(W, function(w) est_one(d, w)[c2_stats])
  phi <- vapply(names(W), function(nm) phi_w(d, W[[nm]], W[[base_of(nm)]]), 0)
  rates <- lapply(W[c("alternative", "primary", "alternative+anes_meet", "primary+anes_meet")], function(w)
    list(adults = ces_rates(d, w), domain = ces_rates(d, w, d$domain)))
  list(est = rbind(est, phi_w = phi), rates = rates)
}

t1 <- Sys.time()
W_full <- weightings(s, spec_rates())
c2_est <- c2_eval(s, W_full)
stopifnot(max(abs(c2_est$est[c2_stats, "primary"] - est_one(s, s$vvweight_post)[c2_stats])) < 1e-8)
ces_unweighted <- list(adults = ces_rates(s, rep(1, nrow(s))), domain = ces_rates(s, rep(1, nrow(s)), s$domain))

c2_boot_one <- function(b) {
  set.seed(boot_seeds[b])
  sb <- s[sample.int(nrow(s), replace = TRUE), ]
  c2_eval(sb, weightings(sb, spec_rates(b)))
}
c2_boot <- mclapply(seq_len(B), c2_boot_one, mc.cores = n_cores)
stopifnot(all(vapply(c2_boot, is.list, TRUE)))
c2_secs <- as.numeric(Sys.time() - t1, units = "secs")
c2_draws <- simplify2array(lapply(c2_boot, `[[`, "est"))   # statistic x weighting x replicate

wt_labels <- c(alternative = "Alternative (ACS demographics, state, certified 2020 vote)",
               primary = "Primary (vvweight_post, recalibrated in each replicate)",
               setNames(paste("Alternative +", vapply(specs, `[[`, "", "label")), paste0("alternative+", names(specs))),
               setNames(paste("Primary +", vapply(specs, `[[`, "", "label")), paste0("primary+", names(specs))))
c2_tab <- bind_rows(lapply(colnames(c2_est$est), function(k) bind_rows(lapply(c(c2_stats, "phi_w"), function(st) {
  if (st == "phi_w" && k %in% c("alternative", "primary")) return(NULL)
  data.frame(weighting = wt_labels[[k]], statistic = st, estimate = c2_est$est[st, k],
             se = sd(c2_draws[st, k, ]), lo = q95(c2_draws[st, k, ])[1], hi = q95(c2_draws[st, k, ])[2], row.names = NULL)
}))))
# paired differences against the base weighting; the topline also as the share of its distance to the certified result
c2_diff_tab <- bind_rows(lapply(setdiff(colnames(c2_est$est), c("alternative", "primary")), function(k) {
  bs <- base_of(k)
  bind_rows(lapply(c2_stats, function(st) {
    db <- c2_draws[st, k, ] - c2_draws[st, bs, ]
    data.frame(weighting = wt_labels[[k]], statistic = st, minus = bs, difference = c2_est$est[st, k] - c2_est$est[st, bs],
               se = sd(db), lo = q95(db)[1], hi = q95(db)[2], row.names = NULL)
  }), {
    sh <- (c2_draws["topline_harris", k, ] - c2_draws["topline_harris", bs, ]) / (cert_harris - c2_draws["topline_harris", bs, ])
    data.frame(weighting = wt_labels[[k]], statistic = "share of topline distance to certified closed", minus = bs,
               difference = (c2_est$est["topline_harris", k] - c2_est$est["topline_harris", bs]) /
                 (cert_harris - c2_est$est["topline_harris", bs]),
               se = sd(sh), lo = q95(sh)[1], hi = q95(sh)[2])
  })
}))
topline_tab <- data.frame(weighting = wt_labels[colnames(c2_est$est)], topline_harris = c2_est$est["topline_harris", ],
                          certified = cert_harris, distance = c2_est$est["topline_harris", ] - cert_harris, row.names = NULL)

# phi with the same apc shift: tilt() the base weight until its apc equals the engagement weighting's apc (point only)
phi_apc <- function(k) {
  bs <- base_of(k); target <- c2_est$est["apc", k]
  f <- function(lp) est_one(s, tilt(s, W_full[[bs]], exp(lp)))["apc"] - target
  exp(uniroot(f, c(-1.5, 1.5), tol = 1e-6)$root)
}
phi_tab <- bind_rows(lapply(setdiff(colnames(c2_est$est), c("alternative", "primary")), function(k)
  data.frame(weighting = wt_labels[[k]], phi_w = c2_est$est["phi_w", k], lo = q95(c2_draws["phi_w", k, ])[1],
             hi = q95(c2_draws["phi_w", k, ])[2], log_phi_w = log(c2_est$est["phi_w", k]),
             phi_same_apc_shift = phi_apc(k), row.names = NULL)))

# Leverage of one engagement margin: target the alternative weighting's own CES rates with the odds of engagement in one
# education group multiplied by 0.5 or 2 (far beyond the benchmark disagreements below). Within education, engagement
# relates only weakly to the vote, so this bounds how much any engagement benchmark could move the gap.
lev_tab <- bind_rows(lapply(c("meet", "contact", "donate", "active4"), function(it) {
  base_r <- c2_est$rates$alternative$adults[, it]
  bind_rows(lapply(list(c(nd = 0.5, d = 1), c(nd = 2, d = 1), c(nd = 1, d = 0.5), c(nd = 1, d = 2)), function(f) {
    p <- setNames(plogis(qlogis(base_r) + log(c(f[["d"]], f[["nd"]]))), c("degree", "no_degree"))
    w <- rake_ipf(s, c(targets_v20, setNames(list(edu_margin(p, nd_acs)), paste0("edu_", it))), w = W_full$alternative)
    e <- est_one(s, w)
    data.frame(item = it, odds_factor_no_degree = f[["nd"]], odds_factor_degree = f[["d"]],
               target_degree = p[["degree"]], target_no_degree = p[["no_degree"]],
               topline_shift = e[["topline_harris"]] - c2_est$est["topline_harris", "alternative"],
               gap_raw_shift = e[["gap_raw"]] - c2_est$est["gap_raw", "alternative"],
               apc_shift = e[["apc"]] - c2_est$est["apc", "alternative"], phi_w = phi_w(s, w, W_full$alternative))
  }))
}))

# Discriminating power of the checks before reading them. The topline check: tilt() keeps the weighted two-party split
# by construction, so selection that differs by education (phi) leaves the topline where it is and moves the gap; a
# common odds factor (phi = 1, all Trump weights scaled) moves the topline and leaves the log-odds gap. The engagement
# check: how much the domain voters' weighted meeting rates move when phi moves.
power_tab <- bind_rows(lapply(c(0.625, 0.8, 1, 1.25, 1.6), function(ph) {
  w <- tilt(s, s$vvweight_post, ph); e <- est_one(s, w); r <- ces_rates(s, w, s$domain)
  data.frame(phi = ph, topline_harris = e[["topline_harris"]], gap_raw = e[["gap_raw"]], apc = e[["apc"]],
             log_odds_gap = group_stats(s, w, TRUE, fit = FALSE)[["log_odds_gap"]],
             meet_degree = r["degree", "meet"], meet_no_degree = r["no_degree", "meet"],
             active4_degree = r["degree", "active4"], active4_no_degree = r["no_degree", "active4"])
}))
common_odds <- function(cf) {   # every Trump voter's weight times cf
  w <- s$vvweight_post; k <- s$domain & s$trump %in% 1; w[k] <- w[k] * cf
  e <- est_one(s, w)
  data.frame(trump_weight_factor = cf, topline_harris = e[["topline_harris"]], gap_raw = e[["gap_raw"]], apc = e[["apc"]],
             log_odds_gap = group_stats(s, w, TRUE, fit = FALSE)[["log_odds_gap"]])
}
common_tab <- bind_rows(lapply(c(0.9, 1, 1.1), common_odds))

# ---- C3: engagement by education, CES against the benchmarks ----
rate_row <- function(source, population, item, point, draws = NULL, se = NULL) {
  if (is.null(se)) se <- apply(draws, 1, sd)
  data.frame(source = source, population = population, item = item, education = c("degree", "no degree"),
             rate = unname(point), se = unname(se), row.names = NULL)
}
ces_boot_rates <- function(wk, pop, it) sapply(c2_boot, function(x) x$rates[[wk]][[pop]][, it])
c3_rates <- bind_rows(
  bind_rows(lapply(ces_items, function(it) bind_rows(
    rate_row("CES unweighted", "adult citizens", it, ces_unweighted$adults[, it], se = c(NA, NA)),
    rate_row("CES alternative weight", "adult citizens", it, c2_est$rates$alternative$adults[, it], ces_boot_rates("alternative", "adults", it)),
    rate_row("CES primary weight", "adult citizens (matched)", it, c2_est$rates$primary$adults[, it], ces_boot_rates("primary", "adults", it)),
    rate_row("CES primary weight", "validated two-party voters", it, c2_est$rates$primary$domain[, it], ces_boot_rates("primary", "domain", it))))),
  bind_rows(lapply(anes_items, function(it) bind_rows(
    rate_row("ANES full sample (V240107b)", "adult citizens", it, bench$anes_full[[it]]$point, bench$anes_full[[it]]$draws),
    rate_row("ANES fresh web arm (V240102b)", "adult citizens", it, bench$anes_web[[it]]$point, bench$anes_web[[it]]$draws),
    rate_row("ANES fresh face-to-face arm (V240101b)", "adult citizens", it, bench$anes_f2f[[it]]$point, bench$anes_f2f[[it]]$draws),
    rate_row("ANES full sample (V240107b)", "validated two-party voters", it, bench$anes_voters[[it]]$point, bench$anes_voters[[it]]$draws)))),
  bind_rows(lapply(c("meet", "contact"), function(it) bind_rows(
    rate_row("CPS Sep 2023 CEV (PWNRWGT)", "adult citizens", it, bench$cps_all[[it]]$point, se = bench$cps_all[[it]]$sdr_se),
    rate_row("CPS Sep 2023 CEV, self-response only", "adult citizens", it, bench$cps_self[[it]]$point, se = bench$cps_self[[it]]$sdr_se)))))

# Over-engagement: odds ratio CES (alternative weight) against a benchmark within each education group, and their ratio
# (no degree over degree). Above 1 in both groups: the CES over-represents engaged people; a ratio below 1 means the
# excess is larger among graduates.
over_tab <- bind_rows(lapply(list(c("anes_full", "alternative", "adults"), c("anes_web", "alternative", "adults"),
                                  c("cps_all", "alternative", "adults"), c("cps_self", "alternative", "adults"),
                                  c("anes_full", "primary", "adults"), c("anes_voters", "primary", "domain")), function(x) {
  its <- intersect(names(bench[[x[1]]]), c("meet", "sign", "work", "protest", "contact", "donate", "active4"))
  bind_rows(lapply(its, function(it) {
    cp <- c2_est$rates[[x[2]]][[x[3]]][, it]; cd <- ces_boot_rates(x[2], x[3], it)
    bp <- bench[[x[1]]][[it]]$point; bd <- bench[[x[1]]][[it]]$draws
    lor <- logit(cp) - logit(bp); lord <- logit(cd) - logit(bd)
    data.frame(benchmark = x[1], ces_weight = x[2], population = x[3], item = it,
               or_degree = exp(lor[1]), or_no_degree = exp(lor[2]),
               ratio_nd_over_d = exp(lor[2] - lor[1]),
               ratio_lo = exp(q95(lord[2, ] - lord[1, ])[1]), ratio_hi = exp(q95(lord[2, ] - lord[1, ])[2]), row.names = NULL)
  }))
}))

# Engagement and the vote among domain voters (primary weight): the margin can move the gap only through this
eng_vote <- bind_rows(lapply(ces_items, function(it) {
  d <- s[s$domain, ]; w <- d$vvweight_post
  bind_rows(lapply(0:1, function(nd) bind_rows(lapply(0:1, function(e) {
    i <- d$no_degree == nd & d[[it]] == e
    data.frame(item = it, no_degree = nd, engaged = e, n = sum(i), trump = wmean(d$trump[i], w[i]))
  }))))
}))

item_map <- data.frame(
  concept = c("Local public meeting", "Sign / sticker / button", "Work for campaign", "Protest", "Contact official",
              "Donate", "Donate blood", "Political interest"),
  ces = c("CC24_430a_1: attend local political meetings (such as school board or city council), past year",
          "CC24_430a_2: put up a political sign (such as a lawn sign or bumper sticker), past year",
          "CC24_430a_3: work for a candidate or campaign, past year",
          "CC24_430a_4: attend a political protest, march or demonstration, past year",
          "CC24_430a_5: contact a public official, past year",
          "CC24_430a_6: donate money to a candidate, campaign, or political organization, past year",
          "CC24_430a_7: donate blood, past year", "newsint (pre): follow government and public affairs, 4 categories"),
  anes = c("V242034: attend a public meeting, such as a zoning or school board meeting, to discuss a local issue, past 12 months",
           "V242013: wear a campaign button, campaign sticker on car, or sign in window/front of house (this campaign)",
           "V242014: any (other) work for one of the parties or candidates (asked after the rally item)",
           "V242029: joined a protest march, rally, or demonstration, past 12 months",
           "V242036: contacted a FEDERAL elected official or staff, past 12 months (narrower)",
           "V242015 / V242020 / V242024: gave money to a candidate / party / other group (this election year)",
           "none", "V241004: pay attention to government and politics, 5 categories (not matched)"),
  cps = c("PES12: same wording as ANES V242034 (Sept 2023, past 12 months)", "", "", "",
          "PES13: contact or visit a public official at any level of government", "", "", "PES10 news frequency (not matched)"),
  match = c("good: same concept; CES 'political meetings' adds city council and is a check-all list", "good",
            "fair: '(other)' in ANES follows the rally item", "good (ANES adds 'rally')",
            "poor in ANES (federal only), good in CPS", "fair: composite", "no benchmark", "not matched"),
  stringsAsFactors = FALSE)

# ---- Figures ----
dir.create(fig_dir, showWarnings = FALSE)
png(file.path(fig_dir, "framework_C_timing.png"), width = 1400, height = 650, res = 140)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2.5, 1))
for (sc in c("pre", "post")) {
  x <- c1_quint_tab[c1_quint_tab$timing == c1_labels[[sc]], ]
  a <- x[x$statistic == "apc", ]; g <- x[x$statistic == "gap_raw", ]
  plot(a$quintile, 100 * a$estimate, ylim = 100 * range(c(a$lo, a$hi, g$lo, g$hi)), pch = 19, xlab = "Quintile (1 = earliest)",
       ylab = "Points", main = c1_labels[[sc]], xaxt = "n")
  axis(1, 1:5)
  arrows(a$quintile, 100 * a$lo, a$quintile, 100 * a$hi, angle = 90, code = 3, length = 0.03)
  points(g$quintile + 0.15, 100 * g$estimate, pch = 1, col = "grey40")
  arrows(g$quintile + 0.15, 100 * g$lo, g$quintile + 0.15, 100 * g$hi, angle = 90, code = 3, length = 0.03, col = "grey40")
  legend("topleft", c("Delta (apc)", "Unadjusted gap"), pch = c(19, 1), col = c("black", "grey40"), bty = "n", cex = 0.8)
}
invisible(dev.off())
png(file.path(fig_dir, "framework_C_engagement.png"), width = 2100, height = 700, res = 140)
par(mfrow = c(1, 3), mar = c(4.5, 15, 2.5, 1))
fig_titles <- c(meet = "Attended a local public meeting", contact = "Contacted a public official (ANES: federal only)",
                active4 = "Any of meeting, sign, campaign work, protest")
for (it in names(fig_titles)) {
  x <- c3_rates[c3_rates$item == it & c3_rates$population == "adult citizens", ]
  srcs <- unique(x$source); yy <- seq_along(srcs)
  xd <- x[x$education == "degree", ]; xn <- x[x$education == "no degree", ]
  plot(100 * xd$rate[match(srcs, xd$source)], yy, xlim = c(0, 100 * max(x$rate) * 1.1), yaxt = "n", pch = 19,
       xlab = "Percent", ylab = "", main = fig_titles[[it]])
  points(100 * xn$rate[match(srcs, xn$source)], yy, pch = 1)
  axis(2, yy, srcs, las = 1, cex.axis = 0.7)
  legend("bottomright", c("Degree", "No degree"), pch = c(19, 1), bty = "n", cex = 0.8)
}
invisible(dev.off())

# ---- Write ----
fmt <- function(df) md_table(df)
out <- c("# Framework C: response timing and political engagement", "",
         sprintf("Bootstrap replicates B = %d (C1 %.0f s, C2 %.0f s on %d cores); per-replicate seeds drawn once from set.seed(507).",
                 B, c1_secs, c2_secs, n_cores),
         sprintf("Certified Harris two-party share: %.4f. Domain: %d validated two-party voters.", cert_harris, sum(s$domain)), "",
         "## C1 Response-propensity gradient (primary weight vvweight_post fixed, respondents resampled)", "",
         sprintf("Pre-wave lateness = days from the first pre-wave interview (%s UTC); post-wave lag = days from the first post-wave interview (%s UTC). Spearman correlation between the two among domain voters: %.3f.",
                 format(pre_open), format(post_open), c1_timing_cor), "",
         "### Estimates by quintile (95% percentile intervals)", "", fmt(c1_quint_tab), "",
         "### Linear trend across quintiles (OLS slope of the five quintile estimates; se, interval and p from the bootstrap; min_detectable_slope_80 = 2.8 se)", "",
         fmt(c1_slope_tab), "",
         "### Who responds late (domain voters, unweighted means)", "", "Pre-wave lateness:", "", fmt(c1_who$pre), "",
         "Post-wave lag:", "", fmt(c1_who$post), "",
         "Pre-wave start day (domain voters; Trump shares and gap under the primary weight; other columns unweighted):", "",
         fmt(c1_days), "",
         "### Lateness regressed on panel source and demographics (domain voters, OLS, days)", "", fmt(c1_lm_tab), "",
         "### Continuum-of-resistance extrapolation of the log-odds gap (illustration only)", "",
         "If non-respondents sat k quintile steps beyond the sample centre (quintile 3) on the same linear gradient, log phi = k x slope (positive slope: the gap is larger among late responders, so phi > 1). steps_to_tipping: k at which phi reaches 0.625 (only for a negative slope).", "",
         fmt(c1_extrap), "",
         "## C2 Item mapping", "", fmt(item_map), "",
         "Format: the CES item is one check-all-that-apply list; the ANES and the CPS ask a separate yes/no question per activity. Check-all lists usually draw fewer endorsements than forced yes/no questions, so CES levels are biased down relative to the benchmarks; if that format effect is a common odds factor in both education groups, the education comparison (ratio of odds ratios) is unaffected. ANES fresh respondents were assigned to a web or a face-to-face arm (not randomized against the CES); the web arm is the closer mode match. The CPS refers to September 2022-September 2023, allows proxy answers (self-response variant shown) and had about 30% household and a further 30% person nonresponse.", "",
         sprintf("CPS September 2023 CEV: %d adult citizens with a supplement interview and a valid PES12 answer (%d self-reports).", cps_n[["all"]], cps_n[["self"]]),
         sprintf("ACS no-degree share of adult citizens %.4f; under vvweight_post among matched respondents %.4f.", nd_acs, nd_vv), "",
         "## Discriminating power of the checks (primary weight)", "",
         "tilt(phi): Trump voters' weights shift between education groups with the two-party split held fixed.", "", fmt(power_tab), "",
         "Common odds factor: every Trump voter's weight multiplied by the same factor.", "", fmt(common_tab), "",
         "## C2 Estimates under each weighting (bootstrap redoes all raking and draws benchmark targets; 95% percentile intervals)", "",
         fmt(c2_tab), "",
         "### Paired differences against the base weighting", "", fmt(c2_diff_tab), "",
         "### Topline against the certified result", "", fmt(topline_tab), "",
         "### On the phi scale", "",
         "phi_w: change in Trump's weighted odds among domain voters without a degree over the change among those with one (tilt(phi) has ratio phi). phi_same_apc_shift: the phi for which tilt() of the base weight moves apc as much as the engagement margin does.", "",
         fmt(phi_tab), "",
         "### Leverage of one engagement margin (alternative base, point estimates): CES rate odds scaled in one education group", "",
         fmt(lev_tab), "",
         "## C3 Engagement rates by education", "", fmt(c3_rates), "",
         "### Over-engagement odds ratios, CES against benchmark, and their ratio (no degree over degree, 95% interval)", "",
         fmt(over_tab), "",
         "### Trump's share among domain voters by engagement and education (primary weight)", "", fmt(eng_vote))
writeLines(out, out_file)
saveRDS(list(B = B, c1_est = c1_est, c1_quint_tab = c1_quint_tab, c1_slope_tab = c1_slope_tab, c1_who = c1_who,
             c1_timing_cor = c1_timing_cor, c1_lm_tab = c1_lm_tab, item_map = item_map, bench = bench, cps_n = cps_n,
             power_tab = power_tab, common_tab = common_tab, c2_est = c2_est, c2_draws = c2_draws, c2_tab = c2_tab,
             c2_diff_tab = c2_diff_tab, topline_tab = topline_tab, phi_tab = phi_tab, c3_rates = c3_rates,
             over_tab = over_tab, eng_vote = eng_vote, cert_harris = cert_harris, c1_days = c1_days, c1_extrap = c1_extrap,
             lev_tab = lev_tab), rds_file)
cat(out, sep = "\n")
