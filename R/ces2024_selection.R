# Where the error in a comparison comes from. Common-odds calibration to a total keeps every log-odds difference, so it
# cannot create or remove the error in a gap; it moves the error between cells. This script therefore reads selection
# before any vote-based weighting: cell errors against each source, implied selection odds ratios, a first-order check of
# the formula in the paper; when the CES recalled vote was measured; recalled 2020 vote and party identification against
# the GSS, the ANES and published 2020 figures; how the total leaves the allocation of a level error open; and robustness
# to the voter definition, the pre-election wave and the model.
# Run from the repo root after R/external_benchmarks_2024.R: Rscript R/ces2024_selection.R   (about 10 minutes)
set.seed(507)
source("R/ces2024_setup.R")
suppressPackageStartupMessages(library(parallel))

out_file <- "results/ces2024_selection_output.txt"
rds_file <- "results/ces2024_selection.rds"
B <- 500
n_cores <- min(6, max(1, detectCores() - 1))
md_table <- function(df, digits = 4) {
  df[] <- lapply(df, function(x) if (is.numeric(x)) format(round(x, digits), big.mark = ",") else as.character(x))
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}
ext <- readRDS("results/external_benchmarks_2024.rds")
cell_names <- c("white_degree", "white_no_degree", "degree", "no_degree")

# ---- Benchmarks by cell: two-party Trump share ----
bench_point <- rbind(
  Pew = c(pew_2p[["White, college grad+"]], pew_2p[["White, no college degree"]], pew_trump_2p[["degree"]], pew_trump_2p[["no_degree"]]),
  `Exit poll` = c((1 - 0.07 / 0.97) / 2, 66 / 98, 42 / 97, 56 / 98),
  Catalist = c(catalist_2024[["white_degree"]], catalist_2024[["white_no_degree"]], catalist_2024[["degree"]], catalist_2024[["no_degree"]]),
  `ANES, own weight` = ext$anes_full[c("trump_white_degree", "trump_white_no_degree", "trump_degree", "trump_no_degree"), "estimate"],
  `ANES, raked` = ext$anes_rk2024[c("trump_white_degree", "trump_white_no_degree", "trump_degree", "trump_no_degree"), "estimate"],
  `ANES, validated` = ext$anes_validated[c("trump_white_degree", "trump_white_no_degree", "trump_degree", "trump_no_degree"), "estimate"])
colnames(bench_point) <- cell_names
anes_cols <- c("trump_white_degree", "trump_white_no_degree", "trump_degree", "trump_no_degree")
# One draw of the benchmarks: sampling error where a standard error exists, rounding of the published integers otherwise.
bench_draw <- function() {
  x <- bench_point
  x["Pew", ] <- x["Pew", ] + rnorm(4, 0, c(pew_white_se, pew_se[["degree"]], pew_se[["no_degree"]]))
  x["Exit poll", ] <- c((1 - (0.07 + runif(1, -0.01, 0.01)) / 0.97) / 2,
                        (66 + runif(1, -.5, .5)) / (98 + runif(1, -1, 1)), (42 + runif(1, -.5, .5)) / (97 + runif(1, -1, 1)),
                        (56 + runif(1, -.5, .5)) / (98 + runif(1, -1, 1)))
  x["Catalist", ] <- x["Catalist", ] + runif(4, -0.005, 0.005)
  x["ANES, own weight", ] <- x["ANES, own weight", ] + rnorm(4, 0, ext$anes_full[anes_cols, "se"])
  x["ANES, raked", ] <- x["ANES, raked", ] + rnorm(4, 0, ext$anes_rk2024[anes_cols, "se"])
  x["ANES, validated", ] <- x["ANES, validated", ] + rnorm(4, 0, ext$anes_validated[anes_cols, "se"])
  x
}

cells <- function(d, w) {
  k <- d$domain
  y <- d$trump[k]; wk <- w[k]; nd <- d$no_degree[k] == 1; wh <- d$race5[k] == "White"
  setNames(c(wmean(y[wh & !nd], wk[wh & !nd]), wmean(y[wh & nd], wk[wh & nd]), wmean(y[!nd], wk[!nd]), wmean(y[nd], wk[nd])), cell_names)
}
pi_no_degree <- function(d, w, white = FALSE) {
  k <- d$domain & (!white | d$race5 == "White")
  wmean(d$no_degree[k], w[k])
}
# First-order gap error from the selection odds ratios (paper, Section 2):
# gap error = -log(theta_n / theta_d) * v_n * v_d / (pi_n * v_n + pi_d * v_d)
predicted_gap_error <- function(t_nd, t_d, logratio, pi_nd) {
  v_n <- t_nd * (1 - t_nd); v_d <- t_d * (1 - t_d)
  -logratio * v_n * v_d / (pi_nd * v_n + (1 - pi_nd) * v_d)
}
selection_stats <- function(d, w, bench) {
  x <- cells(d, w)
  out <- list()
  for (src in rownames(bench)) {
    for (g in list(c("white", "white_no_degree", "white_degree"), c("all", "no_degree", "degree"))) {
      lr <- (qlogis(bench[src, g[2]]) - qlogis(x[[g[2]]])) - (qlogis(bench[src, g[3]]) - qlogis(x[[g[3]]]))
      out[[paste0(src, "|", g[1], "|log_ratio")]] <- lr
      out[[paste0(src, "|", g[1], "|theta_no_degree")]] <- exp(qlogis(bench[src, g[2]]) - qlogis(x[[g[2]]]))
      out[[paste0(src, "|", g[1], "|theta_degree")]] <- exp(qlogis(bench[src, g[3]]) - qlogis(x[[g[3]]]))
      out[[paste0(src, "|", g[1], "|gap_error")]] <- (x[[g[2]]] - x[[g[3]]]) - (bench[src, g[2]] - bench[src, g[3]])
    }
  }
  unlist(out)
}

# ---- Adult citizens and the domain: recalled vote and party identification ----
adult_groups <- list("White, degree" = quote(race5 == "White" & no_degree == 0), "White, no degree" = quote(race5 == "White" & no_degree == 1),
                     Degree = quote(no_degree == 0), "No degree" = quote(no_degree == 1), All = quote(rep(TRUE, length(no_degree))))
adult_stats <- function(d, w, y) vapply(names(adult_groups), function(g) {
  i <- eval(adult_groups[[g]], d) & !is.na(d[[y]])
  wmean(d[[y]][i], w[i])
}, 0)
domain_recall <- function(d, w) {
  k <- d$domain & d$race5 == "White"
  out <- numeric()
  for (e in 0:1) for (v in c("Biden", "Trump", "Did not vote")) {
    i <- k & d$no_degree == e
    out[paste0(e, "|", v)] <- wmean(d$vote20[i] == v, w[i])
  }
  out
}

# ---- One pass, then the bootstrap ----
stats_all <- function(d, bench) {
  W <- make_weights(d)
  w_pums <- rake_ipf(d, targets_pums)
  wv <- list(W1 = W$demo, W2 = W$demo_v20, W6r = w_pums)
  c(unlist(lapply(c(W0 = "unweighted", W1 = "demo", W2 = "demo_v20", W3 = "demo_v20_cal", W5 = "ces", W6 = "pums_v20_cal", W7 = "pums_cps"),
                  function(k) cells(d, W[[k]]))),
    W1 = selection_stats(d, W$demo, bench), W0 = selection_stats(d, W$unweighted, bench),
    unlist(lapply(wv, adult_stats, d = d, y = "recall_trump")) %>% setNames(paste0("recall.", names(.))),
    unlist(lapply(wv, adult_stats, d = d, y = "rep_id")) %>% setNames(paste0("pid.", names(.))),
    unlist(lapply(c(W0 = "unweighted", W1 = "demo", W2 = "demo_v20", W3 = "demo_v20_cal", W5 = "ces", W6 = "pums_v20_cal"),
                  function(k) domain_recall(d, W[[k]]))) %>% setNames(paste0("domrec.", names(.))))
}
est <- stats_all(s, bench_point)
boot_seeds <- sample.int(.Machine$integer.max, B)
boot_one <- function(b) {
  set.seed(boot_seeds[b])
  stats_all(s[sample.int(nrow(s), replace = TRUE), ], bench_draw())
}
boot <- do.call(rbind, mclapply(seq_len(B), boot_one, mc.cores = n_cores))
stopifnot(nrow(boot) == B, ncol(boot) == length(est))
colnames(boot) <- names(est)
se <- apply(boot, 2, sd); lo <- apply(boot, 2, quantile, 0.025); hi <- apply(boot, 2, quantile, 0.975)

# ---- Tables ----
W <- make_weights(s)
sel_tab <- function(w_lab) bind_rows(lapply(rownames(bench_point), function(src) bind_rows(lapply(c("white", "all"), function(g) {
  nm <- function(x) paste0(w_lab, ".", src, "|", g, "|", x)
  w <- if (w_lab == "W1") W$demo else W$unweighted
  x <- cells(s, w)
  a <- if (g == "white") c("white_no_degree", "white_degree") else c("no_degree", "degree")
  data.frame(weighting = w_lab, source = src, group = g,
             error_no_degree = x[[a[1]]] - bench_point[src, a[1]], error_degree = x[[a[2]]] - bench_point[src, a[2]],
             theta_no_degree = est[[nm("theta_no_degree")]], theta_degree = est[[nm("theta_degree")]],
             log_ratio = est[[nm("log_ratio")]], log_ratio_lo = lo[[nm("log_ratio")]], log_ratio_hi = hi[[nm("log_ratio")]],
             gap_error = est[[nm("gap_error")]], gap_error_lo = lo[[nm("gap_error")]], gap_error_hi = hi[[nm("gap_error")]],
             predicted_gap_error = predicted_gap_error(x[[a[1]]], x[[a[2]]], est[[nm("log_ratio")]], pi_no_degree(s, w, g == "white")))
}))))
selection <- bind_rows(sel_tab("W1"), sel_tab("W0"))

cell_tab <- do.call(rbind, lapply(c("W0", "W1", "W2", "W3", "W5", "W6", "W7"), function(w)
  data.frame(weighting = w, t(setNames(vapply(cell_names, function(g) est[[paste0(w, ".", g)]], 0), cell_names)))))
errors <- do.call(rbind, lapply(rownames(bench_point), function(src) do.call(rbind, lapply(c("W0", "W1", "W3", "W5", "W7"), function(w)
  data.frame(source = src, weighting = w, white_degree = est[[paste0(w, ".white_degree")]] - bench_point[src, "white_degree"],
             white_no_degree = est[[paste0(w, ".white_no_degree")]] - bench_point[src, "white_no_degree"])))))

# Common-odds calibration: the log-odds gap is kept exactly (W2 to W3, in any subgroup; W6 raking to W7, within education x race cells)
log_gap <- function(w, white) {
  k <- s$domain & (!white | s$race5 == "White")
  nd <- s$no_degree == 1
  qlogis(wmean(s$trump[k & nd], w[k & nd])) - qlogis(wmean(s$trump[k & !nd], w[k & !nd]))
}
w_pums <- rake_ipf(s, targets_pums)
invariance <- data.frame(step = c("W2 to W3, all voters", "W2 to W3, White voters", "PUMS raking to W6, White voters", "PUMS raking to W7, White voters", "W7 to W8, White voters (for contrast)"),
                         before = c(log_gap(W$demo_v20, FALSE), log_gap(W$demo_v20, TRUE), log_gap(w_pums, TRUE), log_gap(w_pums, TRUE), log_gap(W$pums_cps, TRUE)),
                         after = c(log_gap(W$demo_v20_cal, FALSE), log_gap(W$demo_v20_cal, TRUE), log_gap(W$pums_v20_cal, TRUE), log_gap(W$pums_cps, TRUE), log_gap(W$pums_cps_v20, TRUE))) %>%
  mutate(difference = after - before)
stopifnot(abs(invariance$difference[1:4]) < 1e-6)

# When the CES recalled vote was measured: page timing is zero for those not shown the item in the 2024 pre-wave
all_ces <- read_csv(file.path(raw_dir, "CCES24_Common_OUTPUT_vv_topost_final.csv"),
                    col_select = c(tookpost, TS_g2024, presvote20post, page_presvote20post_timing, vvweight, commonweight, commonpostweight,
                                   vvweight_post, CC24_364a, CC24_364b, CC24_410, educ, race, hispanic, starttime_post),
                    show_col_types = FALSE, progress = FALSE)
timing <- data.frame(group = c("All 60,000", "Never took the post wave", "Adult-citizen raking sample", "Analysis domain"),
                     n = c(nrow(all_ces), sum(all_ces$tookpost != 2), nrow(s), sum(s$domain)),
                     share_with_recall = c(mean(!is.na(all_ces$presvote20post)), mean(!is.na(all_ces$presvote20post[all_ces$tookpost != 2])), 1, 1),
                     share_timing_zero = c(mean(all_ces$page_presvote20post_timing == 0, na.rm = TRUE),
                                           mean(all_ces$page_presvote20post_timing[all_ces$tookpost != 2] == 0, na.rm = TRUE),
                                           mean(s$page_presvote20post_timing == 0, na.rm = TRUE),
                                           mean(s$page_presvote20post_timing[s$domain] == 0, na.rm = TRUE)))

# Recalled 2020 vote and party identification, adult citizens: CES against the other sources
adult_row <- function(lab, stat) data.frame(source = lab, group = names(adult_groups),
                                            estimate = vapply(names(adult_groups), function(g) est[[paste0(stat, ".", g)]], 0),
                                            se = vapply(names(adult_groups), function(g) se[[paste0(stat, ".", g)]], 0), row.names = NULL)
from_ext <- function(m, ver, lab) ext$adult_tab %>% filter(source == if (grepl("GSS", lab)) "gss" else "anes", measure == m, version == ver) %>%
  transmute(source = lab, group, estimate, se)
recall_tab <- bind_rows(adult_row("CES W1", "recall.W1"), adult_row("CES W2", "recall.W2"), adult_row("CES PUMS raking", "recall.W6r"),
                        from_ext("recall_trump", "own weight", "ANES, own weight"), from_ext("recall_trump", "raked to certified 2020", "ANES, raked"),
                        from_ext("recall_trump", "own weight", "GSS, own weight"), from_ext("recall_trump", "raked to certified 2020", "GSS, raked"),
                        transmute(ext$panel_all, source = "ANES panel, 2020 report", group, estimate = report_2020, se = report_se),
                        transmute(ext$panel_all, source = "ANES panel, 2024 recall", group, estimate = recall_2024, se = recall_se),
                        data.frame(source = rep(c("Pew 2020 voters", "Exit poll 2020 voters", "Catalist 2020 voters"), each = 2),
                                   group = rep(c("White, degree", "White, no degree"), 3),
                                   estimate = unlist(published_2020[c("pew", "exit", "catalist")]), se = NA, row.names = NULL))
pid_tab <- bind_rows(adult_row("CES W1", "pid.W1"), adult_row("CES W2", "pid.W2"), adult_row("CES PUMS raking", "pid.W6r"),
                     from_ext("rep_id", "own weight", "ANES, own weight"), from_ext("rep_id", "own weight", "GSS, own weight"))
white_gap_of <- function(tab) tab %>% filter(group %in% c("White, degree", "White, no degree")) %>% group_by(source) %>%
  summarise(white_degree = estimate[group == "White, degree"], white_no_degree = estimate[group == "White, no degree"], .groups = "drop") %>%
  mutate(white_gap = white_no_degree - white_degree)

# Recalled vote of the domain's White voters before and after calibration, against the ANES
domain_recall_tab <- do.call(rbind, lapply(c("W0", "W1", "W2", "W3", "W6", "W5"), function(w) data.frame(
  weighting = w, degree_biden = est[[paste0("domrec.", w, ".0|Biden")]], degree_trump = est[[paste0("domrec.", w, ".0|Trump")]],
  degree_trump_se = se[[paste0("domrec.", w, ".0|Trump")]],
  no_degree_biden = est[[paste0("domrec.", w, ".1|Biden")]], no_degree_trump = est[[paste0("domrec.", w, ".1|Trump")]],
  no_degree_trump_se = se[[paste0("domrec.", w, ".1|Trump")]])))
anes_recall <- function(tr, lab) {
  a <- tr[tr$group %in% c("White, degree", "White, no degree") & tr$vote20 %in% c("Biden", "Trump"), ]
  g <- function(gr, v, col) a[[col]][a$group == gr & a$vote20 == v]
  data.frame(weighting = lab, degree_biden = g("White, degree", "Biden", "share"), degree_trump = g("White, degree", "Trump", "share"),
             degree_trump_se = g("White, degree", "Trump", "share_se"), no_degree_biden = g("White, no degree", "Biden", "share"),
             no_degree_trump = g("White, no degree", "Trump", "share"), no_degree_trump_se = g("White, no degree", "Trump", "share_se"))
}
domain_recall_tab <- rbind(domain_recall_tab, anes_recall(ext$anes_transitions, "ANES, own weight"), anes_recall(ext$anes_transitions_rk2024, "ANES, raked"))

# Allocation of a level error: the same bound for the CES (W2) as for the ANES
ces_allocation <- {
  k <- s$domain; x <- cells(s, W$demo_v20); nd <- pi_no_degree(s, W$demo_v20)
  err <- (1 - cert_harris) - (nd * x[["no_degree"]] + (1 - nd) * x[["degree"]])
  lor <- uniroot(function(l) nd * plogis(qlogis(x[["no_degree"]]) + l) + (1 - nd) * plogis(qlogis(x[["degree"]]) + l) - (1 - cert_harris), c(-3, 3), tol = 1e-10)$root
  c(level_error = err, gap_as_is = x[["no_degree"]] - x[["degree"]], gap_all_in_graduates = x[["no_degree"]] - x[["degree"]] - err / (1 - nd),
    gap_all_in_non_graduates = x[["no_degree"]] - x[["degree"]] + err / nd, gap_common_odds = plogis(qlogis(x[["no_degree"]]) + lor) - plogis(qlogis(x[["degree"]]) + lor))
}

# ---- Robustness ----
gap_of <- function(i, w, y = s$trump) {
  nd <- s$no_degree == 1; wh <- s$race5 == "White"
  f <- function(j) sum((w * y)[j]) / sum(w[j])
  c(gap = f(i & nd) - f(i & !nd), gap_white = f(i & nd & wh) - f(i & !nd & wh), white_degree = f(i & !nd & wh), white_no_degree = f(i & nd & wh), n = sum(i))
}
s$self_reported <- s$CC24_401 %in% 5 & s$two_party
voter_groups <- list(validated = s$domain, self_reported = s$self_reported, self_reported_not_validated = s$self_reported & !s$validated_voter)
voter_row <- function(w, lab) as.data.frame(t(sapply(voter_groups, function(i) gap_of(i, w)))) %>%
  mutate(voters = names(voter_groups), weighting = lab, .before = 1)
voter_def <- bind_rows(voter_row(W$demo, "W1"), voter_row(W$demo_v20, "W2"), voter_row(s$commonpostweight, "commonpostweight"))
validation_rate <- data.frame(group = c("White, degree", "White, no degree"),
                              share_validated = c(wmean(s$validated_voter[s$self_reported & s$race5 == "White" & s$no_degree == 0], W$demo[s$self_reported & s$race5 == "White" & s$no_degree == 0]),
                                                  wmean(s$validated_voter[s$self_reported & s$race5 == "White" & s$no_degree == 1], W$demo[s$self_reported & s$race5 == "White" & s$no_degree == 1])))

# Pre-election preference (CC24_364a early voters, else CC24_364b; 1 Harris, 2 Trump) against the post-election report
pp <- all_ces %>% mutate(no_degree = as.integer(educ <= 4), white = race == 1 & !(hispanic %in% 1),
                         pre = case_when(CC24_364a %in% 1:2 ~ as.numeric(CC24_364a == 2), CC24_364b %in% 1:2 ~ as.numeric(CC24_364b == 2), TRUE ~ NA_real_),
                         post = ifelse(CC24_410 %in% 1:2, as.numeric(CC24_410 == 2), NA), vv = TS_g2024 %in% 1:6, took = tookpost == 2)
pp_gap <- function(y, w, i) {
  i <- i & !is.na(y) & !is.na(w)
  f <- function(j) sum((w * y)[i & j]) / sum(w[i & j])
  c(gap = f(pp$no_degree == 1) - f(pp$no_degree == 0), gap_white = f(pp$no_degree == 1 & pp$white) - f(pp$no_degree == 0 & pp$white),
    white_degree = f(pp$no_degree == 0 & pp$white), white_no_degree = f(pp$no_degree == 1 & pp$white), n = sum(i))
}
prepost <- as.data.frame(rbind(`pre-election preference, all validated voters (vvweight)` = pp_gap(pp$pre, pp$vvweight, pp$vv),
                               `pre-election preference, post-wave completers (vvweight_post)` = pp_gap(pp$pre, pp$vvweight_post, pp$vv & pp$took),
                               `post-election report, post-wave completers (vvweight_post)` = pp_gap(pp$post, pp$vvweight_post, pp$vv & pp$took))) %>%
  mutate(sample = rownames(.), .before = 1)

# The average predictive comparison under richer models
dm <- s[s$domain & !is.na(s$urban), ]
idx <- s$domain & !is.na(s$urban)
apc_of <- function(f, w) {
  dm$.w <- w / mean(w)
  fit <- suppressWarnings(glm(f, data = dm, weights = .w, family = quasibinomial()))
  d1 <- d0 <- dm; d1$no_degree <- 1; d0$no_degree <- 0
  wmean(predict(fit, d1, type = "response") - predict(fit, d0, type = "response"), dm$.w)
}
apc_specs <- list(primary = trump ~ no_degree * race5 + splines::ns(age, 4) + female + urban,
                  `education interacted with all` = trump ~ no_degree * (race5 + splines::ns(age, 4) + female + urban),
                  `primary + state` = trump ~ no_degree * race5 + splines::ns(age, 4) + female + urban + state,
                  `rich: education x (race + sex), race x sex, race x age, state` = trump ~ no_degree * (race5 + female) + race5 * female + splines::ns(age, 4) * race5 + urban + state)
apc_tab <- as.data.frame(sapply(apc_specs, function(f) c(W3 = apc_of(f, W$demo_v20_cal[idx]), W5 = apc_of(f, s$vvweight_post[idx]), W7 = apc_of(f, W$pums_cps[idx]),
                                                         W8 = apc_of(f, W$pums_cps_v20[idx]), W10 = apc_of(f, W$adult_gss[idx])))) %>% mutate(weighting = rownames(.), .before = 1)

# ---- Write ----
out <- c("# Selection before calibration: CES 2024", "",
         sprintf("- Bootstrap: B = %d, %d cores; benchmark draws: normal for Pew and the ANES, rounding only for the exit poll and Catalist", B, n_cores), "",
         "## Two-party Trump share by cell", "", md_table(cell_tab), "", "Benchmarks:", "",
         md_table(data.frame(source = rownames(bench_point), bench_point, row.names = NULL)), "",
         "## CES minus each source, White voters", "", md_table(errors), "",
         "## Selection odds ratios for a Trump vote (source odds over CES odds; above 1: Trump voters under-represented)", "",
         "log_ratio = log(theta_no_degree / theta_degree), with a 95% bootstrap interval; gap_error = CES gap minus source gap; predicted_gap_error from the first-order formula", "",
         md_table(selection), "",
         "## Common-odds calibration keeps the log-odds gap", "", md_table(invariance, 6), "",
         "## When presvote20post was measured", "", md_table(timing), "",
         "## Recalled 2020 vote of adult citizens: Trump's share of those recalling Biden or Trump", "", md_table(recall_tab), "",
         "White non-degree minus degree:", "", md_table(white_gap_of(recall_tab)), "",
         "## Party identification of adult citizens: Republicans' share of partisans, leaners included", "", md_table(pid_tab), "",
         "White non-degree minus degree:", "", md_table(white_gap_of(pid_tab)), "",
         "## Recalled 2020 vote of White voters in the domain, before and after calibration", "", md_table(domain_recall_tab), "",
         "## The gap under different allocations of the level error", "",
         md_table(data.frame(quantity = names(ces_allocation), ces_w2 = ces_allocation, anes_own_weight = ext$anes_allocation[names(ces_allocation)], row.names = NULL)), "",
         "## Robustness: voter definition", "", md_table(voter_def), "", md_table(validation_rate), "",
         "## Robustness: pre-election preference against post-election report, official weights", "", md_table(prepost), "",
         "## Robustness: average predictive comparison under richer models", "", md_table(apc_tab), "")
writeLines(out, out_file)
saveRDS(list(est = est, se = se, lo = lo, hi = hi, bench_point = bench_point, selection = selection, cell_tab = cell_tab, errors = errors,
             invariance = invariance, timing = timing, recall_tab = recall_tab, pid_tab = pid_tab, domain_recall_tab = domain_recall_tab,
             ces_allocation = ces_allocation, voter_def = voter_def, validation_rate = validation_rate, prepost = prepost, apc_tab = apc_tab), rds_file)
cat(out, sep = "\n")
