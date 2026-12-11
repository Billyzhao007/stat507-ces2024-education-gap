# Writes the tables of paper/main.tex to paper/tables/ from the saved results, so that no table is typed by hand.
# Run from the repo root after all the analysis scripts: Rscript R/paper_tables.R   (a few seconds; no random numbers)
suppressPackageStartupMessages(library(dplyr))

m <- readRDS("results/ces2024_main_results.rds")
sel <- readRDS("results/ces2024_selection.rds")
att <- readRDS("results/ces2024_weight_attribution.rds")
cty <- readRDS("results/ces2024_county_truth.rds")
myr <- readRDS("results/ces_multiyear.rds")
ext <- readRDS("results/external_benchmarks_2024.rds")
course <- readRDS("results/ces2024_course_analysis.rds")
out_dir <- "paper/tables"
dir.create(out_dir, showWarnings = FALSE)

num <- function(x, d = 1) {
  r <- round(x, d)
  s <- formatC(abs(r), format = "f", digits = d, big.mark = "{,}")
  ifelse(is.na(x), "--", ifelse(r < 0, paste0("$-$", s), s))
}
pct <- function(x, d = 1) num(100 * x, d)
se_par <- function(x, d = 1) ifelse(is.na(x), "", paste0(" (", pct(x, d), ")"))
ci <- function(est, lo, hi, d = 1) paste0(pct(est, d), " (", pct(lo, d), ", ", pct(hi, d), ")")
row_tex <- function(...) paste0(paste(..., sep = " & "), " \\\\")
write_tab <- function(name, lines) writeLines(lines, file.path(out_dir, paste0(name, ".tex")))
stat_ci <- function(stat, k) ci(m$est[stat, k], m$boot_lo[stat, k], m$boot_hi[stat, k])

# ---- Independent estimates ----
b <- m$other_bench
gss <- with(ext$gss_intent, setNames(estimate, group))
gss_se <- with(ext$gss_intent, setNames(se, group))
exit_white <- c(no_degree = 66 / 98, degree = (1 - 0.07 / 0.97) / 2)
bench_rows <- list(
  list("Pew validated voters", m$pew_trump_2p[["no_degree"]], m$pew_trump_2p[["degree"]], m$pew_gap, m$pew_gap_se,
       sel$bench_point["Pew", "white_no_degree"], sel$bench_point["Pew", "white_degree"], m$pew_race_gap[["White"]], m$pew_white_gap_se),
  list("Edison/NEP exit poll", b$trump_no_degree[2], b$trump_degree[2], b$gap[2], NA, exit_white[["no_degree"]], exit_white[["degree"]], m$exit_white_gap, NA),
  list("AP VoteCast", b$trump_no_degree[3], b$trump_degree[3], b$gap[3], NA, NA, NA, NA, NA),
  list("Catalist voter-file model", b$trump_no_degree[6], b$trump_degree[6], b$gap[6], NA,
       sel$bench_point["Catalist", "white_no_degree"], sel$bench_point["Catalist", "white_degree"], b$gap_white[6], NA),
  list("ANES 2024", b$trump_no_degree[4], b$trump_degree[4], b$gap[4], b$gap_se[4],
       sel$bench_point["ANES, own weight", "white_no_degree"], sel$bench_point["ANES, own weight", "white_degree"], b$gap_white[4], b$gap_white_se[4]),
  list("ANES 2024, raked to certified votes", b$trump_no_degree[5], b$trump_degree[5], b$gap[5], b$gap_se[5],
       sel$bench_point["ANES, raked", "white_no_degree"], sel$bench_point["ANES, raked", "white_degree"], b$gap_white[5], b$gap_white_se[5]),
  list("ANES 2024, validated voters", ext$anes_validated["trump_no_degree", "estimate"], ext$anes_validated["trump_degree", "estimate"], ext$anes_validated["gap_raw", "estimate"], ext$anes_validated["gap_raw", "se"],
       ext$anes_validated["trump_white_no_degree", "estimate"], ext$anes_validated["trump_white_degree", "estimate"], ext$anes_validated["gap_white", "estimate"], ext$anes_validated["gap_white", "se"]),
  list("GSS 2024 vote intention", gss[["No degree"]], gss[["Degree"]], gss[["No degree"]] - gss[["Degree"]], sqrt(gss_se[["No degree"]]^2 + gss_se[["Degree"]]^2),
       gss[["White, no degree"]], gss[["White, degree"]], gss[["White, no degree"]] - gss[["White, degree"]], sqrt(gss_se[["White, no degree"]]^2 + gss_se[["White, degree"]]^2)))
write_tab("bench", vapply(bench_rows, function(r)
  row_tex(r[[1]], pct(r[[2]]), pct(r[[3]]), paste0(pct(r[[4]]), se_par(r[[5]])), pct(r[[6]]), pct(r[[7]]), paste0(pct(r[[8]]), se_par(r[[9]]))), ""))

# ---- Main results, W0 to W9 ----
main_labels <- c(unweighted = "W0 Unweighted", demo = "W1 ACS demographics + state", demo_v20 = "W2 W1 + recalled 2020 vote",
                 demo_v20_cal = "W3 W2 + certified split", demo_v20_pew = "W4 W2 + certified split + Pew", ces = "W5 CES \\texttt{vvweight\\_post}",
                 pums_v20_cal = "W6 PUMS joint + 2020 vote + certified split", pums_cps = "W7 W6 raking + CPS voters + certified split",
                 pums_cps_v20 = "W8 W7 + ANES education $\\times$ 2020 vote", pums_cps_v20w = "W9 W7 + ANES education $\\times$ White $\\times$ 2020 vote")
harris <- function(k) { x <- m$est["topline_harris", k]; if (abs(x - m$cert_harris) < 1e-6) pct(x, 2) else pct(x) }
main_lines <- vapply(names(main_labels), function(k) {
  gap <- if (k == "demo_v20_pew") paste0(pct(m$est["gap_raw", k]), " (by construction)") else stat_ci("gap_raw", k)
  row_tex(main_labels[[k]], harris(k), gap, stat_ci("gap_white", k), stat_ci("apc", k))
}, "")
main_lines <- c(main_lines, "\\midrule",
                row_tex("CES \\texttt{commonpostweight}", pct(m$est_commonpost[["topline_harris"]]), pct(m$est_commonpost[["gap_raw"]]), pct(m$est_commonpost[["gap_white"]]), pct(m$est_commonpost[["apc"]])),
                row_tex("Other sources (Table~\\ref{tab:bench}, excluding the GSS)", pct(m$cert_harris, 2),
                        paste0(pct(min(b$gap)), " to ", pct(max(b$gap))), paste0(pct(min(b$gap_white, na.rm = TRUE)), " to ", pct(max(b$gap_white, na.rm = TRUE))), "--"))
write_tab("main", main_lines)

# ---- Selection before calibration, White voters ----
src_order <- c("Pew", "Exit poll", "Catalist", "ANES, raked", "ANES, own weight", "ANES, validated")
w1 <- sel$selection %>% filter(weighting == "W1", group == "white")
cell_lines <- vapply(src_order, function(src) {
  r <- w1[w1$source == src, ]; e3 <- sel$errors[sel$errors$source == src & sel$errors$weighting == "W3", ]
  row_tex(src, pct(sel$bench_point[src, "white_no_degree"]), pct(sel$bench_point[src, "white_degree"]),
          pct(r$error_no_degree), pct(r$error_degree), pct(e3$white_no_degree), pct(e3$white_degree),
          num(r$theta_no_degree, 2), num(r$theta_degree, 2),
          paste0(num(r$log_ratio, 2), " (", num(r$log_ratio_lo, 2), ", ", num(r$log_ratio_hi, 2), ")"),
          pct(r$gap_error), pct(r$predicted_gap_error))
}, "")
write_tab("cells", cell_lines)

# ---- Recalled 2020 vote and party identification of adult citizens ----
wide <- function(tab, src) {
  x <- tab[tab$source == src, ]
  g <- function(gr, col) x[[col]][x$group == gr]
  c(deg = g("White, degree", "estimate"), nd = g("White, no degree", "estimate"), deg_se = g("White, degree", "se"), nd_se = g("White, no degree", "se"))
}
recall_order <- list(c("CES W1 (no vote information)", "CES W1"), c("CES W2 (national 2020 vote)", "CES W2"), c("CES PUMS raking (national 2020 vote)", "CES PUMS raking"),
                     c("ANES, own weight", "ANES, own weight"), c("ANES, raked", "ANES, raked"), c("ANES panel, 2020 report", "ANES panel, 2020 report"), c("ANES panel, 2024 recall", "ANES panel, 2024 recall"),
                     c("GSS, own weight", "GSS, own weight"), c("GSS, raked", "GSS, raked"),
                     c("Pew, 2020 voters", "Pew 2020 voters"), c("Exit poll, 2020 voters", "Exit poll 2020 voters"), c("Catalist, 2020 voters", "Catalist 2020 voters"))
recall_lines <- vapply(recall_order, function(o) {
  r <- wide(sel$recall_tab, o[2]); has_pid <- o[2] %in% sel$pid_tab$source
  p <- if (has_pid) wide(sel$pid_tab, o[2]) else c(deg = NA, nd = NA, deg_se = NA, nd_se = NA)
  row_tex(o[1], paste0(pct(r[["deg"]]), se_par(r[["deg_se"]])), paste0(pct(r[["nd"]]), se_par(r[["nd_se"]])), pct(r[["nd"]] - r[["deg"]]),
          paste0(pct(p[["deg"]]), se_par(p[["deg_se"]])), paste0(pct(p[["nd"]]), se_par(p[["nd_se"]])), pct(p[["nd"]] - p[["deg"]]))
}, "")
# the W1 row split by how the 2020 vote was measured (R/ces2024_course_analysis.R); point estimates only
by_mode <- course$recall_mode[course$recall_mode$weighting == "Raked: ACS demographics + state", ]
stopifnot(abs(by_mode$trump_degree[by_mode$measured == "All"] - wide(sel$recall_tab, "CES W1")[["deg"]]) < 1e-8)
mode_lines <- vapply(list(c("\\quad panel profile, soon after the 2020 election", "Profile (soon after the 2020 election)"),
                          c("\\quad asked in 2024", "Asked in 2024")), function(o) {
  r <- by_mode[by_mode$measured == o[2], ]
  row_tex(o[1], pct(r$trump_degree), pct(r$trump_no_degree), pct(r$gap), "--", "--", "--")
}, "")
write_tab("recall", c(recall_lines[1], mode_lines, recall_lines[-1]))

# ---- The CES under each source's 2020 comparison ----
br <- att$bridge
target_rows <- list(c("W7 No outside target", "pums_cps", NA), c("W13 Catalist, White voters", "adult_catalist20", "Catalist"), c("W14 Exit poll, White voters", "adult_exit20", "Exit poll"),
                    c("W12 Pew, White voters", "adult_pew20", "Pew"), c("W10 GSS, all four groups", "adult_gss", "GSS"), c("W11 ANES, all four groups", "adult_anes", "ANES"),
                    c("W8 ANES, 2024 voters, education", "pums_cps_v20", "ANESv"), c("W9 ANES, 2024 voters, education $\\times$ White", "pums_cps_v20w", "ANESv"))
anes_rk <- ext$anes_rk2024
target_lines <- vapply(target_rows, function(o) {
  k <- o[2]; own <- o[3]
  if (is.na(own)) { t20 <- NA; g <- NA; w <- NA }
  else if (own == "ANESv") { t20 <- NA; g <- anes_rk["gap_raw", "estimate"]; w <- anes_rk["gap_white", "estimate"] }
  else { r <- br[br$source == own, ]; t20 <- r$source_white_gap_2020; g <- r$source_gap_2024; w <- r$source_white_gap_2024 }
  row_tex(o[1], pct(t20), stat_ci("gap_raw", k), pct(g), stat_ci("gap_white", k), pct(w), stat_ci("apc", k), pct(cty$est["gradient", k]))
}, "")
write_tab("targets", target_lines)

# ---- County comparison ----
county_rows <- list(c("W0 Unweighted", "unweighted"), c("W3 W2 + certified split", "demo_v20_cal"), c("W5 CES \\texttt{vvweight\\_post}", "ces"), c("W6 PUMS joint + certified split", "pums_v20_cal"),
                    c("W7 W6 raking + CPS voters + certified split", "pums_cps"), c("W7s W7 with certified state votes", "w7_state"), c("W2s W2 with certified state votes", "w2_state"),
                    c("W12 Pew 2020, White voters", "adult_pew20"), c("W10 GSS, all four groups", "adult_gss"), c("W11 ANES, all four groups", "adult_anes"),
                    c("W8 W7 + ANES education $\\times$ 2020 vote", "pums_cps_v20"), c("W8s W8 with certified state votes", "w8_state"), c("W7g W7 with gap set to the ANES's, no recall", "w7_anes_gap"))
county_lines <- vapply(county_rows, function(o) {
  k <- o[2]
  row_tex(o[1], pct(cty$est["gap_raw", k]), pct(cty$est["gradient", k]), pct(cty$est["gradient", k] - cty$truth_stats[["gradient"]]), pct(cty$boot_se["gradient", k]),
          num(cty$est["fe_slope", k], 3), num(cty$est["fe_slope", k] - cty$truth_slopes[["fe_slope"]], 3), num(cty$boot_se["fe_slope", k], 3))
}, "")
write_tab("county", county_lines)

# ---- Recalled 2020 vote against certified 2020 county returns ----
rec <- cty$recall_est
recall_county_rows <- rownames(rec)
recall_county_lines <- vapply(seq_along(recall_county_rows), function(i) {
  nm <- recall_county_rows[i]
  truth <- if (nm == "gradient") cty$truth_2020$trump_2p[1] - cty$truth_2020$trump_2p[5] else cty$truth_2020$trump_2p[i]
  lab <- if (nm == "gradient") "Least minus most educated" else c("Least educated fifth", "Second", "Third", "Fourth", "Most educated fifth")[i]
  row_tex(lab, pct(truth), pct(rec[nm, "unweighted"] - truth), pct(rec[nm, "W1"] - truth), pct(rec[nm, "W2"] - truth), pct(rec[nm, "PUMS_raking"] - truth), pct(rec[nm, "commonpostweight"] - truth))
}, "")
write_tab("recall_county", recall_county_lines)

# ---- Other elections ----
yr <- myr$ces
bn <- myr$bench
my_row <- function(y) {
  o <- yr[yr$year == y & yr$weight == "official", ]; u <- yr[yr$year == y & yr$weight == "unweighted", ]
  p <- bn[bn$source == "Pew" & bn$year == y, ]; ca <- bn[bn$source == "Catalist" & bn$year == y, ]
  pv <- function(v) if (nrow(p)) pct(p[[v]]) else "--"
  row_tex(y, paste0(pct(o$gap), " (", pct(o$gap_se), ")"), pct(u$gap), pv("gap"), pct(ca$gap), paste0(pct(o$gap_white), " (", pct(o$gap_white_se), ")"), pct(u$gap_white), pv("gap_white"), pct(ca$gap_white))
}
chg <- function(tab, v) tab[[v]][tab$year == 2024] - tab[[v]][tab$year == 2020]
o <- yr[yr$weight == "official", ]; u <- yr[yr$weight == "unweighted", ]; p <- bn[bn$source == "Pew", ]; ca <- bn[bn$source == "Catalist", ]
se_chg <- function(v) sqrt(o[[v]][o$year == 2024]^2 + o[[v]][o$year == 2020]^2)
write_tab("multiyear", c(vapply(c(2012, 2016, 2020, 2024), my_row, ""), "\\midrule",
                         row_tex("2024 minus 2020", paste0(pct(chg(o, "gap")), " (", pct(se_chg("gap_se")), ")"), pct(chg(u, "gap")), pct(chg(p, "gap")), pct(chg(ca, "gap")),
                                 paste0(pct(chg(o, "gap_white")), " (", pct(se_chg("gap_white_se")), ")"), pct(chg(u, "gap_white")), pct(chg(p, "gap_white")), pct(chg(ca, "gap_white")))))

# ---- Attribution ----
one <- att$one_at_a_time
one_v <- function(lab) one[one$margin_taken_from_ces == lab, ]
singles <- c("age group", "sex", "education (6 levels)", "race/ethnicity", "state", "area type", "born-again")
s_rows <- one[one$margin_taken_from_ces %in% singles, ]
joint <- att$jointly
attr_row <- function(lab, r) row_tex(lab, pct(r$gap), pct(r$gap_white))
write_tab("attr", c(attr_row("None (W3)", one_v("(none: own calibrated weights)")),
                    row_tex("Age; sex; education; race; state; area type; born-again (each alone)", paste0(pct(min(s_rows$gap)), " to ", pct(max(s_rows$gap))), paste0(pct(min(s_rows$gap_white)), " to ", pct(max(s_rows$gap_white)))),
                    attr_row("Recalled 2020 vote", one_v("recalled 2020 vote")), attr_row("Education $\\times$ race", one_v("education x race")),
                    attr_row("Education $\\times$ recalled 2020 vote", one_v("education x recalled 2020 vote")),
                    attr_row("All single margins", joint[joint$margins_taken_from_ces == "all single margins", ]),
                    attr_row("All single margins, education $\\times$ race and education $\\times$ 2020 vote", joint[joint$margins_taken_from_ces == "all single margins + education x race + education x 2020 vote", ]),
                    attr_row("Official weights (W5)", one_v("(CES weights themselves)"))))

# ---- Recalled vote, CES against the ANES, with the decomposition ----
sh <- m$v20_share_tab; tr <- m$v20_trump_tab
dec_rows <- list(c("White, degree", "Biden"), c("White, degree", "Trump"), c("White, degree", "Other"), c("White, degree", "Did not vote"),
                 c("White, no degree", "Biden"), c("White, no degree", "Trump"), c("White, no degree", "Other"), c("White, no degree", "Did not vote"))
dec_lines <- vapply(dec_rows, function(o) {
  s <- sh[sh$group == o[1] & sh$vote20 == o[2], ]; t <- tr[tr$group == o[1] & tr$vote20 == o[2], ]
  row_tex(if (o[2] == "Biden") o[1] else "", if (o[2] == "Other") "Other" else o[2], paste0(pct(s$anes), se_par(s$anes_se)), pct(s$pums_v20_cal), pct(s$ces),
          paste0(pct(t$anes), se_par(t$anes_se)), pct(t$pums_v20_cal), pct(t$ces))
}, "")
dc <- m$decomp
dec_part <- function(g, k) dc[dc$group == g & dc$weighting == k, ]
dec_low <- vapply(c("White, degree", "White, no degree"), function(g) {
  a <- dec_part(g, "pums_v20_cal"); b5 <- dec_part(g, "ces")
  row_tex(g, "", paste0(pct(a$difference), se_par(a$difference_se)), pct(a$composition), pct(a$within_vote20), paste0(pct(b5$difference), se_par(b5$difference_se)), pct(b5$composition), pct(b5$within_vote20))
}, "")
write_tab("decomp_upper", dec_lines)
write_tab("decomp_lower", dec_low)

# ---- Other comparisons ----
oth_labels <- c(gap_men_women = "Men minus women", gap_age50 = "Ages 50+ minus 18--49", gap_white_black = "White minus Black", gap_white_hispanic = "White minus Hispanic",
                gap_white_asian = "White minus Asian", gap_rural_city = "Rural minus urban")
oth_cols <- c("unweighted", "demo_v20_cal", "ces", "pums_cps", "pums_cps_v20", "adult_pew20", "adult_gss")
oth_lines <- vapply(names(oth_labels), function(k) do.call(row_tex, c(list(oth_labels[[k]], pct(m$pew_other[[k]])), as.list(pct(m$est[k, oth_cols])))), "")
mae <- colMeans(abs(m$est[names(oth_labels), oth_cols] - m$pew_other[names(oth_labels)]))
write_tab("other", c(oth_lines, "\\midrule", do.call(row_tex, c(list("Mean absolute difference from Pew", ""), as.list(pct(mae))))))

# ---- Model specifications and sample flow ----
spec_names <- c("Age linear", "Age in 4 groups", "Age spline", "Age in 4 groups, education $\\times$ race", "Age spline, education $\\times$ race (primary)")
sp <- m$spec_tab
write_tab("spec", vapply(seq_len(nrow(sp)), function(i) row_tex(spec_names[i], sp$parameters[i], pct(sp$apc[i]), num(sp$aic_unweighted[i], 0), num(sp$cv_log_score[i], 4), paste0(pct(sp$binned_outside_age[i]), "\\%")), ""))
flow_labels <- c("CES 2024 Common Content respondents", "Completed the post-election wave", "Citizen, man or woman, answered recalled 2020 vote (adult-citizen sample)",
                 "Validated 2024 general-election voter", "Answered the presidential vote question", "Reported a Harris or Trump vote (domain)", "Area type is city, suburb, town or rural (model sample)")
write_tab("flow", vapply(seq_along(flow_labels), function(i) row_tex(flow_labels[i], num(m$flow$n[i], 0)), ""))
cat("tables written to", out_dir, "\n")
