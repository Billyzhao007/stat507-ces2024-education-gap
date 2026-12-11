# Which features of the official CES weights compress the education gap? Starting from transparent weights (ACS
# raking + recalled 2020 vote, calibrated to the certified two-party result), re-rake the analysis domain to the
# CES-weighted distribution of one variable at a time, holding the certified split fixed, and record the gap.
# Then: how the gap moves as recalled 2020 vote within education x White groups goes from W7 to the ANES (W9), and
# whether a source's 2020 comparison, imposed on the CES, predicts that source's own 2024 comparison (the bridge).
# Run from the repo root after R/ces2024_main_analysis.R: Rscript R/ces2024_weight_attribution.R   (under a minute)
set.seed(507)
source("R/ces2024_setup.R")

out_file <- "results/ces2024_weight_attribution_output.txt"
md_table <- function(df, digits = 4) {
  df[] <- lapply(df, function(x) if (is.numeric(x)) format(round(x, digits), big.mark = ",") else as.character(x))
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}

W <- make_weights(s)
k <- s$domain
dd <- s[k, ] %>%
  mutate(vote = ifelse(trump == 1, "Trump", "Harris"),
         urban_c = ifelse(is.na(urban), "Other", as.character(urban)),
         edu_race = paste(ifelse(no_degree == 1, "no degree", "degree"), race5),
         edu_vote20 = paste(ifelse(no_degree == 1, "no degree", "degree"), vote20),
         edu_born = paste(ifelse(no_degree == 1, "no degree", "degree"), born_again))
w_own <- W$demo_v20_cal[k]
w_ces <- s$vvweight_post[k]

gaps <- function(w) {
  nd <- dd$no_degree == 1; wh <- dd$race5 == "White"
  c(gap = wmean(dd$trump[nd], w[nd]) - wmean(dd$trump[!nd], w[!nd]),
    gap_white = wmean(dd$trump[nd & wh], w[nd & wh]) - wmean(dd$trump[!nd & wh], w[!nd & wh]))
}
ces_margin <- function(v) { m <- tapply(w_ces, dd[[v]], sum); m / sum(m) }
vote_t <- c(Trump = 1 - cert_harris, Harris = cert_harris)
rake_to_ces <- function(vars) {
  tg <- c(lapply(vars, ces_margin), list(vote_t)); names(tg) <- c(vars, "vote")
  rake_ipf(dd, tg, w = w_own)
}

singles <- c(age4 = "age group", sex = "sex", educ6 = "education (6 levels)", race5 = "race/ethnicity", state = "state",
             vote20 = "recalled 2020 vote", born_again = "born-again", urban_c = "area type",
             edu_race = "education x race", edu_vote20 = "education x recalled 2020 vote", edu_born = "education x born-again")
one_at_a_time <- data.frame(margin_taken_from_ces = c("(none: own calibrated weights)", unname(singles), "(CES weights themselves)"),
                            rbind(gaps(w_own), t(sapply(names(singles), function(v) gaps(rake_to_ces(v)))), gaps(w_ces)),
                            row.names = NULL)
main_vars <- c("age4", "sex", "educ6", "race5", "state", "vote20", "born_again", "urban_c")
jointly <- data.frame(margins_taken_from_ces = c("all single margins", "all single margins + education x race",
                                                 "all single margins + education x 2020 vote",
                                                 "all single margins + education x race + education x 2020 vote"),
                      rbind(gaps(rake_to_ces(main_vars)), gaps(rake_to_ces(c(main_vars, "edu_race"))),
                            gaps(rake_to_ces(c(main_vars, "edu_vote20"))),
                            gaps(rake_to_ces(c(main_vars, "edu_race", "edu_vote20")))), row.names = NULL)

composition <- function(v) {
  a <- tapply(w_own, dd[[v]], sum) / sum(w_own); b <- tapply(w_ces, dd[[v]], sum) / sum(w_ces)
  tr_a <- tapply(w_own * dd$trump, dd[[v]], sum) / tapply(w_own, dd[[v]], sum)
  tr_b <- tapply(w_ces * dd$trump, dd[[v]], sum) / tapply(w_ces, dd[[v]], sum)
  data.frame(variable = v, level = names(a), share_own = as.vector(a), share_ces = as.vector(b),
             trump_own = as.vector(tr_a), trump_ces = as.vector(tr_b))
}
comp <- bind_rows(lapply(c("edu_race", "edu_vote20", "vote20", "born_again"), composition))

# share without a four-year degree within each race group, by weighting
nd_by_race <- sapply(c(own = "own", ces = "ces"), function(x) {
  w <- if (x == "own") w_own else w_ces
  tapply(w * dd$no_degree, dd$race5, sum) / tapply(w, dd$race5, sum)
})

# How the gap depends on recalled 2020 vote within education x White groups: starting from W7, move that composition a
# fraction lambda of the way from its W7 value (lambda = 0) to the ANES target of W9 (lambda = 1), re-raking the
# domain to the CPS education x race composition and the certified split each time
d7 <- s[k, ]
w7 <- W$pums_cps[k]
comp_anes <- v20_domain_targets(anes_v20_point$edu_white, cps_group$edu_white)
comp_w7 <- (tapply(w7, d7$v20_edu_white, sum) / sum(w7))[names(comp_anes)]
gaps_at <- function(l, moved = ".") {
  comp <- comp_w7
  i <- grepl(moved, names(comp))
  comp[i] <- ((1 - l) * comp_w7 + l * comp_anes)[i]
  stopifnot(all(comp > 0))
  # W7 meets the CPS group shares only up to the raking tolerance; make the target agree with them exactly
  grp <- sub("\\|.*", "", names(comp))
  comp <- comp * (tapply(targets_cps_voters, cps_group$edu_white, sum)[grp] / tapply(comp, grp, sum)[grp])
  w <- rake_ipf(d7, list(edu_race = targets_cps_voters, trump = c("1" = 1 - cert_harris, "0" = cert_harris),
                         v20_edu_white = comp), w = w7)
  wd <- d7$race5 == "White" & d7$no_degree == 0; wn <- d7$race5 == "White" & d7$no_degree == 1
  c(gaps(w), white_degree_recall_trump2020 = comp[["0 White|Trump"]] / sum(comp[grepl("^0 White", names(comp))]),
    trump_white_degree = wmean(d7$trump[wd], w[wd]), trump_white_no_degree = wmean(d7$trump[wn], w[wn]))
}
lambda_grid <- seq(0, 1.2, by = 0.1)
sens <- data.frame(lambda = lambda_grid, t(sapply(lambda_grid, gaps_at)))
sens_white_grads <- data.frame(lambda = lambda_grid, t(sapply(lambda_grid, gaps_at, moved = "^0 White")))
pew_white_gap <- pew_2p[["White, no college degree"]] - pew_2p[["White, college grad+"]]
anes_rk <- readRDS("results/external_benchmarks_2024.rds")$anes_rk2024
lambda_match <- function(stat, value) uniroot(function(l) gaps_at(l)[[stat]] - value, c(-0.5, 2), tol = 1e-6, extendInt = "yes")$root
sens_match <- data.frame(benchmark = c("Pew gap", "Exit poll gap", "AP VoteCast gap", "Catalist gap", "ANES (raked) gap", "Pew White gap", "Exit poll White gap", "Catalist White gap", "ANES (raked) White gap"),
                         value = c(pew_gap, 56 / 98 - 42 / 97, 55 / 98 - 42 / 98, catalist_2024[["no_degree"]] - catalist_2024[["degree"]], anes_rk["gap_raw", "estimate"],
                                   pew_white_gap, 66 / 98 - (1 - 0.07 / 0.97) / 2, catalist_2024[["white_no_degree"]] - catalist_2024[["white_degree"]], anes_rk["gap_white", "estimate"]),
                         statistic = c(rep("gap", 5), rep("gap_white", 4))) %>%
  mutate(lambda = mapply(lambda_match, statistic, value),
         white_degree_recall_trump2020 = vapply(lambda, function(l) gaps_at(l)[["white_degree_recall_trump2020"]], 0))

# Interval for lambda at Pew: in each bootstrap replicate of the main analysis the gap is nearly linear in lambda between
# W7 and W9, so the crossing is interpolated from that replicate's W7 and W9 gaps and a draw of Pew's gap
res <- readRDS("results/ces2024_main_results.rds")
lambda_interval <- function(stat, center, se) {
  g7 <- res$boot[stat, "pums_cps", ]; g9 <- res$boot[stat, "pums_cps_v20w", ]
  l <- (rnorm(length(g7), center, se) - g7) / (g9 - g7)
  c(interpolated = (center - res$est[stat, "pums_cps"]) / (res$est[stat, "pums_cps_v20w"] - res$est[stat, "pums_cps"]), quantile(l, c(0.025, 0.975)))
}
lambda_ci <- rbind(`Pew gap` = lambda_interval("gap_raw", pew_gap, pew_gap_se), `Pew White gap` = lambda_interval("gap_white", pew_white_gap, pew_white_gap_se))

# Recalled 2020 vote is close to a proxy for the 2024 outcome, which is why calibrating on it within education groups
# nearly calibrates on the education gap itself
two_recall <- dd$vote20 %in% c("Biden", "Trump")
recall_outcome <- c(phi_official = cov.wt(cbind(as.numeric(dd$vote20[two_recall] == "Trump"), dd$trump[two_recall]), wt = w_ces[two_recall], cor = TRUE)$cor[1, 2],
                    phi_unweighted = cor(as.numeric(dd$vote20[two_recall] == "Trump"), dd$trump[two_recall]),
                    share_recalling_biden_or_trump = wmean(two_recall, w_ces),
                    share_same_party = wmean((dd$vote20 == "Trump" & dd$trump == 1) | (dd$vote20 == "Biden" & dd$trump == 0), w_ces))

# Is the gap sensitive to the composition target? W7's raking with the no-degree share of voters moved within racial
# groups (CPS 55%, Pew and Catalist 59%), with Catalist's White cells, and the official weights raked to the CPS cells.
topline <- c("1" = 1 - cert_harris, "0" = cert_harris)
w_pums <- rake_ipf(s, targets_pums)
race_of <- sub("^[01] ", "", names(targets_cps_voters))
is_nd <- grepl("^1 ", names(targets_cps_voters))
tilted_target <- function(p) {
  shape <- function(l) { x <- targets_cps_voters * ifelse(is_nd, exp(l), 1); x / ave(x, race_of, FUN = sum) * ave(targets_cps_voters, race_of, FUN = sum) }
  shape(uniroot(function(l) sum(shape(l)[is_nd]) - p, c(-2, 2), tol = 1e-10)$root)
}
catalist_target <- targets_cps_voters
nw <- !grepl(" White$", names(targets_cps_voters))
catalist_target[c("0 White", "1 White")] <- c(0.30, 0.42)
catalist_target[nw & !is_nd] <- targets_cps_voters[nw & !is_nd] / sum(targets_cps_voters[nw & !is_nd]) * (0.41 - 0.30)
catalist_target[nw & is_nd] <- targets_cps_voters[nw & is_nd] / sum(targets_cps_voters[nw & is_nd]) * (0.59 - 0.42)
gaps_full <- function(w) gaps(w[k])
w5_full <- ifelse(is.na(s$vvweight_post), 1, s$vvweight_post)
composition_sensitivity <- rbind(
  data.frame(target = sprintf("no degree %.1f%%, within racial groups", 100 * c(sum(targets_cps_voters[is_nd]), 0.57, 0.59, 0.60)),
             t(sapply(c(sum(targets_cps_voters[is_nd]), 0.57, 0.59, 0.60), function(p) gaps_full(rake_domain(s, w_pums, list(edu_race = tilted_target(p), trump = topline)))))),
  data.frame(target = "Catalist: White graduates 30%, White non-graduates 42%, graduates 41%", t(gaps_full(rake_domain(s, w_pums, list(edu_race = catalist_target, trump = topline))))),
  data.frame(target = "Official weights raked to CPS education x race and the certified split", t(gaps_full(rake_domain(s, w5_full, list(edu_race = targets_cps_voters, trump = topline))))))

# The bridge: each source's 2020 comparison among White voters, imposed on the CES at the adult-citizen stage, gives a CES
# gap in 2024 that uses no 2024 target from that source; compare it with the source's own 2024 gap
ext <- readRDS("results/external_benchmarks_2024.rds")
recall_gap <- function(src) with(ext$adult_tab %>% filter(source == src, measure == "recall_trump", version == "raked to certified 2020"),
                                 estimate[group == "White, no degree"] - estimate[group == "White, degree"])
pub_gap <- function(src) published_2020[[src]][["1 White"]] - published_2020[[src]][["0 White"]]
gss_own <- with(ext$gss_intent, c(gap = estimate[group == "No degree"] - estimate[group == "Degree"],
                                  white = estimate[group == "White, no degree"] - estimate[group == "White, degree"]))
bridge <- data.frame(source = c("Catalist", "Exit poll", "Pew", "GSS", "ANES"),
                     scheme = c("adult_catalist20", "adult_exit20", "adult_pew20", "adult_gss", "adult_anes"),
                     source_white_gap_2020 = c(pub_gap("catalist"), pub_gap("exit"), pub_gap("pew"), recall_gap("gss"), recall_gap("anes")),
                     source_white_gap_2024 = c(catalist_2024[["white_no_degree"]] - catalist_2024[["white_degree"]], 66 / 98 - (1 - 0.07 / 0.97) / 2, pew_white_gap, gss_own[["white"]], anes_rk["gap_white", "estimate"]),
                     source_gap_2024 = c(catalist_2024[["no_degree"]] - catalist_2024[["degree"]], 56 / 98 - 42 / 97, pew_gap, gss_own[["gap"]], anes_rk["gap_raw", "estimate"])) %>%
  mutate(ces_white_gap = res$est["gap_white", scheme], ces_white_lo = res$boot_lo["gap_white", scheme], ces_white_hi = res$boot_hi["gap_white", scheme],
         ces_gap = res$est["gap_raw", scheme], ces_gap_lo = res$boot_lo["gap_raw", scheme], ces_gap_hi = res$boot_hi["gap_raw", scheme],
         miss_white = source_white_gap_2024 - ces_white_gap, miss_gap = source_gap_2024 - ces_gap)
bridge_fit <- c(correlation_white = cor(bridge$ces_white_gap, bridge$source_white_gap_2024), correlation_gap = cor(bridge$ces_gap, bridge$source_gap_2024),
                mean_miss_white = mean(bridge$miss_white), mean_miss_gap = mean(bridge$miss_gap))

# Figure: the CES gap with no outside target (W7) and under each source's 2020 comparison (W10 to W14) or the ANES's among
# 2024 voters (W8, W9), with 95% intervals, next to that source's own 2024 estimate
fig_rows <- data.frame(label = c("W7 No outside target", "W13 Catalist 2020", "W14 Exit poll 2020", "W12 Pew 2020", "W10 GSS 2024 recall", "W11 ANES 2024 recall", "W8 ANES, among 2024 voters", "W9 ANES, among 2024 voters"),
                       scheme = c("pums_cps", "adult_catalist20", "adult_exit20", "adult_pew20", "adult_gss", "adult_anes", "pums_cps_v20", "pums_cps_v20w"),
                       own_gap = c(NA, bridge$source_gap_2024[1:2], bridge$source_gap_2024[3:5], rep(anes_rk["gap_raw", "estimate"], 2)),
                       own_white = c(NA, bridge$source_white_gap_2024[1:2], bridge$source_white_gap_2024[3:5], rep(anes_rk["gap_white", "estimate"], 2)))
dir.create("results/figures", showWarnings = FALSE)
png("results/figures/ces2024_gap_by_2020_target.png", width = 2000, height = 980, res = 200)
par(mfrow = c(1, 2), mar = c(4, 11.5, 2.6, 1), oma = c(0, 0, 0, 0), las = 1, mgp = c(2.5, 0.6, 0), tcl = -0.3, col.axis = "#52514e", fg = "#52514e")
for (panel in list(list("gap_raw", "own_gap", "Raw education gap"), list("gap_white", "own_white", "Raw gap among White voters"))) {
  y <- rev(seq_len(nrow(fig_rows)))
  lo <- res$boot_lo[panel[[1]], fig_rows$scheme] * 100; hi <- res$boot_hi[panel[[1]], fig_rows$scheme] * 100
  e <- res$est[panel[[1]], fig_rows$scheme] * 100; own <- fig_rows[[panel[[2]]]] * 100
  plot(e, y, type = "n", xlim = range(lo, hi, own, na.rm = TRUE) + c(-0.5, 0.5), ylim = c(0.5, length(y) + 0.5), yaxt = "n", bty = "n",
       xlab = "percentage points", ylab = "", main = panel[[3]], font.main = 1, cex.main = 1)
  abline(v = axTicks(1), col = "#ecebe8")
  segments(lo, y, hi, y, lwd = 2, col = "#2a78d6")
  points(e, y, pch = 19, col = "#2a78d6", cex = 1.1)
  points(own, y, pch = 21, bg = "white", col = "#eb6834", lwd = 1.8, cex = 1.1)
  axis(2, at = y, labels = fig_rows$label, tick = FALSE, cex.axis = 0.72)
  legend("topright", legend = c("CES under this target", "Source's own 2024 estimate"), pch = c(19, 21), col = c("#2a78d6", "#eb6834"), pt.bg = c(NA, "white"),
         bty = "n", cex = 0.68, text.col = "#0b0b0b")
}
invisible(dev.off())

out <- c("# Attribution of the education-gap compression in the CES weights", "",
         sprintf("- Domain: %s validated Harris/Trump voters. Own weights: ACS raking + recalled 2020 vote, calibrated to the certified split (%.4f Harris).",
                 format(sum(k), big.mark = ","), cert_harris),
         "- Each row re-rakes the own weights to the CES-weighted distribution of the listed variable(s) and to the certified split.", "",
         "## One margin at a time", "", md_table(one_at_a_time), "",
         "## Several margins jointly", "", md_table(jointly), "",
         "## Share without a four-year degree within race groups", "",
         md_table(data.frame(race = rownames(nd_by_race), nd_by_race, row.names = NULL)), "",
         "## Domain composition and Trump two-party share by cell: own calibrated vs CES weights", "", md_table(comp), "",
         "## Sensitivity to recalled 2020 vote within education x White groups (lambda = 0: W7; lambda = 1: W9, ANES)", "",
         "- white_degree_recall_trump2020: share of White graduate 2024 voters recalling a 2020 Trump vote under the target", "",
         md_table(sens), "",
         "Only White graduates' composition moved, the other groups held at W7:", "", md_table(sens_white_grads), "",
         "Lambda at which the CES matches each benchmark (exit poll and VoteCast as in R/ces2024_main_analysis.R):", "",
         md_table(sens_match), "",
         "Lambda at Pew's estimates, interpolated between W7 and W9, with a 95% interval from the main bootstrap and Pew's approximate se:", "",
         md_table(data.frame(benchmark = rownames(lambda_ci), lambda_ci, row.names = NULL, check.names = FALSE)), "",
         "## Sensitivity of W7 to its composition target", "", md_table(composition_sensitivity), "",
         "## Recalled 2020 vote as a proxy for the 2024 vote (domain)", "",
         md_table(data.frame(quantity = names(recall_outcome), value = recall_outcome, row.names = NULL)), "",
         "## The bridge: a source's 2020 comparison imposed on the CES, against that source's own 2024 comparison", "",
         "GSS: its own 2024 figures are vote intentions before the election; ANES: raked to certified votes", "",
         md_table(bridge), "", md_table(data.frame(quantity = names(bridge_fit), value = bridge_fit, row.names = NULL)), "")
writeLines(out, out_file)
saveRDS(list(one_at_a_time = one_at_a_time, jointly = jointly, comp = comp, nd_by_race = nd_by_race, sens = sens, sens_white_grads = sens_white_grads,
             sens_match = sens_match, lambda_ci = lambda_ci, recall_outcome = recall_outcome, composition_sensitivity = composition_sensitivity,
             bridge = bridge, bridge_fit = bridge_fit),
        "results/ces2024_weight_attribution.rds")
cat(out, sep = "\n")
