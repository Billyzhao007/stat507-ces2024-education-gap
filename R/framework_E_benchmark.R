# Framework E: benchmarking phi against the observed weighting variables (the leave-one-out benchmarking of Hartman and
# Huang 2024, "Sensitivity Analysis for Survey Weights", Political Analysis 32(1)). For each weighting variable we drop
# its margin, redo the weighting, and see how far the education comparison moves. Dropping a variable is the same as
# omitting a selection variable of that strength, so the move of the log odds ratio of a Trump vote (no degree over
# degree) is that variable's phi:
#   log phi_j = log OR(weighting with all margins) - log OR(weighting without margin j).
# An omitted selection variable as strong as variable j would leave the comparison off by the same amount. The tipping
# point for the average predictive comparison is phi = 0.625 (log phi = -0.47; results/framework_A_output.txt).
# Two weightings:
# - alternative: post-wave adult citizens raked to ACS demographics, state and certified 2020 vote (targets_v20), as in
#   R/ces2024_course_analysis.R;
# - primary proxy: respondents matched to a voter record raked from equal weights to the full sample's vvweight_post
#   margins (targets_recal: demographics, born-again, state, 2020 and 2024 vote, turnout). vvweight_post itself cannot
#   be recomputed; the proxy uses the margins it is post-stratified on, and its estimates are reported next to it.
# Variable groups are dropped as well (all vote margins at once; all demographic margins at once).
# Run from the repo root: Rscript R/framework_E_benchmark.R   (about 35 minutes with B = 100 on 2 cores;
# FRAMEWORK_E_BOOT=4 for a test)
set.seed(507)
source("R/ces2024_setup_core.R")
source("R/ces2024_estimators.R")
suppressPackageStartupMessages(library(parallel))

out_file <- "results/framework_E_output.txt"
rds_file <- "results/framework_E.rds"
B <- as.integer(Sys.getenv("FRAMEWORK_E_BOOT", "100"))
n_cores <- 2
md_table <- function(df, digits = 4) {
  df[] <- lapply(df, function(x) if (is.numeric(x)) format(round(x, digits), big.mark = ",") else as.character(x))
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}
lor <- function(e) qlogis(e[["trump_no_degree"]]) - qlogis(e[["trump_degree"]])
stats <- c("gap_raw", "apc", "apc_white")

# ---- The two weightings and the margins that can be left out ----
drop_sets <- function(vars, vote_vars) c(setNames(as.list(vars), vars),
                                         list("all vote margins" = vote_vars, "all demographic margins" = intersect(vars, c("age4", "sex", "educ6", "race5"))))
settings <- list(
  alternative = list(targets = targets_v20, rows = function(d) rep(TRUE, nrow(d)),
                     drops = drop_sets(names(targets_v20), "vote20")),
  primary_proxy = list(targets = targets_recal, rows = function(d) !is.na(d$vvweight_post),
                       drops = drop_sets(names(targets_recal), c("vote20", "vote24", "turnout24"))))
# weights for one setting with some margins left out (rows outside the setting get NA; est_one only uses the domain,
# which lies inside both)
weigh <- function(d, st, drop = character(0)) {
  k <- st$rows(d); w <- rep(NA_real_, nrow(d))
  w[k] <- rake_ipf(d[k, ], st$targets[setdiff(names(st$targets), drop)])
  w
}
stopifnot(all(s$domain <= !is.na(s$vvweight_post)))

# all quantities for one data set: per setting, the full weighting and each leave-out
one_pass <- function(d) {
  do.call(rbind, lapply(names(settings), function(sn) {
    st <- settings[[sn]]
    full <- est_one(d, weigh(d, st))
    do.call(rbind, lapply(names(st$drops), function(dn) {
      e <- est_one(d, weigh(d, st, st$drops[[dn]]))
      data.frame(setting = sn, dropped = dn, log_phi = lor(full) - lor(e),
                 d_gap_raw = full[["gap_raw"]] - e[["gap_raw"]], d_apc = full[["apc"]] - e[["apc"]],
                 d_apc_white = full[["apc_white"]] - e[["apc_white"]], d_topline_harris = full[["topline_harris"]] - e[["topline_harris"]])
    }))
  }))
}
est_full <- sapply(names(settings), function(sn) est_one(s, weigh(s, settings[[sn]])))
point <- one_pass(s)
cat(sprintf("Point estimates done\n"))

# ---- Bootstrap: resample adult citizens, redo every weighting (targets fixed, as in the course script) ----
boot_seeds <- sample.int(.Machine$integer.max, B)
boot_one <- function(b) {
  set.seed(boot_seeds[b])
  sb <- s[sample.int(nrow(s), replace = TRUE), ]
  as.matrix(one_pass(sb)[, c("log_phi", "d_gap_raw", "d_apc", "d_apc_white", "d_topline_harris")])
}
t0 <- Sys.time()
boot <- mclapply(seq_len(B), boot_one, mc.cores = n_cores)
stopifnot(all(vapply(boot, is.matrix, TRUE)))
boot <- simplify2array(boot)   # row (setting x dropped) x statistic x replicate
boot_min <- as.numeric(Sys.time() - t0, units = "mins")
q <- function(stat, p) apply(boot[, stat, , drop = FALSE], 1, quantile, p)
bench <- cbind(point, phi = exp(point$log_phi),
               log_phi_lo = q("log_phi", 0.025), log_phi_hi = q("log_phi", 0.975),
               d_apc_lo = q("d_apc", 0.025), d_apc_hi = q("d_apc", 0.975))

# ---- Translate: an omitted selection as strong as each observed variable, in either direction, applied to the
# primary analysis with tilt() ----
apc0 <- est_one(s, s$vvweight_post)[["apc"]]
translate <- do.call(rbind, lapply(seq_len(nrow(bench)), function(i) {
  lp <- abs(bench$log_phi[i])
  data.frame(setting = bench$setting[i], dropped = bench$dropped[i], abs_log_phi = lp,
             apc_if_phi_below = est_one(s, tilt(s, s$vvweight_post, exp(-lp)))[["apc"]],
             apc_if_phi_above = est_one(s, tilt(s, s$vvweight_post, exp(lp)))[["apc"]],
             multiple_needed_for_tipping = log(1 / 0.625) / lp)
}))

out <- c("# Framework E: benchmarking phi against the observed weighting variables (leave one margin out)", "",
         sprintf("Bootstrap: B = %d (%.1f min, %d cores). log phi_j = log OR(all margins) - log OR(without margin j), OR = odds of a Trump vote, no degree over degree, among validated two-party voters. Tipping point for the primary APC: log phi = %.3f.", B, boot_min, n_cores, log(0.625)), "",
         "## Full weightings", "", md_table(data.frame(statistic = rownames(est_full), est_full, primary_vvweight_post = est_one(s, s$vvweight_post)[rownames(est_full)], row.names = NULL)), "",
         "## Leave-one-out benchmarks (point, 95% bootstrap interval for log phi and for the change in APC)", "", md_table(bench), "",
         "## An omitted selection as strong as each observed margin, applied to the primary analysis", "",
         "apc_if_phi_below / above: primary APC after tilt(phi = exp(-|log phi_j|)) / tilt(exp(+|log phi_j|)); multiple_needed_for_tipping: how many times stronger than margin j an omitted selection would have to be to reach APC = 0.", "",
         md_table(translate))
writeLines(out, out_file)
saveRDS(list(B = B, est_full = est_full, bench = bench, boot = boot, translate = translate, apc0 = apc0), rds_file)
cat(out, sep = "\n")
