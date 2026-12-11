# Framework A: how strong would selection on the vote that differs by education have to be to change the conclusion,
# and what interval follows if that selection is as large as the CES's past disagreement with other sources.
# phi is the ratio (no degree over degree) of the odds factor by which Trump voters remain under-represented after
# weighting; tilt() in R/ces2024_estimators.R applies it to the primary weight.
# Empirical scale for phi: in 2012-2024 the CES (official weights) and Pew validated voters / Catalist differ in the odds
# ratio of a Republican vote, no degree over degree; log phi_{source, year} = log OR_source - log OR_CES is the tilt that
# would make the CES agree with the source. The sources also disagree with each other, so this is the spread of the
# CES against the available sources, not the distribution of its true selection error.
# Needs results/ces_multiyear.rds (R/ces_multiyear_replication.R) and results/ces2024_course_analysis.rds.
# Run from the repo root: Rscript R/framework_A_tipping_prior.R   (about a minute)
set.seed(507)
source("R/ces2024_setup_core.R")
source("R/ces2024_estimators.R")

out_file <- "results/framework_A_output.txt"
rds_file <- "results/framework_A.rds"
md_table <- function(df, digits = 4) {
  df[] <- lapply(df, function(x) if (is.numeric(x)) format(round(x, digits), big.mark = ",") else as.character(x))
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}
course <- readRDS("results/ces2024_course_analysis.rds")
multi <- readRDS("results/ces_multiyear.rds")
w0 <- s$vvweight_post
est0 <- est_one(s, w0)
stopifnot(abs(est0[["apc"]] - course$est["apc", "primary"]) < 1e-12)
stats <- c("gap_raw", "gap_white", "apc", "apc_white", "apc_black", "apc_hispanic")

# ---- Tipping points: phi at which a quantity reaches a value ----
at_phi <- function(phi) est_one(s, tilt(s, w0, phi))
phi_where <- function(stat, value) exp(uniroot(function(lp) at_phi(exp(lp))[[stat]] - value, c(-2.5, 1.5), tol = 1e-7)$root)
tipping <- data.frame(statistic = c("apc", "apc", "apc_white", "apc_white", "gap_raw", "gap_white"),
                      value = c(0, 0.05, 0, 0.05, 0, 0))
tipping$estimate_at_phi1 <- est0[tipping$statistic]
tipping$phi <- mapply(phi_where, tipping$statistic, tipping$value)
tipping$trump_overrepresentation_no_degree <- 1 / tipping$phi   # odds factor, relative to graduates

# ---- The estimates as functions of phi, on a grid (log scale) for interpolation ----
grid <- exp(seq(log(0.4), log(3), length.out = 61))
curve <- do.call(rbind, lapply(grid, function(phi) data.frame(phi = phi, t(at_phi(phi)[stats]))))

# ---- Empirical scale: CES against Pew and Catalist, 2012-2024 ----
lor <- function(p1, p0) qlogis(p1) - qlogis(p0)
ces_off <- multi$ces[multi$ces$weight == "official", ]
sy <- merge(multi$bench, ces_off[, c("year", "t_no_degree", "t_degree", "t_white_no_degree", "t_white_degree")],
            by = "year", suffixes = c("_source", "_ces"))
sy$log_phi <- lor(sy$t_no_degree_source, sy$t_degree_source) - lor(sy$t_no_degree_ces, sy$t_degree_ces)
sy$log_phi_white <- lor(sy$t_white_no_degree_source, sy$t_white_degree_source) - lor(sy$t_white_no_degree_ces, sy$t_white_degree_ces)
sy <- sy[order(sy$source, sy$year), c("source", "year", "log_phi", "log_phi_white")]
sy$phi <- exp(sy$log_phi); sy$phi_white <- exp(sy$log_phi_white)
prior_mean <- mean(sy$log_phi); prior_sd <- sd(sy$log_phi)

# ---- Bias-adjusted distribution: phi from a prior, sampling error from the bootstrap of the primary analysis ----
# Sampling error is added on the estimate's scale: replicate minus point estimate, for the same statistic.
M <- 20000
boot_dev <- function(stat) course$boot[stat, "primary", ] - course$est[stat, "primary"]
interp <- function(stat, phi) approx(log(curve$phi), curve[[stat]], xout = log(phi), rule = 2)$y
priors <- list("centred at phi = 1, sd of the CES-source spread" = function(n) exp(rnorm(n, 0, prior_sd)),
               "mean and sd of the CES-source spread" = function(n) exp(rnorm(n, prior_mean, prior_sd)),
               "resample the seven source-years" = function(n) exp(sample(sy$log_phi, n, replace = TRUE)))
adjusted <- do.call(rbind, lapply(names(priors), function(pn) {
  phi <- priors[[pn]](M)
  do.call(rbind, lapply(c("gap_raw", "apc", "apc_white"), function(st) {
    v <- interp(st, phi) + sample(boot_dev(st), M, replace = TRUE)
    data.frame(prior = pn, statistic = st, estimate = course$est[st, "primary"], median = median(v),
               lo = quantile(v, 0.025), hi = quantile(v, 0.975), p_positive = mean(v > 0), p_above_5 = mean(v > 0.05),
               phi_outside_grid = mean(phi < min(grid) | phi > max(grid)), row.names = NULL)
  }))
}))
sampling_only <- data.frame(statistic = c("gap_raw", "apc", "apc_white"),
                            lo = sapply(c("gap_raw", "apc", "apc_white"), function(st) course$boot_tab$lo[course$boot_tab$weighting == course$labels[["primary"]] & course$boot_tab$statistic == st]),
                            hi = sapply(c("gap_raw", "apc", "apc_white"), function(st) course$boot_tab$hi[course$boot_tab$weighting == course$labels[["primary"]] & course$boot_tab$statistic == st]),
                            row.names = NULL)

out <- c("# Framework A: tipping points and a bias-adjusted interval for the education comparison (primary weight)", "",
         "## Tipping points", "",
         "phi < 1 means Trump voters without a degree are over-represented relative to graduates; trump_overrepresentation_no_degree = 1/phi.", "",
         md_table(tipping), "",
         "## Estimates as functions of phi", "", md_table(curve), "",
         "## CES (official weights) against Pew and Catalist, 2012-2024: log phi = log OR(source) - log OR(CES)", "",
         md_table(sy), "",
         sprintf("All source-years: mean log phi %.3f (phi %.3f), sd %.3f; White: mean %.3f, sd %.3f.",
                 prior_mean, exp(prior_mean), prior_sd, mean(sy$log_phi_white), sd(sy$log_phi_white)), "",
         "## Bias-adjusted distributions (M = 20,000 draws; phi from the prior, sampling error from the B = 500 bootstrap)", "",
         md_table(adjusted), "", "Sampling-only 95% intervals for comparison", "", md_table(sampling_only))
writeLines(out, out_file)
saveRDS(list(tipping = tipping, curve = curve, source_years = sy, prior_mean = prior_mean, prior_sd = prior_sd,
             adjusted = adjusted, sampling_only = sampling_only), rds_file)
cat(out, sep = "\n")
