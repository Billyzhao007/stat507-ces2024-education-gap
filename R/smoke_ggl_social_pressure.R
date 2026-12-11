# Smoke test A: Gerber, Green & Larimer (2008) social pressure experiment, ISPS D001.
# Run from the repo root: Rscript R/smoke_ggl_social_pressure.R
set.seed(507)
suppressPackageStartupMessages({
  library(haven)
  library(dplyr)
  library(sandwich)
  library(lmtest)
})

raw_dir <- "data/raw/ggl_social_pressure"
out_file <- "results/ggl_social_pressure_smoke_output.txt"
dir.create("results", showWarnings = FALSE)

md_table <- function(df, digits = 4) {
  df[] <- lapply(df, function(x) if (is.numeric(x)) format(round(x, digits), nsmall = 0, big.mark = ",") else as.character(x))
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}

out <- character()
emit <- function(...) out <<- c(out, ...)

# ---- Check 2: units ----
d <- read_dta(file.path(raw_dir, "GerberGreenLarimer_APSR_2008_social_pressure.dta"))
d <- d %>%
  # value labels in the .dta carry a leading space (" Control")
  mutate(arm = factor(trimws(as.character(as_factor(treatment))),
                      levels = c("Control", "Hawthorne", "Civic Duty", "Neighbors", "Self")),
         age = 2006 - yob) %>%
  mutate(across(c(sex, g2000, g2002, g2004, p2000, p2002, p2004, voted), ~ as.numeric(zap_labels(.x))))
stopifnot(!anyNA(d$arm))

emit("## Check 2: units",
     sprintf("- Columns: %s", paste(names(d)[1:16], collapse = ", ")),
     sprintf("- Rows (registered voters): %s", format(nrow(d), big.mark = ",")),
     sprintf("- Households (unique hh_id): %s", format(n_distinct(d$hh_id), big.mark = ",")),
     sprintf("- Randomization cells (unique cluster): %s", format(n_distinct(d$cluster), big.mark = ",")),
     sprintf("- Share who voted in the 2004 general (g2004), expected 1 by the documented exclusion: %.4f", mean(d$g2004)),
     "", "Households and individuals by arm:", "")
by_arm <- d %>% group_by(arm) %>% summarise(households = n_distinct(hh_id), individuals = n(), .groups = "drop")
emit(md_table(by_arm), "")

# ---- Check 3: variables + missingness ----
vars <- c("voted", "treatment", "g2000", "g2002", "p2000", "p2002", "p2004", "yob", "hh_size", "sex", "hh_id", "cluster")
miss <- data.frame(variable = vars, pct_missing = sapply(vars, function(v) 100 * mean(is.na(d[[v]]))))
emit("## Check 3: missingness (% of rows)", "", md_table(miss, 2), "",
     sprintf("- Variables over 20%% missing: %s", if (any(miss$pct_missing > 20)) paste(miss$variable[miss$pct_missing > 20], collapse = ", ") else "none"), "")

# ---- Balance table (pre-treatment covariates by arm) ----
covs <- c("g2000", "g2002", "p2000", "p2002", "p2004", "age", "hh_size", "sex")
bal <- d %>% group_by(arm) %>% summarise(across(all_of(covs), mean), .groups = "drop")
bal_t <- data.frame(covariate = covs, t(as.matrix(bal[, covs])), check.names = FALSE)
names(bal_t)[-1] <- as.character(bal$arm)
bal_p <- sapply(covs, function(v) {
  f <- lm(reformulate("arm", v), data = d)
  waldtest(f, . ~ 1, vcov = vcovCL(f, cluster = ~hh_id), test = "F")$`Pr(>F)`[2]
})
bal_t$`joint p (cluster-robust Wald)` <- bal_p
emit("## Balance table: individual-level means by arm", "", md_table(bal_t, 4), "")

# ---- Check 4: models ----
m1 <- lm(voted ~ arm, data = d)
m2 <- lm(voted ~ arm + g2000 + g2002 + p2000 + p2002 + p2004 + age + hh_size, data = d)
ct1 <- coeftest(m1, vcov = vcovCL(m1, cluster = ~hh_id))
ct2 <- coeftest(m2, vcov = vcovCL(m2, cluster = ~hh_id))
emit("## Check 4: models (LPM, SEs clustered by hh_id, sandwich::vcovCL HC1)", "",
     "### Model 1: voted ~ arm", "", "```", capture.output(print(ct1)), "```", "",
     "### Model 2: voted ~ arm + g2000 + g2002 + p2000 + p2002 + p2004 + age + hh_size", "", "```", capture.output(print(ct2)), "```", "")

arms <- grep("^arm", rownames(ct1), value = TRUE)
cmp <- data.frame(term = arms,
                  est_m1 = ct1[arms, 1], se_m1 = ct1[arms, 2],
                  est_m2 = ct2[arms, 1], se_m2 = ct2[arms, 2])
cmp$se_ratio <- cmp$se_m2 / cmp$se_m1
emit("### Precision comparison (treatment coefficients)", "", md_table(cmp, 5), "",
     sprintf("- R^2: model 1 = %.4f, model 2 = %.4f", summary(m1)$r.squared, summary(m2)$r.squared),
     sprintf("- Control-group turnout: %.4f", mean(d$voted[d$arm == "Control"])), "")

writeLines(out, out_file)
cat(out, sep = "\n")
