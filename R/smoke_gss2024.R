# Smoke test B: General Social Survey 2024 single-year cross-section (Release 3a).
# Run from the repo root: Rscript R/smoke_gss2024.R
set.seed(507)
suppressPackageStartupMessages({
  library(haven)
  library(dplyr)
  library(survey)
})
# mirrors the codebook's Stata example, svyset ... singleunit(scaled) (Appendix C, p. 57)
options(survey.lonely.psu = "adjust")

raw_dir <- "data/raw/gss2024/2024"
out_file <- "results/gss2024_smoke_output.txt"
dir.create("results", showWarnings = FALSE)

md_table <- function(df, digits = 4) {
  df[] <- lapply(df, function(x) if (is.numeric(x)) format(round(x, digits), big.mark = ",") else as.character(x))
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}

out <- character()
emit <- function(...) out <<- c(out, ...)

# ---- Check 2: units ----
# haven reads GSS missing codes (iap, don't know, no answer, skipped on web, ...) as tagged NA
raw <- read_dta(file.path(raw_dir, "GSS2024.dta"))
lab <- function(x) trimws(as.character(as_factor(x)))

d <- raw %>%
  transmute(
    id, ballot = lab(ballot), sample_frame = lab(sample),
    vstrat = as.numeric(vstrat), vpsu = as.numeric(vpsu), wtssnrps_as, wtssnrps,
    modesequence = ifelse(is.na(modesequence), NA, lab(modesequence)),
    mode = lab(mode),
    happy = ifelse(is.na(happy), NA, lab(happy)),
    very_happy = as.numeric(happy == "very happy"),
    age = as.numeric(zap_labels(age)),
    female = ifelse(is.na(sex), NA, as.numeric(lab(sex) == "female")),
    ba_plus = ifelse(is.na(degree), NA, as.numeric(lab(degree) %in% c("bachelor's", "graduate"))),
    race = ifelse(is.na(race), NA, lab(race))
  ) %>%
  mutate(race = relevel(factor(race), ref = "white"))

emit("## Check 2: units",
     sprintf("- Rows x columns in GSS2024.dta: %s x %d", format(nrow(raw), big.mark = ","), ncol(raw)),
     "- Unit of analysis: one adult respondent per sampled household (Kish selection).", "",
     "Cases by sampling frame:", "",
     md_table(as.data.frame(table(sample_frame = d$sample_frame), responseName = "n")), "",
     "Cases by ballot:", "", md_table(as.data.frame(table(ballot = d$ballot), responseName = "n")), "",
     sprintf("- WTSSNRPS_AS: non-missing for %d of %d cases; sum = %.1f; min = %.4f; max = %.4f",
             sum(!is.na(d$wtssnrps_as)), nrow(d), sum(d$wtssnrps_as), min(d$wtssnrps_as), max(d$wtssnrps_as)),
     sprintf("- Variance strata (vstrat): %d; distinct vpsu codes: %s", n_distinct(d$vstrat), paste(sort(unique(d$vpsu)), collapse = ", ")),
     sprintf("- Kish approximate design effect from weighting (1 + CV^2 of WTSSNRPS_AS): %.2f",
             1 + var(d$wtssnrps_as) / mean(d$wtssnrps_as)^2), "")

# ---- Check 3: variables + missingness ----
vars <- c("happy", "age", "female", "ba_plus", "race", "wtssnrps_as", "vstrat", "vpsu", "modesequence", "mode")
miss <- data.frame(variable = vars, pct_missing = sapply(vars, function(v) 100 * mean(is.na(d[[v]]))))
emit("## Check 3: missingness (% of all 3,986 cases)", "", md_table(miss, 2), "",
     sprintf("- Variables over 20%% missing: %s", if (any(miss$pct_missing > 20)) paste(miss$variable[miss$pct_missing > 20], collapse = ", ") else "none"),
     sprintf("- modesequence among the 3,309 baseline (2020 frame) cases: %.2f%% missing",
             100 * mean(is.na(d$modesequence[d$sample_frame == "2020 sample frame, full probability"]))),
     sprintf("- Complete cases for the model: %d", sum(complete.cases(d[, c("very_happy", "age", "female", "ba_plus", "race")]))),
     "", "Distribution of happy (unweighted):", "",
     md_table(as.data.frame(table(happy = d$happy, useNA = "ifany"), responseName = "n")), "")

# ---- Check 4: weighted logistic model ----
des <- svydesign(ids = ~vpsu, strata = ~vstrat, weights = ~wtssnrps_as, nest = TRUE, data = d)
fit <- svyglm(very_happy ~ age + female + ba_plus + race, design = des, family = quasibinomial())
fit_unw <- glm(very_happy ~ age + female + ba_plus + race, data = d, family = binomial())
est <- coef(fit); se <- sqrt(diag(vcov(fit)))
or_tab <- data.frame(term = names(est), estimate = est, se = se,
                     odds_ratio = exp(est), or_lo = exp(est - qt(0.975, fit$df.residual) * se),
                     or_hi = exp(est + qt(0.975, fit$df.residual) * se),
                     unweighted_est = coef(fit_unw)[names(est)], unweighted_se = sqrt(diag(vcov(fit_unw)))[names(est)])
emit("## Check 4: survey-weighted logistic regression",
     "Design: svydesign(ids = ~vpsu, strata = ~vstrat, weights = ~wtssnrps_as, nest = TRUE); lonely PSU = adjust.", "",
     "```", capture.output(print(summary(fit))), "```", "",
     md_table(or_tab, 4), "",
     sprintf("- Design df: %d; n used: %d", fit$df.residual, nrow(fit$model)),
     sprintf("- Weighted P(very happy): %.4f (SE %.4f); unweighted: %.4f",
             coef(svymean(~very_happy, des, na.rm = TRUE)), SE(svymean(~very_happy, des, na.rm = TRUE)),
             mean(d$very_happy, na.rm = TRUE)), "")

# ---- Mode-assignment experiment: existence and balance ----
base <- d %>% filter(!is.na(modesequence))
des_base <- svydesign(ids = ~vpsu, strata = ~vstrat, weights = ~wtssnrps, nest = TRUE, data = base)
emit("## Mode-assignment experiment (modesequence)",
     sprintf("- Baseline respondents with modesequence: %d", nrow(base)), "",
     md_table(as.data.frame(table(modesequence = base$modesequence), responseName = "n")), "",
     "Completion mode by initial assignment (unweighted counts):", "",
     md_table(as.data.frame.matrix(table(base$modesequence, base$mode)) %>% tibble::rownames_to_column("modesequence")), "")

bal_rows <- list()
for (v in c("age", "female", "ba_plus")) {
  m_w <- svyby(as.formula(paste0("~", v)), ~modesequence, des_base, svymean, na.rm = TRUE)
  m_u <- tapply(base[[v]], base$modesequence, mean, na.rm = TRUE)
  p <- svyttest(as.formula(paste(v, "~ modesequence")), des_base)$p.value
  bal_rows[[v]] <- data.frame(covariate = v,
                              unw_in_person = m_u[["in-person first"]], unw_web = m_u[["web-first"]],
                              w_in_person = m_w[m_w$modesequence == "in-person first", v],
                              w_web = m_w[m_w$modesequence == "web-first", v], design_p = p)
}
race_tab <- svytable(~race + modesequence, des_base)
race_p <- svychisq(~race + modesequence, des_base)$p.value
race_share <- prop.table(race_tab, 2)
for (r in rownames(race_share)) {
  u <- prop.table(table(base$race, base$modesequence), 2)[r, ]
  bal_rows[[paste0("race_", r)]] <- data.frame(covariate = paste0("race = ", r),
                                               unw_in_person = u[["in-person first"]], unw_web = u[["web-first"]],
                                               w_in_person = race_share[r, "in-person first"],
                                               w_web = race_share[r, "web-first"], design_p = race_p)
}
y_w <- svyby(~very_happy, ~modesequence, des_base, svymean, na.rm = TRUE)
emit("Balance of respondent composition by initial mode (weights = WTSSNRPS, codebook p. 40 fn. 15; p-values are design-based t-tests / Rao-Scott chi-square):", "",
     md_table(bind_rows(bal_rows), 4), "",
     sprintf("- Weighted P(very happy): in-person first = %.4f, web-first = %.4f; design-based p = %.4f",
             y_w$very_happy[y_w$modesequence == "in-person first"], y_w$very_happy[y_w$modesequence == "web-first"],
             svyttest(very_happy ~ modesequence, des_base)$p.value), "")

writeLines(out, out_file)
cat(out, sep = "\n")
