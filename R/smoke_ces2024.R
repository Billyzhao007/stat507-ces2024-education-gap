# Smoke test C: Cooperative Election Study 2024 Common Content (vote-validated release),
# benchmarked against certified 2024 presidential results by state (MEDSL, U.S. President 1976-2024).
# Run from the repo root: Rscript R/smoke_ces2024.R
set.seed(507)
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(survey)
})

raw_dir <- "data/raw/ces2024"
out_file <- "results/ces2024_smoke_output.txt"
dir.create("results", showWarnings = FALSE)

md_table <- function(df, digits = 4) {
  df[] <- lapply(df, function(x) if (is.numeric(x)) format(round(x, digits), big.mark = ",") else as.character(x))
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}

out <- character()
emit <- function(...) out <<- c(out, ...)

# ---- Load ----
# Codes from CES_2024_GUIDE_vv.pdf Part III and CCES24_Common_post.docx:
# tookpost 1 = No, 2 = Yes; CC24_410 1 = Harris, 2 = Trump; TS_g2024 1-6 = voted (method), 7 = did not vote, NA = no match;
# gender4 1 = Man, 2 = Woman; educ 5 = 4-year, 6 = Post-grad;
# race 1 White, 2 Black, 3 Hispanic, 4 Asian, 5 Native American, 6 Two or more, 7 Other, 8 Middle Eastern;
# urbancity 1 City, 2 Suburb, 3 Town, 4 Rural area, 5 Other
keep <- c("caseid", "tookpost", "commonweight", "commonpostweight", "vvweight", "vvweight_post",
          "inputstate", "TS_state", "TS_g2024", "TS_voterstatus", "CC24_410",
          "birthyr", "gender4", "educ", "race", "urbancity")
ces <- read_csv(file.path(raw_dir, "CCES24_Common_OUTPUT_vv_topost_final.csv"), col_select = all_of(keep),
                show_col_types = FALSE, progress = FALSE)

ces <- ces %>%
  mutate(validated_voter = !is.na(TS_g2024) & TS_g2024 %in% 1:6,
         two_party = CC24_410 %in% 1:2,
         harris = ifelse(two_party, as.numeric(CC24_410 == 1), NA),
         trump = 1 - harris,
         age = 2024 - birthyr,
         female = ifelse(gender4 %in% 1:2, as.numeric(gender4 == 2), NA),
         ba_plus = as.numeric(educ %in% 5:6),
         race5 = factor(case_when(race == 1 ~ "White", race == 2 ~ "Black", race == 3 ~ "Hispanic",
                                  race == 4 ~ "Asian", race %in% 5:8 ~ "Other"),
                        levels = c("White", "Black", "Hispanic", "Asian", "Other")),
         urban = factor(case_when(urbancity == 1 ~ "City", urbancity == 2 ~ "Suburb", urbancity == 3 ~ "Town",
                                  urbancity == 4 ~ "Rural"),
                        levels = c("Suburb", "City", "Town", "Rural")))

# ---- Check 2: units ----
an <- ces %>% filter(validated_voter, two_party, !is.na(vvweight_post))
emit("## Check 2: units",
     sprintf("- Rows: %s (one row per respondent; 694 columns in the file)", format(nrow(ces), big.mark = ",")),
     sprintf("- Took post-election wave (tookpost == 2): %s", format(sum(ces$tookpost == 2), big.mark = ",")),
     sprintf("- Matched to a TargetSmart registration record (TS_voterstatus non-missing): %s", format(sum(!is.na(ces$TS_voterstatus)), big.mark = ",")),
     sprintf("- Validated 2024 general voters (TS_g2024 in 1-6): %s", format(sum(ces$validated_voter), big.mark = ",")),
     sprintf("- ... who also answered CC24_410: %s", format(sum(ces$validated_voter & !is.na(ces$CC24_410)), big.mark = ",")),
     sprintf("- ... and reported Harris or Trump: %s", format(sum(ces$validated_voter & ces$two_party), big.mark = ",")),
     sprintf("- ... and have vvweight_post (analysis sample): %s", format(nrow(an), big.mark = ",")),
     sprintf("- Kish effective n of analysis sample under vvweight_post: %.0f",
             sum(an$vvweight_post)^2 / sum(an$vvweight_post^2)), "")

# ---- Check 3: missingness ----
vars <- c("CC24_410", "TS_g2024", "vvweight_post", "TS_state", "birthyr", "gender4", "educ", "race", "urbancity")
post <- ces %>% filter(tookpost == 2)
vv_post <- ces %>% filter(tookpost == 2, validated_voter)
miss <- data.frame(variable = vars,
                   pct_missing_all_60000 = sapply(vars, function(v) 100 * mean(is.na(ces[[v]]))),
                   pct_missing_post_wave = sapply(vars, function(v) 100 * mean(is.na(post[[v]]))),
                   pct_missing_validated_post = sapply(vars, function(v) 100 * mean(is.na(vv_post[[v]]))))
emit("## Check 3: missingness (%)", "", md_table(miss, 2), "",
     sprintf("- Over 20%% missing among all rows: %s", paste(miss$variable[miss$pct_missing_all_60000 > 20], collapse = ", ")),
     sprintf("- Over 20%% missing among validated voters in the post wave: %s",
             if (any(miss$pct_missing_validated_post > 20)) paste(miss$variable[miss$pct_missing_validated_post > 20], collapse = ", ") else "none"),
     sprintf("- gender4 outside Man/Woman (set to NA for `female`): %d", sum(!ces$gender4 %in% 1:2)), "",
     "CC24_410 among validated voters in the post wave:", "",
     md_table(as.data.frame(table(CC24_410 = vv_post$CC24_410, useNA = "ifany"), responseName = "n")), "")

# ---- Benchmark: certified results ----
medsl <- read_csv(file.path(raw_dir, "benchmark_medsl", "1976-2024-president.csv"), show_col_types = FALSE, progress = FALSE)
# candidates can appear on several party lines (e.g. New York), so aggregate by candidate name
bench <- medsl %>%
  filter(year == 2024) %>%
  mutate(cand = case_when(grepl("HARRIS", candidate) ~ "harris", grepl("TRUMP", candidate) ~ "trump")) %>%
  filter(!is.na(cand)) %>%
  group_by(state_po) %>%
  summarise(harris = sum(candidatevotes[cand == "harris"]), trump = sum(candidatevotes[cand == "trump"]), .groups = "drop") %>%
  mutate(certified = harris / (harris + trump))
nat_cert <- sum(bench$harris) / (sum(bench$harris) + sum(bench$trump))
stopifnot(nrow(bench) == 51)

# ---- Check 4a: weighted vs unweighted two-party share ----
des <- svydesign(ids = ~1, weights = ~vvweight_post, data = an)
nat_w <- svymean(~harris, des)
nat_u <- mean(an$harris); nat_u_se <- sd(an$harris) / sqrt(nrow(an))

by_state_w <- svyby(~harris, ~TS_state, des, svymean)
st <- an %>% group_by(TS_state) %>%
  summarise(n = n(), unweighted = mean(harris), unweighted_se = sd(harris) / sqrt(n()), .groups = "drop") %>%
  left_join(data.frame(TS_state = by_state_w$TS_state, weighted = by_state_w$harris, weighted_se = SE(by_state_w)), by = "TS_state") %>%
  left_join(bench %>% select(TS_state = state_po, certified), by = "TS_state") %>%
  mutate(err_weighted = weighted - certified, err_unweighted = unweighted - certified)

focus <- c("PA", "MI", "WI", "GA", "AZ", "NC", "NV", "CA", "TX", "FL")
nat_row <- data.frame(TS_state = "National", n = nrow(an), unweighted = nat_u, unweighted_se = nat_u_se,
                      weighted = coef(nat_w)[[1]], weighted_se = SE(nat_w)[[1]], certified = nat_cert,
                      err_weighted = coef(nat_w)[[1]] - nat_cert, err_unweighted = nat_u - nat_cert)
emit("## Check 4a: Harris share of the two-party presidential vote among validated voters",
     "Weighted = vvweight_post (svydesign(ids = ~1)); state = TS_state (state of the validated vote record).", "",
     md_table(bind_rows(nat_row, st %>% filter(TS_state %in% focus) %>% arrange(match(TS_state, focus))), 4), "",
     sprintf("- Certified national two-party Harris share (MEDSL, 51 units incl. DC): %.4f", nat_cert),
     sprintf("- Across all %d states in TS_state: mean |error| weighted = %.4f, unweighted = %.4f; mean signed error weighted = %.4f, unweighted = %.4f",
             sum(!is.na(st$certified)), mean(abs(st$err_weighted), na.rm = TRUE), mean(abs(st$err_unweighted), na.rm = TRUE),
             mean(st$err_weighted, na.rm = TRUE), mean(st$err_unweighted, na.rm = TRUE)),
     sprintf("- States where certified share is inside weighted estimate +/- 1.96 SE: %d of %d",
             sum(abs(st$err_weighted) <= 1.96 * st$weighted_se, na.rm = TRUE), sum(!is.na(st$certified))), "")

# ---- Check 4b: weighted logistic model of vote choice ----
fit <- svyglm(trump ~ age + female + ba_plus + race5 + urban, design = des, family = quasibinomial())
est <- coef(fit); se <- sqrt(diag(vcov(fit)))
emit("## Check 4b: survey-weighted logistic regression, trump ~ age + female + ba_plus + race5 + urban",
     "Population: validated 2024 general-election voters who reported a Harris or Trump vote; weights vvweight_post.", "",
     "```", capture.output(print(summary(fit))), "```", "",
     md_table(data.frame(term = names(est), estimate = est, se = se, odds_ratio = exp(est),
                         or_lo = exp(est - 1.96 * se), or_hi = exp(est + 1.96 * se)), 4), "",
     sprintf("- n used: %d", nrow(fit$model)), "")

writeLines(out, out_file)
cat(out, sep = "\n")
