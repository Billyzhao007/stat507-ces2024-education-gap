# Feasibility test for C: rake CES 2024 post-wave citizens to ACS 2023 citizen voting-age population (CVAP)
# margins using demographics and state only (no vote choice, past vote or registration), then compare the
# Harris two-party share among validated voters with certified results.
# Run from the repo root: Rscript R/ces2024_raking_feasibility.R
set.seed(507)
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(survey)
})

raw_dir <- "data/raw/ces2024"
acs_dir <- file.path(raw_dir, "acs2023")
acs_url <- "https://www2.census.gov/programs-surveys/acs/summary_file/2023/table-based-SF/data/1YRData"
out_file <- "results/ces2024_raking_feasibility_output.txt"
dir.create("results", showWarnings = FALSE)

md_table <- function(df, digits = 4) {
  df[] <- lapply(df, function(x) if (is.numeric(x)) format(round(x, digits), big.mark = ",") else as.character(x))
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}

out <- character()
emit <- function(...) out <<- c(out, ...)

# ---- ACS 2023 1-year CVAP margins (table-based summary files; the Census API now requires a key) ----
tables <- c("b29001", "b29002", "b05003", "b05003h", "b05003i", "b05003b", "b05003d")
dir.create(acs_dir, recursive = TRUE, showWarnings = FALSE)
for (t in tables) {
  f <- file.path(acs_dir, sprintf("acsdt1y2023-%s.dat", t))
  if (!file.exists(f)) download.file(sprintf("%s/acsdt1y2023-%s.dat", acs_url, t), f, quiet = TRUE, mode = "wb")
}
acs <- function(t) read_delim(file.path(acs_dir, sprintf("acsdt1y2023-%s.dat", t)), delim = "|",
                              col_types = cols(GEO_ID = "c", .default = "d"), progress = FALSE)
us <- function(t) acs(t) %>% filter(GEO_ID == "0100000US")
cit18 <- function(t) paste0(toupper(t), "_E", c("009", "011", "020", "022"))  # male/female 18+, native + naturalized

age <- us("b29001"); edu <- us("b29002"); sex <- us("b05003")
race <- sapply(c(Hispanic = "b05003i", White = "b05003h", Black = "b05003b", Asian = "b05003d"),
               function(t) sum(unlist(us(t)[cit18(t)])))
total <- sum(unlist(sex[cit18("b05003")]))
stopifnot(abs(total - age$B29001_E001) / total < 1e-3)
fips <- read_csv(file.path(raw_dir, "benchmark_medsl", "1976-2024-president.csv"), show_col_types = FALSE) %>%
  distinct(state_fips, state_po)
st <- acs("b29001") %>% filter(grepl("^0400000US", GEO_ID)) %>%
  mutate(state_fips = as.numeric(sub("0400000US", "", GEO_ID))) %>%
  inner_join(fips, by = "state_fips")
stopifnot(nrow(st) == 51)
margins <- bind_rows(
  data.frame(margin = "age4", level = c("18-29", "30-44", "45-64", "65+"), count = unlist(age[sprintf("B29001_E%03d", 2:5)])),
  data.frame(margin = "educ6", level = c("No HS", "No HS", "HS", "Some college", "2-year", "4-year", "Post-grad"),
             count = unlist(edu[sprintf("B29002_E%03d", 2:8)])),
  data.frame(margin = "sex", level = c("Male", "Male", "Female", "Female"), count = unlist(sex[cit18("b05003")])),
  # Black alone and Asian alone include Hispanic Black / Asian, so "Other" is slightly understated
  data.frame(margin = "race5", level = names(race), count = race),
  data.frame(margin = "race5", level = "Other", count = total - sum(race)),
  data.frame(margin = "state", level = st$state_po, count = st$B29001_E001)
) %>% group_by(margin, level) %>% summarise(count = sum(count), .groups = "drop")

# ---- 2020 presidential vote targets: MEDSL 2020 votes over 2023 CVAP, remainder = did not vote ----
# Treats every 2020 voter as still an adult citizen in 2023 (ignores deaths and emigration since Nov 2020);
# the voter_scale argument below is the sensitivity check for that.
medsl <- read_csv(file.path(raw_dir, "benchmark_medsl", "1976-2024-president.csv"), show_col_types = FALSE, progress = FALSE)
v20 <- medsl %>%
  filter(year == 2020) %>%
  group_by(state_po) %>%
  summarise(Biden = sum(candidatevotes[grepl("BIDEN", candidate)]), Trump = sum(candidatevotes[grepl("TRUMP", candidate)]),
            total = max(totalvotes), .groups = "drop") %>%
  mutate(Other = total - Biden - Trump) %>%
  inner_join(st %>% select(state_po, cvap = B29001_E001), by = "state_po")
stopifnot(nrow(v20) == 51, all(v20$Other >= 0), all(v20$cvap > v20$total))

# ---- CES post-wave citizens ----
ces <- read_csv(file.path(raw_dir, "CCES24_Common_OUTPUT_vv_topost_final.csv"),
                col_select = c(caseid, tookpost, cit1, inputstate, TS_state, TS_g2024, CC24_410, vvweight_post,
                               commonpostweight, birthyr, gender4, educ, race, hispanic, presvote20post),
                show_col_types = FALSE, progress = FALSE)
fips <- medsl %>% distinct(inputstate = state_fips, state = state_po)

# presvote20post: 1 Biden, 2 Trump, 3 Jorgensen, 4 Hawkins, 5 Other, 6 Did not vote for President (incl. too young)
s <- ces %>%
  filter(tookpost == 2, cit1 == 1, gender4 %in% 1:2, !is.na(presvote20post)) %>%
  left_join(fips, by = "inputstate") %>%
  mutate(age = 2024 - birthyr,
         age4 = cut(age, c(17, 29, 44, 64, Inf), labels = c("18-29", "30-44", "45-64", "65+")),
         sex = ifelse(gender4 == 1, "Male", "Female"),
         educ6 = c("No HS", "HS", "Some college", "2-year", "4-year", "Post-grad")[educ],
         race5 = case_when(race == 3 | hispanic == 1 ~ "Hispanic", race == 1 ~ "White", race == 2 ~ "Black",
                           race == 4 ~ "Asian", TRUE ~ "Other"),
         validated_voter = !is.na(TS_g2024) & TS_g2024 %in% 1:6,
         two_party = CC24_410 %in% 1:2,
         harris = ifelse(two_party, as.numeric(CC24_410 == 1), NA),
         vote20 = c("Biden", "Trump", "Other", "Other", "Other", "Did not vote")[presvote20post],
         state_vote20 = paste(state, vote20, sep = ":"))
stopifnot(!anyNA(s[, c("age4", "sex", "educ6", "race5", "state", "vote20")]))

pop_vote20 <- function(voter_scale = 1) {
  v <- colSums(v20[, c("Biden", "Trump", "Other")]) * voter_scale
  cvap <- sum(v20$cvap)
  data.frame(vote20 = c(names(v), "Did not vote"), Freq = c(v, cvap - sum(v)) / cvap * nrow(s))
}
pop_state_vote20 <- function() {
  long <- bind_rows(lapply(c("Biden", "Trump", "Other"), function(k) data.frame(state = v20$state_po, vote20 = k, n = v20[[k]])),
                    data.frame(state = v20$state_po, vote20 = "Did not vote", n = v20$cvap - v20$total))
  data.frame(state_vote20 = paste(long$state, long$vote20, sep = ":"), Freq = long$n / sum(v20$cvap) * nrow(s))
}
missing_cells <- setdiff(pop_state_vote20()$state_vote20, unique(s$state_vote20))
stopifnot(length(missing_cells) == 0)

# population margins scaled to the sample size, in the format survey::rake expects
pop <- function(m) {
  p <- margins %>% filter(margin == m) %>% mutate(Freq = count / sum(count) * nrow(s))
  setNames(data.frame(p$level, p$Freq), c(m, "Freq"))
}
compare_margin <- function(m) {
  p <- pop(m)
  smp <- as.data.frame(table(s[[m]]) / nrow(s)); names(smp) <- c(m, "ces_unweighted")
  data.frame(margin = m, level = p[[m]], acs_cvap = p$Freq / nrow(s)) %>%
    left_join(smp %>% rename(level = 1), by = "level")
}

emit("## ACS 2023 CVAP margins vs unweighted CES post-wave citizens", "",
     sprintf("- Raking sample: post-wave respondents (tookpost == 2) who are citizens (cit1 == 1), answered Man/Woman and presvote20post: n = %s",
             format(nrow(s), big.mark = ",")), "",
     md_table(bind_rows(lapply(c("age4", "sex", "educ6", "race5"), compare_margin)), 4), "",
     "Recalled 2020 presidential vote (target = MEDSL 2020 votes / ACS 2023 CVAP):", "",
     md_table(pop_vote20() %>% mutate(target = Freq / nrow(s)) %>% select(-Freq) %>%
                left_join(as.data.frame(prop.table(table(vote20 = s$vote20)), responseName = "ces_unweighted"), by = "vote20"), 4), "")

# ---- Weighting variants ----
d0 <- svydesign(ids = ~1, weights = ~1, data = s)
ctrl <- list(maxit = 100, epsilon = 1e-6)
d_demo <- rake(d0, list(~age4, ~sex, ~educ6, ~race5), list(pop("age4"), pop("sex"), pop("educ6"), pop("race5")), control = ctrl)
d_demo_st <- rake(d0, list(~age4, ~sex, ~educ6, ~race5, ~state),
                  list(pop("age4"), pop("sex"), pop("educ6"), pop("race5"), pop("state")), control = ctrl)
d_v20 <- rake(d0, list(~age4, ~sex, ~educ6, ~race5, ~state, ~vote20),
              list(pop("age4"), pop("sex"), pop("educ6"), pop("race5"), pop("state"), pop_vote20()), control = ctrl)
# sensitivity: assume 5% of 2020 voters are no longer in the 2023 adult-citizen population (an assumed value, not sourced)
d_v20_s95 <- rake(d0, list(~age4, ~sex, ~educ6, ~race5, ~state, ~vote20),
                  list(pop("age4"), pop("sex"), pop("educ6"), pop("race5"), pop("state"), pop_vote20(0.95)), control = ctrl)
d_stv20 <- rake(d0, list(~age4, ~sex, ~educ6, ~race5, ~state_vote20),
                list(pop("age4"), pop("sex"), pop("educ6"), pop("race5"), pop_state_vote20()), control = ctrl)
wsum <- function(name, w) data.frame(weights = name, min = min(w), median = median(w), max = max(w),
                                     kish_deff = 1 + var(w) / mean(w)^2)
emit("## Raked weights (scaled to mean 1, untrimmed)", "",
     md_table(bind_rows(wsum("demo", weights(d_demo) / mean(weights(d_demo))),
                        wsum("demo + state", weights(d_demo_st) / mean(weights(d_demo_st))),
                        wsum("demo + state + vote2020", weights(d_v20) / mean(weights(d_v20))),
                        wsum("demo + state + vote2020 (voters x0.95)", weights(d_v20_s95) / mean(weights(d_v20_s95))),
                        wsum("demo + state x vote2020", weights(d_stv20) / mean(weights(d_stv20)))), 3), "")

# ---- Benchmark ----
bench <- medsl %>%
  filter(year == 2024) %>%
  mutate(cand = case_when(grepl("HARRIS", candidate) ~ "harris", grepl("TRUMP", candidate) ~ "trump")) %>%
  filter(!is.na(cand)) %>%
  group_by(state_po) %>%
  summarise(harris = sum(candidatevotes[cand == "harris"]), trump = sum(candidatevotes[cand == "trump"]), .groups = "drop") %>%
  mutate(certified = harris / (harris + trump))
nat_cert <- sum(bench$harris) / (sum(bench$harris) + sum(bench$trump))

# ---- Harris two-party share among validated voters (domain estimate) ----
# subset() of a raked design keeps out-of-domain rows with zero weight, so their NA outcomes need na.rm
in_domain <- quote(validated_voter & two_party)
designs <- list(
  "unweighted" = d0,
  "demo raking (age, sex, educ, race)" = d_demo,
  "demo + state raking" = d_demo_st,
  "demo + state + vote2020" = d_v20,
  "demo + state + vote2020 (voters x0.95)" = d_v20_s95,
  "demo + state x vote2020" = d_stv20,
  "CES vvweight_post (uses 2020/2024 vote)" = svydesign(ids = ~1, weights = ~vvweight_post,
                                                         data = s %>% filter(!is.na(vvweight_post)))
)
nat <- bind_rows(lapply(names(designs), function(nm) {
  dd <- subset(designs[[nm]], eval(in_domain))
  m <- svymean(~harris, dd, na.rm = TRUE)
  data.frame(weights = nm, n = sum(weights(dd) > 0), estimate = coef(m)[[1]], se = SE(m)[[1]], error = coef(m)[[1]] - nat_cert)
}))
states <- bind_rows(lapply(names(designs), function(nm) {
  dd <- subset(designs[[nm]], eval(in_domain) & !is.na(TS_state))
  b <- svyby(~harris, ~TS_state, dd, svymean, na.rm = TRUE)
  data.frame(weights = nm, TS_state = b$TS_state, estimate = b$harris, se = SE(b))
})) %>% left_join(bench %>% select(TS_state = state_po, certified), by = "TS_state") %>%
  mutate(error = estimate - certified)
st_sum <- states %>% group_by(weights) %>%
  summarise(states = n(), mean_abs_error = mean(abs(error)), mean_signed_error = mean(error),
            covered_95 = sum(abs(error) <= 1.96 * se), .groups = "drop") %>%
  arrange(match(weights, names(designs)))

focus <- c("PA", "MI", "WI", "GA", "AZ", "NC", "NV")
swing <- do.call(rbind, lapply(focus, function(st) {
  r <- states %>% filter(TS_state == st)
  data.frame(state = st, certified = r$certified[1], t(setNames(r$estimate, r$weights)), check.names = FALSE)
}))

emit(sprintf("## National: Harris two-party share among validated voters (certified = %.4f)", nat_cert), "",
     md_table(nat, 4), "",
     "## All 51 states (TS_state)", "", md_table(st_sum, 4), "",
     "## Swing states: estimates by weighting variant", "", md_table(swing, 3), "")

# ---- Where the remaining bias sits under demo + state + vote2020 ----
dd <- subset(d_v20, validated_voter & two_party)
lv <- c("Biden", "Trump", "Other", "Did not vote")
by_v20 <- data.frame(vote20 = lv,
                     harris_share = coef(svyby(~harris, ~vote20, dd, svymean, na.rm = TRUE))[lv],
                     share_of_2024_voters = coef(svymean(~vote20, dd))[paste0("vote20", lv)])
votes24 <- medsl %>% filter(year == 2024) %>% distinct(state_po, totalvotes) %>% pull(totalvotes) %>% sum()
emit("## Diagnostic: 2024 validated two-party voters by recalled 2020 vote (demo + state + vote2020 weights)", "",
     md_table(by_v20, 3), "",
     sprintf("- Weighted share of adult citizens who are validated 2024 voters: %.3f", sum(weights(d_v20)[s$validated_voter]) / sum(weights(d_v20))),
     sprintf("- Actual 2024 presidential ballots / ACS 2023 CVAP: %s / %s = %.3f", format(votes24, big.mark = ","),
             format(sum(v20$cvap), big.mark = ","), votes24 / sum(v20$cvap)), "")

writeLines(out, out_file)
cat(out, sep = "\n")
