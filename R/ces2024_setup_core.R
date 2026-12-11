# Core setup for the CES 2024 analyses: ACS 2023 CVAP margins, certified 2020 and 2024 results, the CES post-wave
# adult-citizen sample with recodes, and raking. Needs only the CES file, the MEDSL state returns and the ACS tables
# it downloads itself. Sourced by R/ces2024_setup.R and by the course-scope analysis; run from the repo root.
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(survey)
})

# The bootstraps call parallel::mclapply(), which forks. On Windows it cannot fork and stops with an error whenever
# mc.cores > 1, so there it is replaced by a serial version. A forked run leaves this session's random-number stream
# untouched (each replicate sets its own seed in the child), so the serial version restores the stream afterwards;
# seeds drawn after a bootstrap are then the same on every system, and so are the results.
if (.Platform$OS.type == "windows") {
  mclapply <- function(X, FUN, ..., mc.cores = 1L, mc.preschedule = TRUE) {
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
      on.exit(assign(".Random.seed", seed, envir = globalenv()))
    }
    lapply(X, FUN, ...)
  }
}

raw_dir <- "data/raw/ces2024"
acs_dir <- file.path(raw_dir, "acs2023")
acs_url <- "https://www2.census.gov/programs-surveys/acs/summary_file/2023/table-based-SF/data/1YRData"

# ---- Population targets: ACS 2023 1-year CVAP margins and certified 2020 vote (as in ces2024_raking_feasibility.R) ----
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
prop <- function(x) x / sum(x)

medsl <- read_csv(file.path(raw_dir, "benchmark_medsl", "1976-2024-president.csv"), show_col_types = FALSE, progress = FALSE)
fips <- medsl %>% distinct(state_fips, state_po)
age <- us("b29001"); edu <- us("b29002"); sexm <- us("b05003")
race <- sapply(c(Hispanic = "b05003i", White = "b05003h", Black = "b05003b", Asian = "b05003d"),
               function(t) sum(unlist(us(t)[cit18(t)])))
total <- sum(unlist(sexm[cit18("b05003")]))
stopifnot(abs(total - age$B29001_E001) / total < 1e-3)
st <- acs("b29001") %>% filter(grepl("^0400000US", GEO_ID)) %>%
  mutate(state_fips = as.numeric(sub("0400000US", "", GEO_ID))) %>%
  inner_join(fips, by = "state_fips")
stopifnot(nrow(st) == 51)

targets_demo <- list(
  age4 = prop(setNames(unlist(age[sprintf("B29001_E%03d", 2:5)]), c("18-29", "30-44", "45-64", "65+"))),
  sex = prop(c(Male = sum(unlist(sexm[cit18("b05003")[1:2]])), Female = sum(unlist(sexm[cit18("b05003")[3:4]])))),
  educ6 = prop(tapply(unlist(edu[sprintf("B29002_E%03d", 2:8)]),
                      c("No HS", "No HS", "HS", "Some college", "2-year", "4-year", "Post-grad"), sum)),
  # Black alone and Asian alone include Hispanic Black / Asian, so "Other" is slightly understated
  race5 = prop(c(race, Other = total - sum(race))),
  state = prop(setNames(st$B29001_E001, st$state_po))
)
# 2020 votes over 2023 CVAP, remainder = did not vote; treats every 2020 voter as still an adult citizen in 2023
v20 <- medsl %>% filter(year == 2020) %>% group_by(state_po) %>%
  summarise(Biden = sum(candidatevotes[grepl("BIDEN", candidate)]), Trump = sum(candidatevotes[grepl("TRUMP", candidate)]),
            total = max(totalvotes), .groups = "drop")
votes20 <- c(Biden = sum(v20$Biden), Trump = sum(v20$Trump), Other = sum(v20$total) - sum(v20$Biden) - sum(v20$Trump))
cvap <- sum(st$B29001_E001)
targets_v20 <- c(targets_demo, list(vote20 = c(votes20, "Did not vote" = cvap - sum(votes20)) / cvap))

# certified 2024 result
b24 <- medsl %>% filter(year == 2024) %>%
  summarise(harris = sum(candidatevotes[grepl("HARRIS", candidate)]), trump = sum(candidatevotes[grepl("TRUMP", candidate)]))
cert_harris <- b24$harris / (b24$harris + b24$trump)

# ---- CES 2024: post-wave adult citizens (the raking sample) ----
ces <- read_csv(file.path(raw_dir, "CCES24_Common_OUTPUT_vv_topost_final.csv"),
                col_select = c(caseid, tookpost, cit1, inputstate, TS_g2024, CC24_410, vvweight_post, commonpostweight,
                               birthyr, gender4, educ, race, hispanic, presvote20post, urbancity, pew_bornagain,
                               countyfips, pid7, page_presvote20post_timing, CC24_401),
                show_col_types = FALSE, progress = FALSE)

# Codes (CES Guide Part III, checked against the frequency counts there): CC24_410 1 Harris, 2 Trump, 3-8 others,
# 9 did not vote for president; TS_g2024 1-6 voted, 7 did not vote, NA no voter-file match; educ 1 No HS ... 4 2-year,
# 5 4-year, 6 Post-grad; urbancity 1 City, 2 Suburb, 3 Town, 4 Rural area, 5 Other; presvote20post 1 Biden, 2 Trump,
# 3-5 others, 6 did not vote; pew_bornagain 1 Yes, 2 No; pid7 1 strong Democrat ... 4 independent ... 7 strong
# Republican, 8 not sure; CC24_401 5 definitely voted. presvote20post is not a post-2024 item: "post" refers to the 2020
# election, it is filled for those who skipped the 2024 post wave, and its 2024 pre-wave page timing is 0 for most.
# Confirmed by the CES team (B. Schaffner, personal communication, 2026-11-11): timing 0 = YouGov panel profile,
# collected soon after the 2020 election; positive timing = recruited from another panel and asked in the 2024 survey.
s <- ces %>%
  filter(tookpost == 2, cit1 == 1, gender4 %in% 1:2, !is.na(presvote20post)) %>%
  left_join(fips %>% rename(inputstate = state_fips, state = state_po), by = "inputstate") %>%
  mutate(age = 2024 - birthyr,
         age10 = (age - 50) / 10,
         age4 = as.character(cut(age, c(17, 29, 44, 64, Inf), labels = c("18-29", "30-44", "45-64", "65+"))),
         sex = ifelse(gender4 == 1, "Male", "Female"),
         female = as.integer(gender4 == 2),
         educ6 = c("No HS", "HS", "Some college", "2-year", "4-year", "Post-grad")[educ],
         no_degree = as.integer(educ <= 4),
         race5 = case_when(race == 3 | hispanic == 1 ~ "Hispanic", race == 1 ~ "White", race == 2 ~ "Black",
                           race == 4 ~ "Asian", TRUE ~ "Other"),
         cell = paste(no_degree, race5, age4, sex),
         edu_race = paste(no_degree, race5),
         urban = factor(c("City", "Suburb", "Town", "Rural", NA)[urbancity], levels = c("Suburb", "City", "Town", "Rural")),
         vote20 = c("Biden", "Trump", "Other", "Other", "Other", "Did not vote")[presvote20post],
         vote20_3 = ifelse(vote20 %in% c("Biden", "Trump"), vote20, "Other or did not vote"),
         v20_edu = paste0(no_degree, "|", vote20_3),
         v20_edu_white = paste0(no_degree, " ", ifelse(race5 == "White", "White", "Not White"), "|", vote20_3),
         v20_white_only = ifelse(race5 == "White", v20_edu_white, "Not White"),
         rep_id = ifelse(pid7 %in% c(1:3, 5:7), as.integer(pid7 >= 5), NA),
         recall_trump = ifelse(vote20 %in% c("Biden", "Trump"), as.integer(vote20 == "Trump"), NA),
         born_again = ifelse(is.na(pew_bornagain), "Missing", c("Yes", "No")[pew_bornagain]),
         validated_voter = TS_g2024 %in% 1:6,
         two_party = CC24_410 %in% 1:2,
         trump = ifelse(two_party, as.integer(CC24_410 == 2), NA),
         domain = validated_voter & two_party)
s$race5 <- factor(s$race5, levels = c("White", "Black", "Hispanic", "Asian", "Other"))
s$age4 <- factor(s$age4, levels = c("45-64", "18-29", "30-44", "65+"))
stopifnot(!anyNA(s[, c("age4", "sex", "educ6", "race5", "state", "vote20")]), !anyNA(s$vvweight_post[s$domain]))

# ---- Weighting ----
wmean <- function(x, w) sum(w * x) / sum(w)

# Raking by iterative proportional fitting: equals survey::rake at convergence and is fast enough to bootstrap
rake_ipf <- function(d, targets, w = rep(1, nrow(d)), maxit = 1000, tol = 1e-9) {
  idx <- lapply(names(targets), function(v) match(as.character(d[[v]]), names(targets[[v]])))
  stopifnot(!anyNA(unlist(idx)), all(abs(vapply(targets, sum, 0) - 1) < 1e-12))
  for (it in seq_len(maxit)) {
    for (k in seq_along(idx)) {
      tot <- rowsum(w, idx[[k]])[, 1]
      stopifnot(length(tot) == length(targets[[k]]))   # every level must be present in the sample
      w <- w * (targets[[k]] * sum(w) / tot)[idx[[k]]]
    }
    gap <- max(vapply(seq_along(idx), function(k) max(abs(rowsum(w, idx[[k]])[, 1] / sum(w) - targets[[k]])), 0))
    if (gap < tol) return(w / mean(w))
  }
  stop("raking did not converge")
}
