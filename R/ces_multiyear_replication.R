# Does the 2024 pattern recur? The education gap among validated two-party voters in the CES of 2012, 2016, 2020 and
# 2024 under the official weights and unweighted, against Pew's validated voters (2016-2024, on one basis) and Catalist
# (2012-2024). Uses the Cumulative CES Common Content (Kuriwaki, Harvard Dataverse doi:10.7910/DVN/II2DB6, V12, CC0).
# Run from the repo root: Rscript R/ces_multiyear_replication.R   (under a minute; no random numbers are used)
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
})

out_file <- "results/ces_multiyear_output.txt"
rds_file <- "results/ces_multiyear.rds"
md_table <- function(df, digits = 4) {
  df[] <- lapply(df, function(x) if (is.numeric(x)) format(round(x, digits), big.mark = ",") else as.character(x))
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}

# Cumulative file guide: vv_turnout_gvm "Voted"; voted_pres_party "Democratic", "Republican"; educ "4-Year", "Post-Grad"
# are the degree holders; race_h is race with any-part Hispanic counted as Hispanic. vvweight_post exists from 2018 on;
# weight_post is the official post-wave weight in every year used here.
years <- c(2012, 2016, 2020, 2024)
cum <- readRDS("data/raw/ces_cumulative/cumulative_2006-2025.rds") %>%
  filter(year %in% years) %>%
  transmute(year, tookpost = as.character(haven::as_factor(tookpost)),
            voted = as.character(haven::as_factor(vv_turnout_gvm)) == "Voted",
            party = as.character(haven::as_factor(voted_pres_party)),
            degree = as.character(haven::as_factor(educ)) %in% c("4-Year", "Post-Grad"),
            educ_known = !is.na(educ),
            white = as.character(haven::as_factor(race_h)) == "White",
            weight_post = as.numeric(weight_post), vvweight_post = as.numeric(vvweight_post)) %>%
  filter(voted %in% TRUE, party %in% c("Democratic", "Republican"), educ_known) %>%
  mutate(rep = as.integer(party == "Republican"), official = ifelse(!is.na(vvweight_post) & year >= 2018, vvweight_post, weight_post))

medsl <- read_csv("data/raw/ces2024/benchmark_medsl/1976-2024-president.csv", show_col_types = FALSE, progress = FALSE)
certified <- medsl %>% filter(year %in% years, party_simplified %in% c("DEMOCRAT", "REPUBLICAN")) %>%
  group_by(year, party_simplified) %>% summarise(v = sum(candidatevotes), .groups = "drop") %>%
  group_by(year) %>% summarise(certified_rep = v[party_simplified == "REPUBLICAN"] / sum(v), .groups = "drop")

# linearized se of a weighted mean, treating the weights as fixed
wmean_se <- function(y, w) {
  m <- sum(w * y) / sum(w)
  c(m, sqrt(sum((w * (y - m))^2)) / sum(w))
}
cell_stats <- function(d, w) {
  ok <- !is.na(d[[w]]) & d[[w]] > 0
  d <- d[ok, ]; wt <- d[[w]]
  one <- function(i) wmean_se(d$rep[i], wt[i])
  nd <- one(!d$degree); dg <- one(d$degree); wn <- one(!d$degree & d$white); wd <- one(d$degree & d$white)
  data.frame(n = nrow(d), rep_share = sum(wt * d$rep) / sum(wt),
             t_no_degree = nd[1], t_degree = dg[1], gap = nd[1] - dg[1], gap_se = sqrt(nd[2]^2 + dg[2]^2),
             t_white_no_degree = wn[1], t_white_degree = wd[1], gap_white = wn[1] - wd[1], gap_white_se = sqrt(wn[2]^2 + wd[2]^2))
}
cum$unweighted <- 1
ces <- bind_rows(lapply(years, function(y) bind_rows(
  mutate(cell_stats(cum[cum$year == y, ], "official"), year = y, weight = "official", .before = 1),
  mutate(cell_stats(cum[cum$year == y, ], "unweighted"), year = y, weight = "unweighted", .before = 1)))) %>%
  left_join(certified, by = "year")

# Pew 2024 report p. 28, one basis for all three years (% Democratic candidate, % Trump), as two-party shares; Catalist,
# What Happened in 2024, Table 1, two-way Democratic support.
two_party <- function(d, r) r / (d + r)
pew <- data.frame(year = c(2016, 2020, 2024),
                  t_no_degree = two_party(c(43, 45, 42), c(50, 53, 56)), t_degree = two_party(c(57, 61, 57), c(36, 37, 41)),
                  t_white_no_degree = two_party(c(28, 33, 35), c(64, 65, 64)), t_white_degree = two_party(c(55, 57, 55), c(38, 42, 43)))
catalist <- data.frame(year = years, t_no_degree = 1 - c(51, 49, 48, 45) / 100, t_degree = 1 - c(54, 56, 59, 56) / 100,
                       t_white_no_degree = 1 - c(40, 36, 38, 36) / 100, t_white_degree = 1 - c(47, 49, 54, 51) / 100)
bench <- bind_rows(Pew = pew, Catalist = catalist, .id = "source") %>%
  mutate(gap = t_no_degree - t_degree, gap_white = t_white_no_degree - t_white_degree)

official <- ces %>% filter(weight == "official") %>% select(year, ces_gap = gap, ces_gap_se = gap_se, ces_gap_white = gap_white, ces_gap_white_se = gap_white_se)
compare <- bench %>% select(source, year, gap, gap_white) %>% left_join(official, by = "year") %>%
  mutate(ces_minus_bench = ces_gap - gap, ces_minus_bench_white = ces_gap_white - gap_white)

# Before any weighting: how far the raw panel is from each source, by White cell, and the implied selection odds ratio
# for a Republican vote (source odds over raw-panel odds; above 1 means Republican voters are under-represented)
odds <- function(p) p / (1 - p)
raw <- ces %>% filter(weight == "unweighted") %>% select(year, raw_wd = t_white_degree, raw_wn = t_white_no_degree)
selection <- bench %>% inner_join(raw, by = "year") %>%
  transmute(source, year, source_white_degree = t_white_degree, raw_white_degree = raw_wd, source_white_no_degree = t_white_no_degree, raw_white_no_degree = raw_wn,
            error_degree = raw_wd - t_white_degree, error_no_degree = raw_wn - t_white_no_degree,
            odds_ratio_degree = odds(t_white_degree) / odds(raw_wd), odds_ratio_no_degree = odds(t_white_no_degree) / odds(raw_wn))

out <- c("# CES 2012-2024 against Pew and Catalist: education gap among validated two-party voters", "",
         "## CES (cumulative file): official weights and unweighted; se treat the weights as fixed", "", md_table(ces), "",
         "## Pew and Catalist", "", md_table(bench), "",
         "## CES official weights minus each source (gap and White gap)", "", md_table(compare), "",
         "## Raw panel against each source among White voters; odds ratio above 1: Republican voters under-represented", "", md_table(selection), "")
writeLines(out, out_file)
saveRDS(list(ces = ces, bench = bench, compare = compare, selection = selection), rds_file)
cat(out, sep = "\n")
