# Builds the reproducibility bundle for the final report: the scripts, the report source, the references, the results
# they produce and a README with the data sources and the commands. Raw data are not included.
# Run from the repo root after the analysis scripts: Rscript R/make_course_bundle.R
bundle <- "bundle/stat507_group16_bundle"
core <- c("R/ces2024_setup_core.R", "R/ces2024_estimators.R", "R/ces2024_course_analysis.R", "final/final_report.Rmd",
          "paper/references.bib", "results/ces2024_course_analysis_output.txt", "results/ces2024_course_analysis.rds",
          "results/ces2024_course_sessioninfo.txt", "results/figures/ces2024_course_binned_residuals.png")
# Section 6 checks on selection (phi): scripts, their outputs as we ran them, and two inputs made by scripts outside
# the bundle (results/external_benchmarks_2024.rds needs ANES and ACS PUMS microdata; see the README)
checks <- c("R/phi_evidence.R", "R/ces_multiyear_replication.R", "R/framework_A_tipping_prior.R",
            "R/framework_B_build.R", "R/framework_B_analysis.R", "R/framework_C_engagement.R", "R/framework_E_benchmark.R",
            "results/ces_multiyear.rds", "results/ces_multiyear_output.txt", "results/external_benchmarks_2024.rds",
            paste0("results/framework_", c("A", "B", "C", "E"), ".rds"),
            paste0("results/framework_", c("A", "B", "C", "E"), "_output.txt"),
            # Section 6 check on attrition between waves (first-wave vote preference), with the tables its setup reads
            "R/ces2024_setup.R", "R/ces2024_selection.R", "results/ces2024_selection.rds", "results/ces2024_selection_output.txt",
            "results/acs2023_pums_cvap_cells.csv", "results/cps2024_voter_cells.csv")
files <- c(core, checks)
stopifnot(file.exists(files))
unlink("bundle", recursive = TRUE)
for (f in files) {
  dir.create(file.path(bundle, dirname(f)), recursive = TRUE, showWarnings = FALSE)
  stopifnot(file.copy(f, file.path(bundle, f)))
}
dir.create(file.path(bundle, "data/raw/ces2024/benchmark_medsl"), recursive = TRUE)

readme <- c(
  "# Reproducibility bundle: Education and the 2024 Presidential Vote in an Opt-in Panel",
  "",
  "STAT 507, Autumn 2026, Group 16 (Billy Zhao, Zhekai Liu, Ives Xue).",
  "",
  "## Contents",
  "- `R/ces2024_setup_core.R`: population targets, the CES sample with recodes, raking.",
  "- `R/ces2024_estimators.R`: the model, the estimands, the sensitivity tilts and the recalibration of the supplied weight.",
  "- `R/ces2024_course_analysis.R`: every estimate, interval, diagnostic and sensitivity analysis in Sections 1-5 and",
  "  the voter-file coverage check of Section 6.",
  "- Section 6 checks on selection that differs by education (phi), one script each, summarized by `R/phi_evidence.R`",
  "  (Figure 2): `R/framework_A_tipping_prior.R` (tipping point, CES against Pew and Catalist 2012-2024, bias-adjusted",
  "  interval; input from `R/ces_multiyear_replication.R`), `R/framework_B_build.R` and `R/framework_B_analysis.R`",
  "  (certified precinct votes by ZIP area), `R/framework_C_engagement.R` (late responders, calibration on political",
  "  engagement), `R/framework_E_benchmark.R` (leave-one-out benchmarks of the weighting variables).",
  "- Section 6 check on attrition between the waves: `R/ces2024_selection.R` (first-wave vote preference against the",
  "  post-election wave), with `R/ces2024_setup.R`, which it sources. Besides the CES file it reads three tables that a",
  "  script outside the bundle made from the ANES, ACS PUMS and CPS microdata; they are included in `results/`.",
  "- `final/final_report.Rmd`: the report; it shows no code and reads its numbers from `results/`.",
  "- `paper/references.bib`: references used by the report.",
  "- `results/`: the output of every script as we ran it, and the R session of the main analysis.",
  "",
  "## Data (not included)",
  "Needed for Sections 1-5 and to render the report (free downloads from Harvard Dataverse):",
  "1. CES 2024 Common Content, doi:10.7910/DVN/X11EP6: put `CCES24_Common_OUTPUT_vv_topost_final.csv` in",
  "   `data/raw/ces2024/`.",
  "2. MIT Election Data and Science Lab, U.S. President 1976-2024, doi:10.7910/DVN/42MVDX: put",
  "   `1976-2024-president.csv` in `data/raw/ces2024/benchmark_medsl/`.",
  "",
  "The seven ACS 2023 one-year tables (B29001, B29002, B05003 and four race iterations) are downloaded from",
  "census.gov by the setup script on first run.",
  "",
  "Needed only to rerun the Section 6 checks (their outputs are in `results/`, so the report renders without them):",
  "3. Cumulative CES Common Content (Kuriwaki), doi:10.7910/DVN/II2DB6: `cumulative_2006-2025.rds` in",
  "   `data/raw/ces_cumulative/` (for `R/ces_multiyear_replication.R`).",
  "4. New York Times 2024 precinct results, https://github.com/nytimes/presidential-precinct-map-2024: the national",
  "   `precincts-with-results.topojson.gz` in `data/raw/nyt_precincts2024/`.",
  "5. Census TIGER cartographic boundaries, https://www2.census.gov/geo/tiger/: `GENZ2023/shp/cb_2023_us_bg_500k.zip`",
  "   and `GENZ2020/shp/cb_2020_us_zcta520_500k.zip` in `data/raw/tiger/`. The ACS 2019-2023 five-year tables B29002 and",
  "   B03002 and the HRSA ZIP-to-ZCTA crosswalk are downloaded by `R/framework_B_build.R`.",
  "6. CPS September 2023 Civic Engagement and Volunteering Supplement,",
  "   https://www2.census.gov/programs-surveys/cps/datasets/2023/supp/: `sep23pub.csv` and `sep23nrrep.csv` in",
  "   `data/raw/cps2023_sep/`.",
  "7. ANES 2024 Time Series (free with registration at https://electionstudies.org): the CSV release",
  "   `anes_timeseries_2024_csv_20260519.csv` and `anes_timeseries_2024_csv_VoterValidation.csv` in `data/raw/anes2024/`.",
  "   `results/external_benchmarks_2024.rds` (the ANES gap shown for comparison in `R/framework_B_analysis.R`) was made",
  "   from the ANES and ACS PUMS microdata by a script outside this bundle and is included as an input.",
  "",
  "## Running",
  "R with the packages `survey`, `readr`, `dplyr`, `rmarkdown` and `knitr` (and `sf` and `lme4` for the Section 6",
  "checks), plus a LaTeX installation for the PDF. From this folder:",
  "",
  "```",
  "Rscript R/ces2024_course_analysis.R",
  "Rscript -e 'rmarkdown::render(\"final/final_report.Rmd\")'",
  "```",
  "",
  "The first command takes about 7 minutes on 6 cores and rewrites the course outputs in `results/`; the second writes",
  "`final/final_report.pdf`. To rerun the Section 6 checks, in this order (about two hours in all on 2 cores; set",
  "`VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1` when several run at once):",
  "",
  "```",
  "Rscript R/ces_multiyear_replication.R",
  "Rscript R/framework_A_tipping_prior.R",
  "Rscript R/framework_B_build.R       # about 25 minutes",
  "Rscript R/framework_B_analysis.R    # about 25 minutes",
  "Rscript R/framework_C_engagement.R  # about 50 minutes",
  "Rscript R/framework_E_benchmark.R   # about 20 minutes",
  "Rscript R/ces2024_selection.R       # about 10 minutes; Section 6 attrition check",
  "```",
  "",
  "Randomness is fixed by `set.seed(507)` at the top of each script, with one seed per bootstrap replicate drawn from",
  "it, so the results do not depend on the number of cores. The only lines of the output files that change between",
  "runs are running times. The bootstraps use `parallel::mclapply`, which cannot fork on Windows and stops there when",
  "asked for more than one core; on Windows `R/ces2024_setup_core.R` replaces it with a serial version that keeps the",
  "random-number stream as a forked run would, so the results are the same, only several times slower.")
writeLines(readme, file.path(bundle, "README.md"))

old <- setwd("bundle")
zip_status <- utils::zip("stat507_group16_bundle.zip", "stat507_group16_bundle", flags = "-rq")
setwd(old)
stopifnot(zip_status == 0)
cat("Wrote bundle/stat507_group16_bundle.zip with", length(files) + 1, "files\n")
