# Calibration Moves the Error: The Education Gap in the 2024 Cooperative Election Study

Yinqi Zhao, Zhekai Liu, Ives Xue — University of Washington

Code, results and manuscripts for a study of how calibration weighting in a large opt-in panel affects comparisons between groups, applied to the gap in Trump support between voters without and with a four-year degree in the 2024 Cooperative Election Study (CES).

## Abstract
Large opt-in panels are calibrated to known vote totals but used mostly to compare groups. Calibrating to a total with a common odds factor keeps every log-odds difference, so it neither creates nor repairs the error in a comparison; it moves error between cells, and the error in a gap follows from how selection odds differ between the groups. In the 2024 CES (31,646 validated Harris or Trump voters), the gap under the official weights is 10.9 points and among White voters 16.0; other sources put them at 11.0 to 23.0 and 15.0 to 28.2, and the CES agrees with one of them, a voter-file model. Before any vote-based weighting, Trump voters are under-represented among both White graduates and White non-graduates against every source whose total is right; an excess of Trump voters among White graduates appears only after calibration. How selection differs by education is not identified by any total, and its sign changes with the source.

## Main results
| Quantity | Estimate (points) | 95% bootstrap interval |
|---|---|---|
| Education gap, official weights | 10.9 | 9.0 to 12.6 |
| Education gap among White voters, official weights | 16.0 | 14.0 to 17.7 |
| Education gap at the same age, gender, race/ethnicity and area type, supplied weight | 10.5 | 8.5 to 12.3 |

- **Other sources.** The gap ranges from 11.0 (White: 15.0) in Catalist's voter-file model to 23.0 (White: 28.2) in the ANES, and none is a gold standard. The ANES gap does not come from self-reported turnout or faulty recall: it is 23.0 among validated voters, and panel respondents' 2024 recall matches their 2020 reports.
- **Alternative targets.** Imposing each source's 2020 comparison on the CES gives gaps of 9.3 to 16.2 points. These follow the source's own 2024 gap across five sources (correlation 0.94) but fall short of it by 4.0 points on average, and they worsen racial comparisons.
- **Weighting without the 2024 vote.** An alternative weighting that uses no 2024 vote misses the certified result by 4.6 points but moves the adjusted gap by no more than 0.5 points.
- **Sensitivity to selection.** A ratio of 1.05 between the education groups in how far Trump voters are under-represented would move the adjusted gap by a full point, so the interval describes sampling variability only.
- **Known-answer checks.** Certified county returns constrain the individual gap only weakly.
- **Change since 2020.** The CES shows the gap narrowing by 4.7 points from 2020 to 2024, also in the unweighted data; Pew and Catalist show 1.0 and 0.0.

Full write-up of the analysis: [results/ces2024_main_analysis.md](results/ces2024_main_analysis.md).

## Manuscripts
| File | Content |
|---|---|
| [`paper/main.pdf`](paper/main.pdf) | Working paper (draft): the calibration result, comparison with external sources, selection before calibration, county and multi-year checks |
| [`final/final_report.pdf`](final/final_report.pdf) | Short report, *Education and the 2024 Presidential Vote in an Opt-in Panel*: the covariate-adjusted gap, a bootstrap that redoes the raking, model diagnostics and a sensitivity analysis to selection |
| [`slides/slides.pdf`](slides/slides.pdf), [`slides/slides_light.pdf`](slides/slides_light.pdf) | Presentation (dark and light versions) |

## Data
Raw data are not redistributed. Download them into `data/raw/` as described under Reproducing.

| Source | Use |
|---|---|
| Cooperative Election Study 2024 Common Content, Harvard Dataverse doi:10.7910/DVN/X11EP6 | Main sample (validated voters) |
| CES Cumulative Common Content 2006–2025, doi:10.7910/DVN/II2DB6 (V12, CC0) | 2020–2024 comparison |
| MIT Election Data and Science Lab presidential returns, doi:10.7910/DVN/42MVDX; county returns 2000–2024, doi:10.7910/DVN/VOQCHQ | Certified totals; county known-answer check |
| ACS 2023 1-year PUMS | Citizen voting-age population cells |
| ACS 2019–2023 county education tables | County known-answer check |
| CPS November 2024 Voting and Registration Supplement | Voter cells |
| ANES 2024 Time Series (with Vote Validation) and 2016–2020–2024 Panel | External benchmark; recall check |
| General Social Survey 2024 (Release 3a) | External benchmark |

## Reproducing
Scripts use R with `set.seed(507)` and run end to end from the repository root.

1. Download into `data/raw/ces2024/`: `CCES24_Common_OUTPUT_vv_topost_final.csv` and the guide from Harvard Dataverse doi:10.7910/DVN/X11EP6, and `1976-2024-president.csv` from doi:10.7910/DVN/42MVDX into `data/raw/ces2024/benchmark_medsl/`. The ACS 2023 tables are downloaded by the scripts.
2. External benchmarks, unzipped into their folders:
   - `data/raw/anes2024/`: `anes_timeseries_2024_csv_20260519.csv` and the Vote Validation file `anes_timeseries_2024_csv_VoterValidation.csv` from the ANES 2024 Time Series page (https://electionstudies.org/data-center/2024-time-series-study/; downloading requires accepting the ANES terms of use), and `anes_mergedfile_2016-2020-2024panel_20260519.csv` from https://electionstudies.org/data-center/2016-2020-2024-panel-merged-study/.
   - `data/raw/acs2023_pums/`: `psam_pusa.csv` and `psam_pusb.csv` from https://www2.census.gov/programs-surveys/acs/data/pums/2023/1-Year/csv_pus.zip.
   - `data/raw/cps2024_nov/`: `nov24pub.csv` from https://www2.census.gov/programs-surveys/cps/datasets/2024/supp/nov24pub.zip (documentation: https://www2.census.gov/programs-surveys/cps/techdocs/cpsnov24.pdf).
   - `data/raw/gss2024/2024/`: `GSS2024.dta` (Release 3a) from https://gss.norc.org.
   - `data/raw/ces_cumulative/`: `cumulative_2006-2025.rds` from the Cumulative CES Common Content, Harvard Dataverse doi:10.7910/DVN/II2DB6 (V12, CC0).
   - `data/raw/medsl_county2024/`: `countypres_2000-2024.tab` (tab-delimited) from MEDSL's County Presidential Election Returns 2000-2024, Harvard Dataverse doi:10.7910/DVN/VOQCHQ (the download asks for a guestbook entry). The county script downloads the ACS 2019-2023 county education table itself.
3. Working paper, in this order (bootstraps use up to 6 cores; times on an 8-core laptop): `Rscript R/external_benchmarks_2024.R` (about 3 minutes; writes the PUMS, CPS, ANES and GSS tables that the CES scripts read), `Rscript R/ces2024_main_analysis.R` (about 25 minutes), `Rscript R/ces2024_selection.R` (up to 30 minutes), `Rscript R/ces2024_weight_attribution.R` (about 3 minutes), `Rscript R/ces2024_county_truth.R` (about 15 minutes), `Rscript R/ces_multiyear_replication.R` (under a minute), then `Rscript R/paper_tables.R`, which writes every table in `paper/tables/`. Then in `paper/` run `pdflatex main`, `bibtex main`, then `pdflatex main` twice.
4. Short report (about 4 minutes; needs only step 1): `Rscript R/ces2024_course_analysis.R`, which sources `R/ces2024_setup_core.R` and records the R session in `results/ces2024_course_sessioninfo.txt`; then `Rscript -e 'rmarkdown::render("final/final_report.Rmd")'`.
5. Slides: `Rscript R/export_slides_data.R` (writes `slides/data/`), `python3 slides/make_figures.py` (matplotlib, pandas; writes `slides/figures/` and `slides/numbers.tex`), then in `slides/` run `latexmk -pdf slides.tex slides_light.tex`.

## Repository layout
```
R/          analysis scripts
data/raw/   downloaded data (not tracked)
results/    write-ups, raw outputs, results .rds, figures
paper/      working paper (LaTeX); tables generated by R/paper_tables.R
final/      short report (R Markdown)
slides/     presentation (LaTeX beamer + matplotlib figures)
proposal/, progress/   earlier write-ups (R Markdown)
```

## Citation
```bibtex
@unpublished{zhao2026calibration,
  author = {Zhao, Yinqi and Liu, Zhekai and Xue, Ives},
  title  = {Calibration Moves the Error: The Education Gap in the 2024 Cooperative Election Study},
  note   = {Working paper, University of Washington. https://github.com/Billyzhao007/stat507-ces2024-education-gap},
  year   = {2026}
}
```

## Acknowledgements
This work began in STAT 507, *Sampling Mechanisms and Implications for Statistical Analysis*, at the University of Washington (Autumn 2026), taught by Ema Perković.
