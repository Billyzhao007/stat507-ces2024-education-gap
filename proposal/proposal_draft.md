# STAT 507 Final Project Proposal (draft)

**Group:** [Member 1], [Member 2], [Member 3] (roster entry: [done / not yet])
**Dataset:** Cooperative Election Study 2024 Common Content (CES), benchmarked against certified 2024 presidential results

## 1. Research question and estimand
Among people who voted in the 2024 U.S. presidential election and chose Harris or Trump, how much more likely were voters without a four-year college degree to vote for Trump than voters with one, holding age, sex, race/ethnicity and urbanicity fixed? The estimand is the **average predictive comparison**: the average, over the target population, of Pr(Trump | no degree, x) − Pr(Trump | degree, x), from a logistic model of vote choice. The target population is 2024 voters who voted for Harris or Trump.

Because the CES is an opt-in sample, the estimate depends on how it is weighted. We use one population quantity whose true value is known, Harris's share of the two-party vote (certified: 49.25%), to judge each weighting scheme before trusting it for the estimand.

## 2. Data source and access
CES 2024 Common Content, Harvard Dataverse, doi:10.7910/DVN/X11EP6 (V9.0, CC0; file `CCES24_Common_OUTPUT_vv_topost_final.csv`). Downloaded on Oct 21, 2026 and loaded in R: 60,000 respondents. The analysis sample is 31,834 respondents who are validated 2024 voters (TargetSmart voter-file match, `TS_g2024`) and reported a Harris or Trump vote in the post-election wave.
- **Outcome:** `CC24_410`, self-reported presidential vote (Trump = 1, Harris = 0).
- **Predictors:** `educ` (four-year degree or more), `birthyr` (age), `gender4`, `race`/`hispanic`, `urbancity`.
- **Design variables:** the CES weight `vvweight_post`, plus our own raking weights.
- **Benchmarks:** MEDSL *U.S. President 1976–2024* (doi:10.7910/DVN/42MVDX; certified state returns); ACS 2023 1-year citizen voting-age population tables (B29001, B29002, B05003).

## 3. First pass at the sampling mechanism
YouGov interviewed members of opt-in internet panels (YouGov, Dynata, Critical Mix, Prodege): it drew a stratified target sample from the 2023 ACS citizen population and matched each target to the nearest panelist on registration, age, race, gender and education. The pre-election wave ran Oct 1–Nov 4 and the post-election wave Nov 6–Dec 10, 2024 (CES Guide pp. 6, 11–16). Units therefore entered by self-selection into a panel and then by matching, not by probability sampling. The reported AAPOR RR3 of 0.339 (p. 10) does not have its probability-sample meaning. Turnout is validated against the TargetSmart voter file; respondents who are unregistered or could not be matched have no record (pp. 20–21). The CES weights rake to demographics, state, and 2020 and 2024 presidential vote (p. 17). This is the **non-probability, reweighted sample** mechanism of Lecture 11.

**Threat to validity already observed:** selection into the panel is related to politics *within* demographic cells. Unweighted, the CES overstates Harris's national two-party share by 7.6 points. Raking our own weights to ACS demographics and state makes the error *larger* (+10.1). Adding recalled 2020 vote reduces it to +4.6, and only the CES weights, which use the 2024 vote itself, remove it. An estimate of the education gap is credible only to the extent that the weights that fix the benchmark also fix the education gap, which we can argue for but not check directly.

**Planned sensitivity analysis:** estimate the education gap under four weightings (none, demographic raking, + 2020 vote, CES `vvweight_post`), with bootstrap intervals.

## 4. Group and logistics
[Member A]: data access, cleaning and the raking weights. [Member B]: sampling-mechanism write-up and limitations. [Member C]: modeling, diagnostics and the bootstrap. Everyone: writing and slides.
