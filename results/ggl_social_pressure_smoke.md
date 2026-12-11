# Smoke test A：Gerber, Green & Larimer (2008) Social Pressure（ISPS D001）

脚本：`R/smoke_ggl_social_pressure.R`（`set.seed(507)`，从仓库根目录运行）。完整原始输出：`results/ggl_social_pressure_smoke_output.txt`。
结论：**PASS**（5 项检查全部完成）。课程限制见 Check 1 的待确认项。

## Check 1：Access
- SMOKE_TEST.md 列出的落地页 `https://isps.yale.edu/node/24838` 于 2026-10-21 返回 **HTTP 404**。ISPS 官网的 Research Data 页（`https://isps.yale.edu/research/research-data`）现在链接到 Yale Dataverse 上的 ISPS 档案，D001 已迁到那里：
  - 数据集页面：https://doi.org/10.60600/YU/CGMWNW（Yale Dataverse，ISPS otherId = D001，V2.0，2026-04-08 发布）
  - 许可：**CC0 1.0**，无 guestbook，无受限文件，无需登录或申请。
- 下载日期：2026-10-21（PDT 13:13），通过 Dataverse access API（`/api/access/datafile/<id>?format=original`）。

| 文件 | 大小（bytes） |
|---|---|
| GerberGreenLarimer_APSR_2008_social_pressure.dta（个人级） | 41,293,806 |
| GerberGreenLarimer_APSR_2008_social_pressure_household_level_stata_output.dta（户级） | 14,402,398 |
| GerberGreenLarimer_APSR_2008.R / _r_output.txt | 4,022 / 10,334 |
| GerberGreenLarimer_APSR_2008.do / .log | 1,509 / 16,130 |
| GerberGreenlarimer_APSR_2008_treatment_mailings.pdf | 807,568 |

- 课程限制：公开 CC0 数据，不需要 IRB 或 data-use agreement。Canvas Final Project 页面的禁用清单里没有 GGL，而且该页在 Randomized experiments 一节明确列出 "get-out-the-vote experiments (Gerber and Green, Yale ISPS data archive)" 作为推荐来源。页面允许多个组使用同一数据集，只要研究问题不同。

## Check 2：Units
- 分析单位：个人（registered voter），随机化单位：户（`hh_id`），区组：`cluster`（10,000 个 18 户的随机化 cell）。
- 行数 344,084 人；180,002 户，与文档一致。
- 各组户数：Control 99,999；Hawthorne 20,002；Civic Duty 20,001；Neighbors 20,000；Self 20,000（个人数分别为 191,243 / 38,204 / 38,218 / 38,201 / 38,218）。
- 文档记载的排除（2004 大选未投票者等）在**随机化之前**完成，文件里只有排除后的样本：`g2004` 的均值为 1.0000，确认排除已生效。没有需要额外执行的排除，排除后仍为 344,084 人 / 180,002 户。

## Check 3：变量与缺失
真实变量名（来自 `names()` 和 Stata 变量标签）：`sex`（0=male, 1=female）、`yob`、`g2000`、`g2002`、`g2004`、`p2000`、`p2002`、`p2004`（Voted in August 2004 Primary）、`treatment`（0=Control, 1=Hawthorne, 2=Civic Duty, 3=Neighbors, 4=Self）、`cluster`、`voted`（Voted in August 2006 Primary）、`hh_id`、`hh_size`、`numberofnames`、`p2004_mean`、`g2004_mean`。

- 结果变量：`voted`
- 预测变量：`treatment`、过往投票 `g2000 g2002 p2000 p2002 p2004`、`age = 2006 - yob`、`hh_size`
- 设计变量：`hh_id`（聚类），`cluster`（随机化区组）

所有选用变量缺失率都是 **0%**（表见输出文件），没有变量超过 20%。

### 平衡表（个人级均值；p 值为各组均值相等的 Wald 检验，按户聚类）
| covariate | Control | Hawthorne | Civic Duty | Neighbors | Self | joint p |
|---|---|---|---|---|---|---|
| g2000 | 0.8434 | 0.8444 | 0.8417 | 0.8417 | 0.8404 | 0.548 |
| g2002 | 0.8109 | 0.8130 | 0.8111 | 0.8113 | 0.8115 | 0.942 |
| p2000 | 0.2519 | 0.2504 | 0.2536 | 0.2512 | 0.2511 | 0.933 |
| p2002 | 0.3894 | 0.3943 | 0.3888 | 0.3866 | 0.3919 | 0.389 |
| p2004 | 0.4003 | 0.4032 | 0.3994 | 0.4067 | 0.4025 | 0.373 |
| age | 49.81 | 49.70 | 49.66 | 49.85 | 49.79 | 0.424 |
| hh_size | 2.184 | 2.180 | 2.189 | 2.188 | 2.181 | 0.859 |
| sex | 0.4989 | 0.4990 | 0.5002 | 0.5001 | 0.4996 | 0.874 |

没有证据表明存在不平衡，与随机分配一致。

## Check 4：模型
线性概率模型，`sandwich::vcovCL(cluster = ~hh_id)`（HC1）。

| term | Model 1 估计 | Model 1 SE | Model 2 估计 | Model 2 SE | SE 比值 (M2/M1) |
|---|---|---|---|---|---|
| Hawthorne | 0.0257 | 0.00326 | 0.0249 | 0.00313 | 0.960 |
| Civic Duty | 0.0179 | 0.00324 | 0.0182 | 0.00311 | 0.961 |
| Neighbors | 0.0813 | 0.00337 | 0.0805 | 0.00322 | 0.957 |
| Self | 0.0485 | 0.00330 | 0.0479 | 0.00317 | 0.960 |

- Model 1：`voted ~ arm`；截距（对照组投票率）= 0.2966。
- Model 2：在 Model 1 基础上加入 `g2000 + g2002 + p2000 + p2002 + p2004 + age + hh_size`。R² 从 0.0034 升到 0.0799。
- 精度收益：处理效应的 SE 约下降 4%（等价于有效样本量增加约 8–9%），点估计几乎不变，这正是在随机化实验中加入处理前协变量时应有的结果。
- 估计值与原文 Table 3 一致（Neighbors 8.1 个百分点）。

**解释**：在这一经过筛选的密歇根实验样本（344,084 名在 2004 年大选投过票的登记选民，不是全州选民的代表样本）中，被分配到 Neighbors 邮件的家庭里的选民，2006 年 8 月初选的投票概率比对照组**高 8.1 个百分点**（SE 0.34 个百分点，按户聚类；95% CI 7.5–8.8 个百分点）。因为处理是随机分配的，这可以解释为意向处理（intent-to-treat）的因果效应。

## Check 5：机制段落
（来源：Yale Dataverse D001 元数据中的 Sampling Procedure、Randomization Procedure、Treatment、Outcome Measures 字段，https://doi.org/10.60600/YU/CGMWNW；以及数据文件里的变量标签。）

样本取自密歇根州 Qualified Voter File（QVF），由政治顾问 Mark Grebner 按投票倾向中等的标准定向挑选；随机化之前，排除了以下人群：无法匹配有效 9 位 ZIP 的人、公寓比例超过 10% 的街区、地址少于 4 个（或选民少于 10 人）的街道、全户大概率缺席投票或大概率选择民主党初选的家庭、剩余户数不足 25 的投递路线，以及 2004 年大选未投票的人（视为已搬走或重复登记的“deadwood”）。180,002 户按 USPS 投递顺序排好后切成 10,000 个 18 户的 cell，在每个 cell 内按 1/1/2/2/3/3/4/4/c×10 的比例随机分配，所以这是以户为单位、按 cell 分区组的随机化（文件中的 `cluster`）。处理组的家庭在 2006 年 8 月初选前 11 天收到一封邮件（Civic Duty、Hawthorne、Self 或 Neighbors），对照组不收邮件。结果变量 `voted` 取自官方投票记录，不是自报，所以不存在问卷回应率或无回应问题；投递失败或邮件未被拆开的情况无法观测，因此估计量是 ITT。文件里的所有变量都没有缺失，也没有调查权重；推断总体是这一目标样本本身，而不是全体密歇根选民。

## 风险
- 推断总体是经过筛选的实验样本，外推到全体选民需要额外假设。
- Canvas 把它列为推荐来源，可能有别的组也选它，研究问题需要和他们区分开。
- 原始落地页已失效，proposal 里应引用新 DOI。
