# Smoke test C：Cooperative Election Study 2024 Common Content，与 2024 年官方认证结果对比

脚本：`R/smoke_ces2024.R`（`set.seed(507)`，从仓库根目录运行）。完整原始输出：`results/ces2024_smoke_output.txt`。
文档引用：`CES_2024_GUIDE_vv.pdf`（下称 Guide，页码为页脚页码）、`CCES24_Common_pre.docx` / `CCES24_Common_post.docx`（问卷）。
结论：**PASS**（5 项检查全部完成），但有一个重要问题：权重本身按 2024 总统投票做了事后分层（见 Check 4a）。

## Check 1：Access
- 落地页：CCES Dataverse，https://dataverse.harvard.edu/dataverse/cces（IQSS, Harvard University / Tufts University）。Dataverse API 确认下面的数据集属于这个 dataverse。（SMOKE_TEST.md 里的 `https://cces.gov.harvard.edu` 在 2026-10-21 对非浏览器访问返回 403，所以改用 Billy 提供的这个 Dataverse 落地页。）
  - 数据集：**Cooperative Election Study Common Content, 2024**，https://doi.org/10.7910/DVN/X11EP6（V9.0）
  - 许可：**CC0 1.0**，无 guestbook，文件未受限，无需登录。
- 下载于 2026-10-21 13:13 PDT（问卷 docx 13:20）：

| 文件 | 大小（bytes） |
|---|---|
| CCES24_Common_OUTPUT_vv_topost_final.csv | 183,679,005 |
| CES_2024_GUIDE_vv.pdf | 1,162,260 |
| CCES24_Common_pre.docx / CCES24_Common_post.docx | 183,194 / 113,082 |

- **基准数据**：MIT Election Data and Science Lab，*U.S. President 1976–2024*，https://doi.org/10.7910/DVN/42MVDX（Harvard Dataverse，V10.1，CC0），文件 `1976-2024-president.csv`（514,108 bytes，2024 年各行 version = 2025-11-20），下载于 2026-10-21 13:21 PDT，存放在 `data/raw/ces2024/benchmark_medsl/`。MEDSL 的数据源是 Clerk of the U.S. House 发布的官方选举统计。同一候选人在多个政党线上的票数（如纽约）已按候选人姓名合并。
- 课程限制：CC0 公开数据，不需要 IRB 或 DUA。Canvas Final Project 页面的禁用清单里没有 CES，该页把它列为推荐来源两次："the Cooperative Election Study (Harvard Dataverse)"（Probability surveys 一节的列表），以及 Non-probability samples 一节的 "the Cooperative Election Study's opt-in panel compared with ANES"。

## Check 2：Units
- 60,000 行 × 694 列。分析单位：受访者（YouGov 在线 opt-in 样本，经抽样匹配和加权）。
- 完成选后问卷（`tookpost == 2`）：49,432
- 匹配到 TargetSmart 登记记录（`TS_voterstatus` 非缺失）：39,800
- 2024 年大选**经验证的投票者**（`TS_g2024` ∈ 1–6；7 = 未投票，NA = 未匹配；Guide p. 20–21）：36,448
  - 其中回答了 `CC24_410` 的：33,134；报告投给 Harris 或 Trump 的：31,834；都有 `vvweight_post`。**分析样本 n = 31,834**。
- 分析样本在 `vvweight_post` 下的 Kish 有效样本量约为 11,841（设计效应约 2.7）。

## Check 3：变量与缺失
真实变量名（来自 CSV 表头和 Guide Part III / 问卷编码）：`CC24_410`（选后总统投票：1 = Kamala Harris，2 = Donald Trump，3 = RFK Jr.，4 = Stein，5 = West，6 = Oliver，8 = Other，9 = Did not vote for President）、`TS_g2024`、`TS_voterstatus`、`TS_state`、`vvweight_post`、`vvweight`、`commonweight`、`commonpostweight`、`tookpost`、`inputstate`（州 FIPS）、`birthyr`、`gender4`（1 Man，2 Woman，3 Non-binary，4 Other）、`educ`（1 No HS … 5 4-year，6 Post-grad）、`race`（1 White，2 Black，3 Hispanic，4 Asian，5 Native American，6 Two or more，7 Other，8 Middle Eastern）、`urbancity`（1 City，2 Suburb，3 Town，4 Rural area，5 Other）。

- 结果变量：`trump = 1{CC24_410 == 2}`（仅限 Harris/Trump 选民）；两党份额估计用 `harris = 1 - trump`
- 预测变量：`age = 2024 - birthyr`、`female`、`ba_plus = 1{educ ∈ 5,6}`、`race5`（White/Black/Hispanic/Asian/Other）、`urban`（Suburb 为参照/City/Town/Rural）
- 设计变量：`vvweight_post`、`TS_state`、`TS_g2024`（没有 strata / PSU，这是 opt-in 样本）

| 变量 | % 缺失（全部 60,000） | % 缺失（选后样本 49,432） | % 缺失（选后样本中的验证投票者） |
|---|---|---|---|
| CC24_410 | 26.98 | 11.37 | 0.59 |
| TS_g2024 | 33.67 | 27.18 | 0.00 |
| vvweight_post | 40.01 | 27.18 | 0.00 |
| TS_state | 33.69 | 27.21 | 0.05 |
| birthyr / gender4 / educ / race / urbancity | 0.00 | 0.00 | 0.00 |

- 在全部行里，`CC24_410`、`TS_g2024`、`vvweight_post`、`TS_state` 超过 20% 缺失，原因都有文档说明，可以解释：这些变量按设计只对选后问卷完成者，或者匹配到选民档案的人有定义（Guide p. 17, 20）。在目标总体（选后样本中的验证投票者）内，结果变量缺失只有 0.59%。
- 有 554 人的 `gender4` 不是 Man/Woman，在 `female` 中设为 NA，模型的 n 因此是 31,507。

## Check 4a：加权与未加权估计对比官方结果
验证投票者中 Harris 的两党得票份额。加权：`svydesign(ids = ~1, weights = ~vvweight_post)`；州：`TS_state`（验证投票记录所在州）。

| 范围 | n | 未加权 | 未加权 SE | 加权 | 加权 SE | 官方结果 | 加权误差 | 未加权误差 |
|---|---|---|---|---|---|---|---|---|
| 全国 | 31,834 | 0.5698 | 0.0028 | 0.4914 | 0.0046 | 0.4925 | -0.0011 | +0.0773 |
| PA | 1,818 | 0.5462 | 0.0117 | 0.5056 | 0.0174 | 0.4914 | +0.0142 | +0.0548 |
| MI | 1,134 | 0.5970 | 0.0146 | 0.4752 | 0.0223 | 0.4928 | -0.0175 | +0.1042 |
| WI | 756 | 0.5926 | 0.0179 | 0.5067 | 0.0278 | 0.4956 | +0.0110 | +0.0970 |
| GA | 988 | 0.5648 | 0.0158 | 0.4535 | 0.0283 | 0.4890 | -0.0354 | +0.0758 |
| AZ | 851 | 0.4912 | 0.0171 | 0.4651 | 0.0291 | 0.4721 | -0.0070 | +0.0191 |
| NC | 1,033 | 0.5460 | 0.0155 | 0.4765 | 0.0263 | 0.4837 | -0.0072 | +0.0623 |
| NV | 357 | 0.6050 | 0.0259 | 0.5197 | 0.0451 | 0.4842 | +0.0355 | +0.1208 |
| CA | 2,418 | 0.6737 | 0.0095 | 0.6198 | 0.0172 | 0.6040 | +0.0158 | +0.0697 |
| TX | 2,211 | 0.5029 | 0.0106 | 0.4206 | 0.0186 | 0.4306 | -0.0100 | +0.0723 |
| FL | 2,404 | 0.5191 | 0.0102 | 0.4396 | 0.0172 | 0.4339 | +0.0057 | +0.0852 |

- 全部 51 个州（含 DC）：平均绝对误差加权 1.8 个百分点，未加权 9.1 个百分点；平均有符号误差加权 +0.3，未加权 +9.1（未加权样本系统性偏向 Harris）。
- 51 个州的官方结果全部落在加权估计 ±1.96 SE 内。
- **重要问题**：Guide p. 17 说权重"post-stratified by … 2020 Presidential vote choice, and 2024 Presidential vote choice as needed"，还按州和全州性选举做了事后分层；p. 18 也写明总统投票估计贴近 45 度线"is by design as presidential vote is used in the weighting process"。所以加权后与官方结果吻合，有一部分是构造出来的，不能当作独立验证。真正有信息量的是未加权的偏差（+7.7 个百分点），以及 Stage 3 用"不含投票选择"的权重重新做这个比较。
- SE 是在把权重视为固定、忽略匹配过程的前提下算的，只是近似值（Guide 的 Figure 1 用的是 √(p̂(1−p̂)/n_eff)，p. 19）。

## Check 4b：加权 logistic 模型
`svyglm(trump ~ age + female + ba_plus + race5 + urban, design, family = quasibinomial())`，n = 31,507。

| term | 估计 (logit) | SE | OR | 95% CI (OR) |
|---|---|---|---|---|
| (Intercept) | -0.216 | 0.100 | 0.806 | 0.663–0.980 |
| age（年） | 0.0148 | 0.0014 | 1.015 | 1.012–1.018 |
| female | -0.312 | 0.041 | 0.732 | 0.676–0.793 |
| ba_plus | -0.458 | 0.040 | 0.633 | 0.585–0.684 |
| race: Black | -1.844 | 0.122 | 0.158 | 0.125–0.201 |
| race: Hispanic | -0.551 | 0.103 | 0.576 | 0.471–0.706 |
| race: Asian | -0.747 | 0.132 | 0.474 | 0.366–0.614 |
| race: Other | -0.207 | 0.117 | 0.813 | 0.647–1.022 |
| urban: City | -0.341 | 0.055 | 0.711 | 0.639–0.791 |
| urban: Town | 0.188 | 0.061 | 1.206 | 1.071–1.358 |
| urban: Rural | 0.592 | 0.053 | 1.808 | 1.631–2.004 |

**解释**：在报告投给 Harris 或 Trump 的 2024 年经验证投票者中（用 `vvweight_post` 加权到登记选民），在年龄、性别、种族和居住地类型相同的条件下，拥有四年制及以上学历的人报告投给 Trump 的几率是无学历者的 **0.63 倍**（95% CI 0.59–0.68）。这是描述性关联，不是因果效应；而且样本是 opt-in 样本，区间只反映加权后的抽样变异，不包含匹配和自选择带来的偏差。

## Check 5：机制段落
2024 CES Common Content 由 60 个团队各购买 1,000 人的 YouGov 在线问卷组成，共 60,000 人；选前问卷在 10 月 1 日至 11 月 4 日实施，选后问卷在 11 月 6 日至 12 月 10 日实施（Guide p. 6）。这不是概率样本：YouGov 先从 2023 ACS 公民样本中分层抽出一个目标样本，并用 CPS 补上登记状态，然后从 YouGov、Dynata、Critical Mix、Prodege 等 opt-in 面板中，按登记状态 × 年龄 × 种族 × 性别 × 学历的加权欧氏距离，为目标样本中的每个人找最接近的受访者（78,247 份选前问卷参与匹配；Guide p. 11–16）。Guide 报告的 AAPOR RR3 为 0.339，cooperation rate 为 0.884（p. 10），但对于 opt-in 面板，这些比率的含义与概率抽样不同。权重分两步：先用 entropy balancing 对齐 2023 ACS 的人口学变量，再按年龄、性别、学历、种族、born-again、登记状态、2020 和 2024 总统投票选择以及州和全州性选举做事后分层，权重截尾在 15 并归一化到样本量；`vvweight_post` 针对匹配到登记记录且完成选后问卷的人，目标总体是登记选民（p. 16–17）。投票结果有两种测量：自报（`CC24_410`），以及 2025 年 6–7 月与 TargetSmart 选民档案匹配得到的验证投票记录（`TS_g2024`）；未匹配可能是因为没有登记，也可能是因为信息不全，此外还存在少量错误匹配，犹他州的匹配率尤其低（p. 20–21）。`TS_*` 和 `vvweight*` 的缺失是这种匹配设计的结果，不是条目无回应。

## 风险
- 权重已经用 2024 总统投票校准过，加权与官方结果的比较部分是循环论证；Stage 2/3 需要自己构造只用人口学变量的 raking 权重（需要 ACS 边际分布作为外部输入），比较才有意义。
- 没有 strata / PSU，推断依赖模型假设（给定匹配和加权变量后可忽略的选择），不是设计本身保证的。
- Canvas 建议的对照基准是 ANES，本次用的是官方认证结果。两种基准可以同时用：认证结果是总体真值，ANES 是概率样本，可以作为另一种参照。
