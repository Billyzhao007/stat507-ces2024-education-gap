# Smoke test B：General Social Survey 2024（单年横截面，Release 3a）

脚本：`R/smoke_gss2024.R`（`set.seed(507)`，从仓库根目录运行）。完整原始输出：`results/gss2024_smoke_output.txt`。
文档引用：`GSS 2024 Codebook R3a.pdf`（下称 CB，页码为页眉 "CODEBOOK | n"）和 `GSS 2024 - Whats New R3a.pdf`（下称 WN），两份都在压缩包内。
结论：**PASS**（5 项检查全部完成）。

## Check 1：Access
- 落地页：https://gss.norc.org → Get the Data（https://gss.norc.org/get-the-data.html）→ Stata（https://gss.norc.org/get-the-data/stata.html）。
- 文件：`2024_stata.zip`，5,321,884 bytes，下载链接 `https://gss.norc.org/content/dam/gss/get-the-data/documents/stata/2024_stata.zip`，下载于 2026-10-21 13:12 PDT。解压后：`GSS2024.dta`（5,771,299 bytes）、Codebook R3a、What's New R3a、Release Variables R3a、Release Notes 7224 R3a。
- 没有登录、注册或勾选协议。条款页（https://gss.norc.org/terms-and-conditions.html）只要求"负责任地使用"并按格式引用，没有限制课堂使用。只有敏感/受限变量才需要申请，本项目用不到。没有使用 `gssr` 包。
- 课程限制：公开数据文件，不需要 IRB 或 DUA。Canvas Final Project 页面的禁用清单里没有 GSS，该页在 Probability surveys 和 Missing data 两节都把它列为推荐来源。

## Check 2：Units
- `GSS2024.dta`：3,986 行 × 989 列。分析单位：每个抽中住户内用 Kish 表（不按年龄排序）选出的一名成年受访者（CB p. 4–5, 12）。
- 抽样框（`sample`）：2020 NORC National Frame 3,309 例 + 2024 AmeriSpeak 少数族裔补充样本 677 例 = 3,986，与文档一致（WN p. 3）。
- 题卷（`ballot`）：a 1,341 / b 1,294 / c 1,351。
- `wtssnrps_as` 对全部 3,986 例都不缺失，总和缩放为 3,986，范围 0.0013–12.32；仅由权重带来的 Kish 设计效应约为 2.15。
- 方差设计变量：`vstrat` 68 个层，`vpsu` 每层内 PSU 编号（取值 1、2、4、6）。
- 没有文档要求的排除。模型完整个案为 3,746 例。

## Check 3：变量与缺失
真实变量名（来自 `names()` 和 Stata 标签）：`happy`（General happiness）、`age`（89 = "89 or older"）、`sex`、`degree`、`race`、`wtssnrps_as`、`wtssnrps`、`vstrat`（Variance stratum）、`vpsu`（Variance primary sampling unit）、`modesequence`（INITIAL MODE OF CONTACT FOR RESPONDENT）、`mode`、`sample`、`ballot`。

- 结果变量：`very_happy = 1{happy == "very happy"}`（0 = pretty happy / not too happy）
- 预测变量：`age`（年）、`female = 1{sex == "female"}`、`ba_plus = 1{degree ∈ bachelor's, graduate}`、`race`（white 为参照 / black / other）
- 设计变量：`wtssnrps_as`、`vstrat`、`vpsu`；模式实验：`modesequence`、`mode`

| 变量 | % 缺失（全部 3,986 例） |
|---|---|
| happy | 0.80 |
| age | 3.19 |
| female（sex） | 0.75 |
| ba_plus（degree） | 0.18 |
| race | 2.01 |
| wtssnrps_as / vstrat / vpsu / mode | 0.00 |
| modesequence | 16.98 |

- 没有变量超过 20% 缺失。`modesequence` 的 16.98% 全部来自 677 个 AmeriSpeak 个案（它们没有参加模式实验，编码为 iap）；在 3,309 个基线个案中缺失率为 0%。
- 注意：很多 GSS 题目只在 3 套题卷中的 2 套出现，会产生约 33% 的结构性缺失（例如 `cappun` 36.9%、`gunlaw` 33.9%、`grass` 78.4%、`trust` 76.3%）。所以这里选 `happy`，它在所有题卷都有。

## Check 4：模型
`svydesign(ids = ~vpsu, strata = ~vstrat, weights = ~wtssnrps_as, nest = TRUE)`，lonely PSU 设为 `adjust`（对应 CB p. 57 的 Stata 示例 `svyset [pweight=wtssnrps], strata(vstrat) psu(vpsu) singleunit(scaled)`）。`svyglm(very_happy ~ age + female + ba_plus + race, family = quasibinomial())`，n = 3,746，设计自由度 64。

| term | 估计 (logit) | SE | OR | 95% CI (OR) | 未加权估计 | 未加权 SE |
|---|---|---|---|---|---|---|
| (Intercept) | -1.637 | 0.187 | 0.195 | 0.134–0.283 | -1.662 | 0.145 |
| age | 0.0072 | 0.0035 | 1.0073 | 1.0002–1.0144 | 0.0051 | 0.0024 |
| female | 0.019 | 0.099 | 1.019 | 0.837–1.241 | 0.056 | 0.083 |
| ba_plus | 0.155 | 0.102 | 1.167 | 0.951–1.432 | 0.142 | 0.085 |
| race: black | -0.130 | 0.131 | 0.878 | 0.675–1.141 | -0.258 | 0.111 |
| race: other | 0.054 | 0.167 | 1.056 | 0.757–1.473 | -0.087 | 0.117 |

- 加权 P(very happy) = 0.230（SE 0.011）；未加权 0.202。
- 设计校正后的 SE 比未加权 GLM 大约 1.2–1.45 倍，与权重带来的设计效应（约 2.15）同一量级。

**解释**：在 2024 年居住在非机构住房中的美国成年人里（用 WTSSNRPS_AS 加权，设计自由度 64），控制性别、学历和种族后，年龄每增加 10 岁，自报"very happy"的几率（odds）约高 7.5%（logit 系数 0.0072/年，OR 每年 1.0073，95% CI 1.0002–1.0144）。这是描述性的关联，不是因果效应，而且区间下限几乎贴着 1。

### 模式分配实验
- `modesequence` 存在，取值 "in-person first"（1,511 名受访者）和 "web-first"（1,798 名），只对 3,309 个基线个案有定义。
- 随机分配的单位是**地址**，而且是有意的不等比例：Web-First 9,869 个地址、FTF-First 4,031 个地址；加权回应率 44.81% vs 44.24%（CB p. 39–40, Table 6）。所以受访者人数不同是设计造成的，不是不平衡。
- 由于分配后发生了无回应，下面检查的是**受访者构成**是否平衡（权重 WTSSNRPS，依据 CB p. 40 脚注 15）：

| 协变量 | 未加权 in-person | 未加权 web | 加权 in-person | 加权 web | 设计检验 p |
|---|---|---|---|---|---|
| age | 50.71 | 50.08 | 48.40 | 47.71 | 0.404 |
| female | 0.550 | 0.558 | 0.498 | 0.514 | 0.479 |
| ba_plus | 0.361 | 0.362 | 0.338 | 0.336 | 0.922 |
| race（white / black / other） | 0.693 / 0.182 / 0.126 | 0.711 / 0.172 / 0.117 | 0.677 / 0.141 / 0.182 | 0.725 / 0.134 / 0.141 | 0.056（Rao-Scott） |

- 年龄、性别、学历平衡；种族边缘显著（p = 0.056），主要是加权后 "other" 的比例（18.2% vs 14.1%）。这和 CB p. 10 的结论（两种模式序列在人口构成上相似）大体一致，但种族这一项在 Stage 2 值得留意。
- 完成模式明显受分配影响：in-person-first 组 49% 当面完成（738/1,511），web-first 组 65% 网上完成（1,175/1,798）。加权 P(very happy)：in-person first 0.214，web-first 0.245（p = 0.130）。

## Check 5：机制段落
2024 GSS 的目标总体是居住在非机构住房中的 18 岁及以上美国成年人（CB p. 4）。基线样本是从 NORC 2020 National Sampling Frame 抽取的等概率多阶段整群样本：第一阶段在 74 个 National Frame Areas 中按规模成比例抽样（其中 20 个必选），第二阶段抽 400 个 tract / block group，第三阶段以等概率抽住户，再用 Kish 表在户内选一名成年人（CB p. 39, p. 4–5）。13,900 个地址被随机分到 Web-First（9,869）或 FTF-First（4,031）两种模式序列，Web-First 的无回应者按 20.5%/30.7%/40.9% 的比率二次抽样进入面访（CB p. 39–41）。基线的加权回应率为 44.6%（AAPOR RR3）；677 个 AmeriSpeak 补充个案来自另一个概率面板，累计回应率只有 3.5%，合并后为 37.7%（CB p. 5）。结果变量 `happy` 是自报问卷题目，按模式不同由访员读题或受访者在网上自填，GSS 提醒不要单独分析某一种模式（WN p. 7）。权重 WTSSNRPS_AS 依次处理了选择概率、二次抽样、资格不明、按 NFA 的无回应调整、户内选择概率，最后按 8 个变量向 Census 总量 raking；raking 变量的缺失先用 hot-deck 插补（CB p. 41–43）。条目层面的缺失（don't know、no answer、skipped on web、iap）以 tagged NA 的形式出现在文件里，本分析中做列表删除，删除比例较小（约 6%）。

## 风险
- 回应率 44.6%（合并 37.7%），权重主要用于无回应和 raking 调整，模型依赖"给定权重变量后随机无回应"的假设。
- `vpsu` 只是层内编号；每层 PSU 数较少，设计自由度只有 64。
- 很多感兴趣的题目只在部分题卷出现，结构性缺失约 33%（题卷是随机分配的，可以解释，但会减少样本）。
