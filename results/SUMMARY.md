# Dataset smoke test：汇总与推荐

运行日期：2026-10-21。R 4.6.1；survey 4.5、sandwich 3.1-3、lmtest 0.9-40、haven 2.5.5、readr 2.2.0、dplyr 1.2.1。
三个脚本都从仓库根目录用 `Rscript R/smoke_<dataset>.R` 端到端跑通，每个都不到 5 秒。详细结果见 `results/<dataset>_smoke.md`。

## 通过 / 不通过
| 检查 | A：GGL Social Pressure | B：GSS 2024 | C：CES 2024 + 官方结果 |
|---|---|---|---|
| 1 Access | 通过。原链接 404，数据已迁到 Yale Dataverse doi:10.60600/YU/CGMWNW（D001，CC0） | 通过。gss.norc.org 直接下载，无需注册 | 通过。CCES Dataverse（dataverse.harvard.edu/dataverse/cces）→ doi:10.7910/DVN/X11EP6（CC0） |
| 2 Units | 344,084 人 / 180,002 户（排除在随机化前已完成） | 3,986 人（3,309 基线 + 677 AmeriSpeak） | 60,000 → 31,834 名报告投 Harris/Trump 的验证投票者 |
| 3 缺失 | 全部 0% | 选用变量均 ≤3.2%；`modesequence` 16.98%（全部是 AmeriSpeak，按设计） | 目标总体内结果变量缺失 0.59%；全样本中的高缺失由设计造成，有文档说明 |
| 4 模型 | 能跑。Neighbors +8.1 个百分点（SE 0.34）；加协变量后 SE 降约 4%；平衡表全部 p > 0.37 | 能跑。svyglm，设计 df 64；`modesequence` 存在，除种族外平衡（p = 0.056） | 能跑。未加权 Harris 份额 57.0%，加权 49.1%，官方 49.25%；加权 logit 能跑 |
| 5 机制段落 | 已写（Dataverse 元数据） | 已写（Codebook p. 4–5, 10, 12, 39–43） | 已写（Guide p. 6, 10–21） |
| **结论** | **PASS** | **PASS** | **PASS** |

## 评分（1–5，基于本次 smoke test 的判断）
| 维度 | A | B | C |
|---|---|---|---|
| Stage 2 丰富度 | 3：只有 16 个变量，没有人口学之外的协变量 | 5：989 个变量，含 ISSP Digital Societies、ANES 等模块 | 4：694 个变量，州级样本量大，有验证投票记录 |
| Stage 3 设计运用 | 5：户级、按区组随机化，聚类 SE，协变量调整 | 5：strata/PSU/权重齐全，有嵌入的随机模式实验和随机题卷 | 4：只有权重，没有 strata/PSU；但"加权能否消除 opt-in 偏差"正好对应 L11 |
| 可解释性 | 5：ITT 效应可以直接作因果解释 | 4：描述性关联，结果变量（幸福感）比较平淡 | 4：有官方结果作为真值，但权重本身用了 2024 投票，加权估计和真值并不独立 |
| 重抽样诊断 | 5：区组内置换的随机化推断、按户的 cluster bootstrap | 3：每层 PSU 很少（df 64），没有 replicate weights；可做 WTSSPS / WTSSNRPS / _AS 的权重敏感性分析 | 5：权重敏感性（不加权 / commonpostweight / vvweight_post / 自建人口学 raking）、bootstrap |
| 展示亮点 | 4：经典的"邻居会看到你是否投票"信件 | 3：网络优先 vs 面访优先的模式实验 | 5：未加权偏差 +7.7 个百分点，加权后几乎消失（但要讲清楚原因） |
| **合计** | **22** | **20** | **22** |

## 课程限制核对（Canvas Final Project 页面）
三个数据集都不在禁用清单里（禁用清单：hibbs, kidiq, earnings, mesquite, wells, Bertrand–Mullainathan, roaches, Electric Company, coag, oats, smoke, ibd, FEV, LaLonde/Dehejia–Wahba, IHDP, api, nwtco, esoph, lung, newcomb）。而且三个都被该页列为推荐来源：
- A："get-out-the-vote experiments (Gerber and Green, Yale ISPS data archive)"（Randomized experiments, L7–9）
- B："the General Social Survey"（Probability surveys, L10–11；Missing data, L14）
- C："the Cooperative Election Study (Harvard Dataverse)"，以及 "the Cooperative Election Study's opt-in panel compared with ANES"（Non-probability samples, L11，"what reweighting can and cannot repair"）

三个都是公开文件，不需要 IRB 或 DUA。页面允许多组用同一数据集，只要问题不同；A、C 被点名推荐，撞题的可能性较大。

## 推荐
**首选 C（CES 2024），前提是组员愿意自己构造只用人口学变量的权重；否则选 A。B 排第三。**

理由：
- C 的机制对比最鲜明：opt-in 样本未加权时，全国两党份额偏向 Harris 7.7 个百分点，51 个州的平均绝对误差为 9.1 个百分点；加权后降到 1.8 个百分点。这正好对应 L11（opt-in 样本、抽样匹配、加权）。
- C 最大的问题也很清楚，而且可以转化成 Stage 3 的研究问题：CES 的权重已经按 2024 总统投票做了事后分层（Guide p. 17–18），所以加权后的吻合部分是构造出来的。proposal 里的估计量应该写成"只用人口学变量 raking 的权重能消除多少偏差"，这需要自己从 ACS 边际分布构造权重。这部分工作需要在 proposal 里写明。
- Canvas 对 L11 这一类的描述是 "The interest is in what reweighting can and cannot repair"，C 的设计正好回答这个问题；评分表的 Diagnostics 也点名接受 "a sensitivity analysis to weighting"。
- A 原来最大的风险（可能是课程数据集）已经排除，所以它升为备选：机制完全已知，Stage 2 最好写；参数少，"interpret every parameter" 最容易做到；随机化推断就是现成的重抽样检查。缺点是推断总体只是筛选过的实验样本，加协变量只带来约 4% 的 SE 下降。另外因为被点名推荐，可能有别的组选它，需要一个有区分度的问题，例如按过往投票分组的效应异质性。
- B 降为第三：设计完整，但每层 PSU 少（df 64），结果变量缺乏亮点，很多题目只在 2/3 的题卷中出现。它没有哪一项明显强于 A 或 C。

## C 的可行性测试（ACS raking，2026-10-21）
详见 `results/ces2024_raking_feasibility.md`。自己重新对选后样本中的公民做 raking，不用 2024 投票，比较全国 Harris 两党份额与认证结果（49.25%）的误差：

| 权重 | 全国误差 | 51 州平均绝对误差 |
|---|---|---|
| 不加权 | +7.6 | 9.0 |
| ACS 人口学（+ 州） | +10.1 | 11.1 |
| + 回忆的 2020 投票 | +4.6 | 6.1（州 × 2020 投票为 5.3） |
| CES 自带权重（含 2024 投票） | -0.4 | 1.8 |

单位为百分点。三层结论：人口学加权修不好（组内选择偏差）；加入 2020 投票能修好约 40%；剩余部分只有用 2024 投票本身才能消除。这正是对 "what reweighting can and cannot repair" 的清楚回答。技术上可行（公开数据，约 50 秒收敛），所以 C 仍是首选。

## 已解决
- **最终选定数据集 C（CES 2024）**（2026-10-26，Billy 确认）。A、B 不再推进。
- 课程数据集限制：已对照 Canvas 页面核实，见上文。
- C 的落地页：改用 Billy 提供的 https://dataverse.harvard.edu/dataverse/cces，已确认数据集属于这个 dataverse。
- C 的基准数据：MEDSL *U.S. President 1976–2024*（doi:10.7910/DVN/42MVDX，CC0，数据源为 House Clerk 官方统计）。
- A 的下载来源：原链接 404，改从 ISPS 官网指向的 Yale Dataverse 下载（同一个 D001，CC0）。

## 下一步
- 可选：与 ANES 2024 对比 2020→2024 的投票转移，用来拆分 raking 后剩余 +4.6 个百分点偏差的来源。需要 Billy 先把 ANES 2024 Time Series 下载到 `data/raw/anes2024/`。
