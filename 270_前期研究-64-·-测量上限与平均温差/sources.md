# 证据、取数和可复查位置

第 64 项　·　2026 年 12 月 31 日　·　以下均为公开研究的二次使用

## 主资料

Fricke 等，[High-throughput developability assessment of 181 untagged VHH single-domain antibodies](https://doi.org/10.1080/19420862.2026.2755649)，2026。[PDF 第 6–7 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC13772841.1/PMC13772841.1.pdf#page=6)说明量程到 95°C，未观测到聚集时记为 95°C，并报告两列的秩相关显示值 0.29。论文已经给出了弱正相关和分布图。本次另问如何在缺失位置未知时，确定配对平均温差的方向。

- [原图 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC13772841.1/KMAB_A_2755649_F0003_OC.webp)的 G、H 两格。按横轴和柱顶标记直接复读，并与此前专题 11 的柱数核对。[分箱输入](source/hist.csv)每行是箱左端、右端和条数。熔解温度覆盖 45 至 90°C，聚集记录覆盖 35 至 100°C。85 至 95°C 两格空，95 至 100°C 一格有 81 条。按量程，主分析将这一档视为记录值 95。原文未提供证据把这 81 条逐一分成实际恰好检出和未检出。
- [补表原件](https://pmc-oa-opendata.s3.amazonaws.com/PMC13772841.1/KMAB_A_2755649_SM0535.xlsx)，工作表 S1，第 45 至 70 行。L、M、O 和 R、S、U 为两侧的记录数、平均值、标准差，转录为[互补组表](source/splits.csv)。每行只用两组之和，不跨行相加。分组依据不参与本次研究。[图 4 与正文](https://pmc.ncbi.nlm.nih.gov/articles/PMC13772841/#f0004)解释了每个类别与其余类别比较的口径。
- [五行中位数](source/medians.csv)来自同一表第 45、47、49、62、68 行的 L、N、R、T 列。作为额外的顺序约束在更正公式后选用，未用其余行的中位数。号数是电子表格原行数。导出小数保留源值的有效位。
- 13 种划分分别重建总体，两列总和跨分组的最大差异均小于 0.000000001°C，平方和均小于 0.00000001°C²。改按总体标准差解释，平方和极差分别达 106.46 与 419.21°C²。因此用样本标准差。各组的重复分割只作一致性核验。
- 没有取得全体逐行的原始配对表和精确的相关计算行号。未从显示的显著性数值反推有效样本量。若作者采用不同评分子集或在作图前后做过不同聚合，需要重算。[口径敏感性](stress.csv)只覆盖表中列明的变化。

## 外部对照

[匿名读数](source/external.csv)只取两列温度和相邻的 ± 数字。每个来源单独按原表行序记录。x 是熔解温度，y 是聚集相关温度，dx、dy 是原表的 ± 栏。空白表示缺少对应数值。原文的重复测量不会重复计为样品。下列比较不假设不同研究的仪器或定义完全一致。

|代号|可查位置|取数约定|
|---|---|---|
|N|Narykina 等，2025，[表 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC11845643/#Tab2)、[结果](https://pmc.ncbi.nlm.nih.gov/articles/PMC11845643/#Sec19)、[原文](https://doi.org/10.1186/s41181-025-00331-0)|六行最后两列，两项 NA。表注及正文说明两项在 95°C 以下未见聚集。保留 NA，另算 95 截断情景。|
|W|Wagner 等，2023，[正文与图 1D](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2023.1264179/full)、[原图](https://pmc-oa-opendata.s3.amazonaws.com/PMC10757926.1/fimmu-14-1264179-g001.jpg)|14 行中 1 项数值、13 项 n.a.。正文只确认 12 项无聚集且给出约略的温度范围。把未确认身份放宽至 13 种，约略范围不作硬阈值。这会放宽结果区间。|
|Y|Yonehara 等，2023 年卷期，[表 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC9852558/#tbl2)、[原文](https://doi.org/10.1016/j.jbc.2022.102804)|表 2 的七行均有 Tm 与 Tagg266，取原数字。仅作无缺失实例，不能检验封顶处理。|

Fricke 和 Narykina 的初步边际计算在[计划](plan.md)前已知。Wagner 和 Yonehara 按能否查到双列和上限说明选择。未做穷尽式系统综述。详细的更正和扩展见[记录](extension.md)。

## 原始文件标识

下表给出本地核对所用公开文件的 SHA-256。包内只附所需数字，不附原论文或含其他生物信息的文档。来源网页可能更新。

|资料|SHA-256|
|---|---|
|Fricke 补表|0b19085e4ed1640ebaa74103c66c48b9190889f50371a081f179d0308aef8edc|
|图 3|6d3a688b74e5af72f6b9968ec683d412a36ed1ae246bccec230e37b1375adbc4|
|Fricke XML|102dc0f5d15f1fba90cad1693fdfeae5e8e10382176c76f270ba4021c1e0fd07|
|Narykina XML|1b378b1931cd5906c9afb310c1068262bf213f74952b1816bbae311eda5de39a|
|Wagner XML|b85e1c0dc909082b389927f2c48507d93f8804e1f519dd4914628dc23e5a4579|
|Wagner 图 1|2ad1f30c015196e0cd7d807198191ffdd85b5b8c660656718a489c2e1de441cb|
|Yonehara XML|579a5086293cf3817a3652537e49eae864db3b1ebdb84ca6f16da4241d94b8ad|
