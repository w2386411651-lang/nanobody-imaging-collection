# 三次读数的来源与核查范围

2026 年 12 月 29 日。下列六篇论文用于核查一个统计问题。每组有三个数时，仅凭均值和标准差，能否确定两组之间九次交叉比较的方向？九次比较共享六个数。每篇论文的重复单位以对应图注为准。

## 能核对逐次读数的四篇论文

| 论文与公开原表 | 本项取数范围 | 重复与可比性 |
|---|---|---|
| [Hu 等，2025](https://doi.org/10.1038/s42003-025-09222-1) · [图 2D](https://pmc.ncbi.nlm.nih.gov/articles/PMC12749753/#Fig2) · [图 3D](https://pmc.ncbi.nlm.nih.gov/articles/PMC12749753/#Fig3) · [原表 XLSX](https://pmc-oa-opendata.s3.amazonaws.com/PMC12749753.1/42003_2025_9222_MOESM4_ESM.xlsx) | 图 2D 两表各取第 2–12 行，A 列为横轴，B–AE 每三列一组。图 3D 同行取 B–D、E–G、M–O、R–T，横轴依次为 A、A、L、Q。排除对照和缺失。 | 两个 D 面板均注明三次独立实验。相邻面板的五次不适用。各列具体实验编号未核实。 |
| [Kabir 等，2026](https://doi.org/10.1038/s41467-026-80055-0) · [图 2C](https://pmc.ncbi.nlm.nih.gov/articles/PMC13855957/#Fig2) · [图 4C–E](https://pmc.ncbi.nlm.nih.gov/articles/PMC13855957/#Fig4) · [原表 XLSX](https://pmc-oa-opendata.s3.amazonaws.com/PMC13855957.1/41467_2026_80055_MOESM4_ESM.xlsx) | A 列为横轴。图 2C 取第 5–15 行 B–J，图 4C、4D、4E 分别取第 6–16 行 B–G，每三列一组。 | 图注注明三次生物学重复。图 2C 跨检测对象，只作数学对照。图 4 各面板分开分析。跨图有重复数据，另按完整六数去重。 |
| [Liu 等，2026](https://doi.org/10.1038/s42003-026-10706-x) · [图 2G–J](https://pmc.ncbi.nlm.nih.gov/articles/PMC13834217/#Fig2) · [原表 XLSX](https://pmc-oa-opendata.s3.amazonaws.com/PMC13834217.1/42003_2026_10706_MOESM3_ESM.xlsx) | 前两组为第 8–15、20–26 行，横轴 F，读数 G–I、M–O、S–U。第三组为第 31–37 行，横轴 G，读数 H–J、N–P、T–V。按三个编号块分别比较。 | 图注称三次独立生物学实验。块内三列只能确认为表内重复，无法逐列对应生物批次。S15–U15 的三值均值与原表摘要不符，按三值重算，并标记 `reported_two` 供排除复核。 |
| [Barykina 等，2024](https://doi.org/10.1038/s41467-024-51857-x) · [图 1c、1e、1f](https://pmc.ncbi.nlm.nih.gov/articles/PMC11379940/#Fig1) · [原表 XLSX](https://pmc-oa-opendata.s3.amazonaws.com/PMC11379940.1/41467_2024_51857_MOESM15_ESM.xlsx) | 三张表均取第 5–7 行。图 1c 取 D–S，每两列一组。图 1e、1f 各取 D–L，每三列一组。 | 三行有实验编号，按编号配对的结果另报。不同通道分开，同条件跨组 74 对，组内跨条件 26 对。图 1e 的 F7 存储值为 1444870，格式显示为日期，与图示范围不协调。保留存储值，另排除涉及 F 列的比较，未用图形反推值替换。 |

图 1e 另核对了[原文 PDF 第 3 页](https://www.nature.com/articles/s41467-024-51857-x.pdf#page=3)。按[图表核查记录](figure_check.csv)的读图范围，九列中八列的三值均值与柱顶相容，仅 F 列不相容。该差异不足以确定其原因或 F7 应取的值。

## 只能检验摘要相容范围的两篇论文

- [Dal Maso 等，2025，图 1A](https://pmc.ncbi.nlm.nih.gov/articles/PMC12117155/#Fig1) · [论文](https://doi.org/10.1038/s41467-025-60134-4) · [Zenodo 记录](https://zenodo.org/records/11084812) · [原表 XLSX](https://zenodo.org/records/11084812/files/DalMaso_et_al_Fig1A.xlsx?download=1)。图注明确三次独立实验，误差条为标准差。档案说明称为原始数据，实际附件 `Feuil1` 只给均值和标为 Error 的列。第 18–37 行共 20 组，C 与 I、E 与 K 分别给出两系列均值与标准差，各有 190 对。D 与 J、F 与 L 的背景系列另列。未纳入第 16、17 行对照。无法核对实际逐次胜数。
- [Cheng 等，2019，图 7b](https://pmc.ncbi.nlm.nih.gov/articles/PMC6747709/#ijms-20-04187-f007) · [论文](https://doi.org/10.3390/ijms20174187) · [出版方原图 PNG](https://mdpi-res.com/ijms/ijms-20-04187/article_deploy/html/images/ijms-20-04187-g007.png)。图注给出三次重复的均值和标准差，未明确独立生物批次。沿用第 52 项记录的柱顶和上下端帽，只计六个数值位置，排除最右类别对照。原光密度均值与标准差均允许读图误差，主范围为各 ±2 像素，另核 ±5 像素。没有使用归一化比值的误差或推定逐次读数。

## 复核入口

[单元格索引](source/groups.csv)列出 432 组三次读数和 80 组已发表摘要，分别对应[逐次表](source/triplets.csv)与[摘要表](source/published.csv)。[比较清单](source/comparisons.csv)共 1,839 对，含背景、跨条件和三对均值相同的记录。Cheng 的图像区间另计。横轴按原表存储数值精确匹配，不以显示近似值合并。五份工作簿的文件名与 SHA-256 见[取数脚本](extract.py)，取数约定和追加分析的时间顺序见[分析计划](plan.md)。

主分析用分母为 2 的样本方差，另核标准差按总体口径报告的情形。除有实验编号的单独核对外，不假设跨列配对。多对比较可以共享一组读数，不能按比较对数推算独立样本量。以上资料支持表内判断，不用于比较不同论文的信号大小或推断总体效果。
