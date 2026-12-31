# 来源、列坐标与研究边界

2026 年 12 月 28 日。定向检索期刊正文、PMC 开放附件和数据仓库。纳入条件见 [分析前计划](plan.md)，实际选择与新增问题见 [清单](selection.md)。四个新工作簿的字节内容均与 PMC 所列校验值一致。出版方另一下载入口未成功返回文件，未对其作字节一致性承诺。工作簿完整哈希写在 [reader.py](reader.py)。本项目没有获得原始仪器文件、个人实验记录或作者说明。工作簿只读。原论文和附件的署名、授权以原作者及出版方为准。

## 四个本轮新来源

1. [Liu 等，抗 TNFR1 纳米抗体报告](https://www.nature.com/articles/s42003-026-10706-x)。[PMC 原表](https://pmc-oa-opendata.s3.amazonaws.com/PMC13834217.1/42003_2026_10706_MOESM3_ESM.xlsx) · [本地原件](source/42003_2026_10706_MOESM3_ESM.xlsx)。PMC 版本 1，文件 MD5 为 be30709f7364073bd344397dbd13d8c6。 [图注全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC13834217/) · [补图原件](source/42003_2026_10706_MOESM1_ESM.pdf)。图 2G–J 注明三次生物学独立实验。Figure2g-j 各有三组带编号的列块，按编号对照，无法从三元组内部辨认具体实验身份。huNb1 行 8–15、huNb21 行 20–26，nM 在 F，读数 G:I、M:O、S:U。huNb1-huNb1 行 31–37、Adalimumab 行 43–50，nM 在 G，读数 H:J、N:P、T:V。每组三列右侧两列为均值和标准差。末两组 F 列为质量浓度。Txy 的 x 表示上述四种条件的原顺序，y 表示三个编号块。T32 对应第三种条件第二个编号块。FigureS4 中 A 为横轴，行 7–16 按各自非空行取 B:E、F:I、J:M、N:Q 四组。补图 4 注明三次，工作表却各有四列，不解释其内部构成。FigureS5a 的 L:AB 所载相同矩阵不重复计数。FigureS2g-i 中部分条件的同一行零读数缺失，未擅自借用其他条件的对照。
2. [Che 等，2020，纳米抗体监测 κ 阿片受体状态](https://www.nature.com/articles/s41467-020-14889-7)。[PMC 原表](https://pmc-oa-opendata.s3.amazonaws.com/PMC7052193.1/41467_2020_14889_MOESM4_ESM.xlsx) · [本地原件](source/41467_2020_14889_MOESM4_ESM.xlsx)。PMC 版本 1，文件 MD5 为 9afc0309f3f70d725a2af1ffda0edb62。 [图注与正文](https://pmc.ncbi.nlm.nih.gov/articles/PMC7052193/)。图 1b 注明横轴 −12 表示未加药，图 1c 没有单独重复说明，故此解释仅列作敏感性分析。1b 按解离方向、1c 按结合方向处理，同图三条件方向一致。图注称五次实验，工作表各条件三列，无法核实原始身份。1e–g 的图注称各三次，每次双份。本轮仅对 1e–g 核查数值结构，不用其中最低浓度作零点。Figure 1b、1c 取行 4–11，1e–g 行 4–15。各表 B 列横轴，C:E、F:H、I:K 三列组。Kb1–3 和 Kc1–3 按工作表组顺序。
3. [Hu 等，抗 PD-L1 纳米抗体研究](https://www.nature.com/articles/s42003-025-09222-1)。[PMC 原表](https://pmc-oa-opendata.s3.amazonaws.com/PMC12749753.1/42003_2025_9222_MOESM4_ESM.xlsx) · [本地原件](source/42003_2025_9222_MOESM4_ESM.xlsx)。PMC 版本 1，文件 MD5 为 3addf826946de4014e29101a03c60929。 [图注与正文](https://pmc.ncbi.nlm.nih.gov/articles/PMC12749753/)。图 2D、3D 图注报告三次独立实验，表格没有可单独核对的逐列实验编号。Fig 2D PV2 ELISA、Fig 2D PV3 ELISA 分别取 A 为横轴，B 到 AH 每三列一组，按第 2 至 12 行各组实际完整读数，P2_1 至 P2_11、P3_1 至 P3_11。P3_9 为原表 PV3-G119，Z:AB 行 2–11。Fig 3D 的五组依次为 A 配 B:D、E:G、H:J，L 配 M:O，Q 配 R:T。BSA 另标对照。未记录零浓度，全部只用于共同基线未知的分析。
4. [Kabir 等，多特异性纳米抗体的受体读数](https://www.nature.com/articles/s41467-026-80055-0)。[PMC 原表](https://pmc-oa-opendata.s3.amazonaws.com/PMC13855957.1/41467_2026_80055_MOESM4_ESM.xlsx) · [本地原件](source/41467_2026_80055_MOESM4_ESM.xlsx)。PMC 版本 1，文件 MD5 为 ab501f4288015ea2c8b1aa10e3a37482。 [图注与正文](https://pmc.ncbi.nlm.nih.gov/articles/PMC13855957/)。只取已发表的结合表。Figure 2C 行 5–15，A 配 B:D、E:G、H:J。Figure 4C、4D、4E 行 6–16，A 配 B:D、E:G。按表头三列顺序。没有零，作为共同基线未知的资料。没有对分子效力、其他端点或应用作判断。

## 内部对照及筛选边界

- [Sigoillot 等，2019](https://www.nature.com/articles/s41467-019-10714-y) · [本地原表](source/41467_2019_10714_MOESM4_ESM.xlsx)。Figure1 a,b,c,d,e 中 T27 的三个 Biot-2PT-NBD1 数据块，行 31–40，第二块到第 39 行。浓度 A、F、K，读数 B:C、G:H、L:M。仅内部对照。
- [Yu 等，2024](https://www.nature.com/articles/s41467-024-52947-6) · [本地原表](source/41467_2024_52947_MOESM6_ESM.xlsx)。Fig 1b 行 4–9。A 列为横轴，U0 至 U4 依次为 B:D、E:G、H:J、K:M、N:P，含多个背景条件。只作数学压力测试。
- 另检查了[肽类受体研究](https://www.nature.com/articles/s41467-020-15884-8)、[Frizzled3 研究](https://www.nature.com/articles/s41467-024-51451-1)及[另一项开放数据](https://pmc.ncbi.nlm.nih.gov/articles/PMC11266648/)。已检查的表不能满足本轮的主要纳入规则。未将均值和标准差视作两个重复，也未从时间序列任选位置。无法断言找到了全领域所有相符数据。

## 方法对照

- [生物测定中的平行性检验](https://pubmed.ncbi.nlm.nih.gov/30712462/) 已有模型比较方法。[有界误差的参数集合估计](https://www.sciencedirect.com/science/article/pii/037847549390008I) 已有成熟工具。[错配样本回归](https://jmlr.org/papers/v21/19-645.html) 研究匹配不确定的回归。本项着重最乐观与最保守的可行性是否相同，不估计最可能的排列。
- [Helly 定理](https://encyclopediaofmath.org/wiki/Helly_theorem) 为已有数学基础。此处推导的是逐行任意排列的共同 K 模型何时允许交换量词，以及能否从最坏跨行约束恢复一套通用基线和半高点。
- [报告数字一致性核验的综述](https://handbook.pathos-project.eu/sections/5_reproducibility/consistency_in_reported_numbers.html) 说明根据已报告数字核查内部关系已有先例。本项目直接从原表核验，不对成因作概率推断。
- 截至本轮检索，未取得可以说明列生成过程或替代这些值的原始记录。以上是定向检索，不能据此断言没有相关更正，也不能据此声称首创。
