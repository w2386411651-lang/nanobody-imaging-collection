# 原始资料与方法先例

2026-12-28。定向检索 Nature Communications、eLife、PubMed、PMC 与开放数据附件，围绕纳米抗体浓度、受体结合、信号响应、重复、来源工作簿及曲线横移。目标为对既有问题的外部压力测试。未执行全领域系统综述，未据检索结果作首创声明。下列四个工作簿按相同文件名保留原始字节，用于本地复核。各自文件散列见 [extract.py](extract.py)。[逐条坐标表](locations.csv) 与 [取自原表的数值](panels.json) 可定位工作表、行和列。

## 两项独立于此前 CFTR 数据的结合研究

1. Yu 等，Nature Communications (2024)，[Structural basis of μ-opioid receptor targeting by a nanobody antagonist](https://www.nature.com/articles/s41467-024-52947-6)。[PubMed](https://pubmed.ncbi.nlm.nih.gov/39384768/) · [原始下载](https://pmc-oa-opendata.s3.amazonaws.com/PMC11464722.1/41467_2024_52947_MOESM6_ESM.xlsx) · [本地原表](source/41467_2024_52947_MOESM6_ESM.xlsx)。Fig 1b 行 4–9，A 为浓度，U0 至 U4 依次为 B:D 未转染、E:G δOR、H:J κOR、K:M NOPR、N:P μOR。各组三列。这是同一个 NbE 的不同细胞条件。原文报告另外三种受体未见高于对照细胞的结合。三组背景不能当成也具有可比较效价的阳性系列。原作者另用不同技术测量结合。本研究只检查所选曲线。另取同文 Fig 1e 行 4–9 两组功能响应，纳米抗体为横轴，E9 的带星文本按预先列出的两种方式分开处理。
2. Harvey 等，Nature Communications (2026)，[In silico discovery of nanobody binders to a G-protein coupled receptor using AlphaFold-Multimer](https://www.nature.com/articles/s41467-026-72093-5)。[PubMed](https://pubmed.ncbi.nlm.nih.gov/42026072/) · [原始下载](https://pmc-oa-opendata.s3.amazonaws.com/PMC13315262.1/41467_2026_72093_MOESM10_ESM.xlsx) · [本地原表](source/41467_2026_72093_MOESM10_ESM.xlsx) · [补图 5，第 10 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC13315262.1/41467_2026_72093_MOESM1_ESM.pdf#page=10)。只检查已发表的汇总信号与相应标注。Sup Figure 5A–H 各表的 B:C 对 D:E 分别为 MRGPRX2 与空载体。每表可核实两列，图注同时提及双份或三份及三个重复的标准误，未补第三列。A–C、E–G 对应三个标识的两种形式，D、H 为不同的阴性纳米抗体，不能将前后两组直接合并。5H 的 D4 是有移液错误注记的带星文本，只略去这一个读数，另有恢复该数的结果。辅助图 4 的浓度单位表头与数值可能存在换算问题，仅用于相同横轴内比例比较，横轴整体乘同一个正数不影响本判据。图 5e 与图 4c 有重复数据，不计为独立证据。

## 功能读出与控制

3. Schlimgen 等，Nature Communications (2024)，[Structural basis for selectivity and antagonism in extracellular GPCR-nanobodies](https://www.nature.com/articles/s41467-024-49000-x)。[PubMed](https://pubmed.ncbi.nlm.nih.gov/38816420/) · [原始下载](https://pmc-oa-opendata.s3.amazonaws.com/PMC11139983.1/41467_2024_49000_MOESM11_ESM.xlsx) · [本地原表](source/41467_2024_49000_MOESM11_ESM.xlsx)。[图 1d](https://www.nature.com/articles/s41467-024-49000-x/figures/1) 报告受体功能读出随纳米抗体背景变化的横移，并有原文的 Schild 分析。P0 至 P5 依次取 Figure1d 行 5–12 的 C、F、I、L、O、R 列均值。相邻 D、G、J、M、P、S 列为 SEM。图注报告三个生物学重复，原表 N 列有 6 等计数，本研究不推断其技术重复组织方式。B 列首个 0 按零水平，后续负值按十进对数浓度，另列完全删去零行的分析。其他图中仅纳入原表可定位的 Mean，按工作表的缺项保留有效值。竞争读数取负值后要求非降。S400 与 A3b2、S404 与 A3b3、S420 与 A2e0、S424 与 A2e2 数值重复，完整列出，避免重复当作独立证据。
4. Rödström 等，Nature Communications (2024)，[Extracellular modulation of TREK-2 activity with nanobodies provides insight into the mechanisms of K2P channel regulation](https://www.nature.com/articles/s41467-024-48536-2)。[PubMed](https://pubmed.ncbi.nlm.nih.gov/38755204/) · [原始下载](https://pmc-oa-opendata.s3.amazonaws.com/PMC11099193.1/41467_2024_48536_MOESM4_ESM.xlsx) · [本地原表](source/41467_2024_48536_MOESM4_ESM.xlsx)。Fig4A、Fig5A、Fig6A 的表列信号，未用 SD 或 error 列作重复。后两组下降读数反号。部分位置有完全相同的报告值，缺乏逐次独立测量记录，仅作表格层面的迁移检查。

候选中的 LGR4、其他离子通道与成像资料未进入事前固定主组，不据此声称缺乏相关数据。详见[主计划](plan.md)、[补充](addendum.md)和[选取清单](panels.md)。原始资料来自各作者，数学规则、反例、中文解读和图表系另行二次分析。没有代表来源作者发言。

## 与既有方法的关系

- Mantel 与 Schneiderman (1975)，[非参数相对效价区间估计](https://pubmed.ncbi.nlm.nih.gov/1174621/)。以单调约束研究相对效价不确定性早有先例。这里给出确定性读数区间下的可行集合，未对抽样分布作置信推断。
- Gervini 与 Gasser (2004)，[Self-Modelling Warping Functions](https://academic.oup.com/jrsssb/article-abstract/66/4/959/7109383)。[文章附录 A.1](https://bpb-us-w2.wpmucdn.com/sites.uwm.edu/dist/6/111/files/2016/04/regist-2jphcmg.pdf#page=18) 讨论平台使一般横轴变换在局部不能唯一确定。本文只有一个横移倍率，方向仍可能由平台外测量限制。
- Dinse 与 Umbach (2012)，[Parameterizing Dose-Response Models to Estimate Relative Potency Functions Directly](https://pmc.ncbi.nlm.nih.gov/articles/PMC3491959/)。绝对响应与各自量程归一后的比较必须区分。本文在有限相对尺度与可动截距下计算重叠区的上升量，不能直接解释为其相对效价函数。
- 上一项的原表来自 [Sigoillot 等，2019](https://www.nature.com/articles/s41467-019-10714-y)。本次未用它重复统计主结果。
