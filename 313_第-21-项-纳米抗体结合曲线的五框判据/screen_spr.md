# SPR 和 BLI 稳态图筛查

2026 年 12 月 28 日。按[项目计划](plan.md)筛查。这是定向寻找可证伪对照，不能用来估计文献报告错配率。只核查公开图表和已报告的统计口径。

## 检索和选择顺序

1. 首轮用英语检索 nanobody 或 nanobodies，分别搭配 SPR、BLI、steady-state binding curves、steady-state affinity、equilibrium binding responses 等词。另加 GFP、albumin 和站点限制复查公开数据。跳过病原体、毒素及危险靶标研究。先定位 FcRn 与 FREM2。
2. 核看原文图片后，FREM2 的标志点间有明显折线。它不作为已绘拟合曲线，记录在排除项。追加检索 steady-state analysis、BIAevaluation 与 SPR，定位 C1r 原图。至此本组获得两篇合格的平滑线资料，按 DOI 排列如下。两篇方法中都未把稳态方程完整写出，也没有找到相应的逐点数值原表。只能判断出版曲线能否与指定数学模型相容。
3. **上述两篇已交给主分析后**，另一组转来 Met 研究 DOI 10.3390/antib8020026，故补列在后。它的模型名称比前两篇更明确。不得将这条后获线索追记成本组先确定的两个来源，若作额外复核须单列。

| 记录 | 范围与原始公开材料 | 可以核查的口径 |
|---|---|---|
| [10.1038/srep01118](https://doi.org/10.1038/srep01118) · [PMC3552320](https://pmc.ncbi.nlm.nih.gov/articles/PMC3552320/) | 人 FcRn。第 3 页[图 3A、B](https://www.nature.com/articles/srep01118.pdf#page=3)各一条黑色平滑线。C、D 是时间图。PMC 另列 srep01118-s1.doc，未定位逐点表。 | BIAevaluation 4.1 稳态分析。表 1 最右栏按 A、B 顺序为 55.6、22.0 nM。动力学栏另有 52.5、21.2 nM，不混用。横轴标为 nM，但刻度写成 10⁻⁸、10⁻⁷ 量级，须保留按标签直读与按 M 换算的差异。原文标注 CC BY-NC-ND 3.0。 |
| [10.3390/antib15050092](https://doi.org/10.3390/antib15050092) · [PMC13700691](https://pmc.ncbi.nlm.nih.gov/articles/PMC13700691/) | [图 6 原图](https://mdpi-res.com/antibodies/antibodies-15-00092/article_deploy/html/images/antibodies-15-00092-g006.png)末行两幅 SPR 稳态图。前三行是时间图。补材 S1–S4 清单未列逐点稳态表。 | 以左右位置为准。图内左标 C1rCl6、右标 C1rCl1，图注首句的 A、B 标签与图内相反。两图标值依次为 8.64、78.55 nM。图注仅示双重复之一，表 2 带星号的两行分别为 8.64 ± 0.07、78.5 ± 13.8 nM，表中为重复的均值和标准差。不可预设单条显示曲线必等于平均值。方法列 Biacore T200 Evaluation 3.1。 |
| 后获的 [10.3390/antib8020026](https://www.mdpi.com/2073-4468/8/2/26) · [PMC6640711](https://pmc.ncbi.nlm.nih.gov/articles/PMC6640711/) | 图 3D 为两组 SPR 平衡结合图，G2c 对人 Met 和 LS1。B、C 为时间图。 | 方法明确提及单一位点饱和模型，正文按人 Met 和 LS1 顺序列 2.3 ± 0.1 与 4.7 ± 0.5 nM，n = 3。此处不把 ± 数值解释成单一拟合标准误。 |

[Cytiva 的 Biacore 资料第 14 页](https://cdn.cytivalifesciences.com/api/public/content/digi-33042-original#page=14)把常用稳态方程写作 R = C·Rmax/(K + C) + offset。因此允许常数项是有文献依据的强对照。该资料还提醒当 K 超过最大浓度的一半时须谨慎，图 6 右侧符合这一提示。现有资料不能确定旧版软件当时所用的具体选项。

## 其他排除记录

- [FREM2，10.3390/antib14010008](https://www.mdpi.com/2073-4468/14/1/8)，[PMC11843905](https://pmc.ncbi.nlm.nih.gov/articles/PMC11843905/)。第 11 页图 3B 为逐点连接的折线，A、C 是时间曲线。三次滴定的均值和标准差不能与单次拟合的标准误等同。S1–S5 清单未列逐点 SPR 数据。
- [Cdk7，10.1038/s41467-024-50891-z](https://doi.org/10.1038/s41467-024-50891-z)。图 5 的浓度响应关系对应蛋白复合物组分，不能当成纳米抗体测量。
- [Trimbody，10.1038/s41467-026-69941-9](https://doi.org/10.1038/s41467-026-69941-9)。正文提及稳态分析，但所查图 3c 为动力学曲线，未定位可单独核对的浓度响应拟合线。
- [CCT5 牛津学位论文](https://ora.ox.ac.uk/objects/uuid%3Ac6b5516b-3b9b-4111-9548-c1a61a862c3a/files/dv979v3337#page=152)。图 4.21 是 BLI 时间记录，表 4.1 是拟合摘要，不能据此还原逐浓度观测值。
- [NDST1，10.1038/s41467-024-45419-4](https://doi.org/10.1038/s41467-024-45419-4)为第 20 项开发数据及同文补图，不能重复计为独立资料。

上表里没有逐点数值的条目只能用于图形核验。FREM2 即使能读取散点，也不能把折线与平滑模型的差距当作证据。
