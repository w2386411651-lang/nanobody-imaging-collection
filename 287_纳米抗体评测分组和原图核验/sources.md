# 原始证据、版本与先例

[研究结果](研究结果.md) · [读图与分组方法](proof.md) · [复核说明](README.md)

## 关键论文与原图

[Kunz 等，2017，期刊书目](https://pubmed.ncbi.nlm.nih.gov/28642127/)及 [PMC 作者稿](https://pmc.ncbi.nlm.nih.gov/articles/PMC5548252/)。图 3B 和 3C 对相同八个横坐标给出染料和内源荧光两种读数。图 3D 在另外一个面板列出六个横坐标。按名称后缀和图例区分标记类型，先按来源与图例确定位置，再核对数值。[作者稿 PDF 第 19 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC5548252.1/PMC5548252.1.pdf#page=19)的原生图片为 2096 × 1353。第 4 项已分析其中两面板的八个灰色点，检查同篇换测法对排序的影响。本次按 2024 归档记录选择可追溯的标记，研究问题为核查二次录入与评测分组。两次共用资料。

[作者稿 XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC5548252.1/PMC5548252.1.xml)没有正文数值表，图 1 汇总 78 项，不能据分布认定逐行身份。[补充资料](https://pmc-oa-opendata.s3.amazonaws.com/PMC5548252.1/NIHMS73336-supplement-Supplementary_Data.pdf)的第 7 页表 1 没有逐条 Tm 栏。补充图、其他相对变化及汇总值均未作为本次 16 个读数的独立测量。未发现能逐项取代图 3 核验的原始测量表。未见 [Crossref 关联更正](https://api.crossref.org/works?filter=updates:10.1016/j.bbagen.2017.06.014&rows=0)，不能排除未登记的版本修订。

## TEMPRO 的两个统计口径

[Alvarez 与 Dean，2024](https://www.nature.com/articles/s41598-024-70101-6) 的资料段说明处理后有 567 项，按 80∶20 分为训练与验证部分。图 4F 给出相关评测数字，图 8 的比较使用保存的模型对全部 567 项计算。[XML 正文](https://pmc-oa-opendata.s3.amazonaws.com/PMC11330463.1/PMC11330463.1.xml)可核文字。文中同时出现验证和测试等措辞，本文统一将与三项指标同时吻合的 114 行文件称为“归档留出表”，不假定其从未用于调参。

[公开档案的文件历史](https://api.github.com/repos/Jerome-Alvarez/TEMPRO/commits?path=paper_results.zip)中，[6 月 24 日初版](https://github.com/Jerome-Alvarez/TEMPRO/blob/4b8356d166f82e92f4844e1a5927005c9ad87476/paper_results.zip)与 [7 月 29 日重传版](https://github.com/Jerome-Alvarez/TEMPRO/blob/e28e7f34559cd5a552c43cf7a4e4bb44cdfa69bb/paper_results.zip)的 30 份共同 CSV、XLSX 或 TXT 文件逐字节一致。7 月版增加两份来源数据。[版本核对表](history.csv)只包含文件名、大小与散列。[实际取用的后续版本](https://raw.githubusercontent.com/Jerome-Alvarez/TEMPRO/d2752834f16c30df1a684304a568ad1bac036583/paper_results.zip)对应同一 7 月文件。本文没有使用归档里的模型代码。

- sdab_data.xlsx 的处理表中有 567 个带来源的编号。raw_nrl_data.xlsx 是另行提供的 166 行原始录入表。Kunz 2017 有 17 条，16 条能经前期对应追溯到 Tm-118。第 17 条只核原表，不替外测补样。
- tm_predictions/individual results/DL_ESM15B.csv 的 114 行只有两列数值，本项目不将其当作带身份的作者清单。
- tm_comparison_datasets/all_tm_comparisons.csv 有 567 条，目录编号和处理表逐行一致。这里只取参考栏及 TEMPRO 列作为两份归档的核对条件。
- 关于“训练”的三种概念分别为资料进入开发项目、某次分组进入拟合侧、某个模型版本确实使用它参与训练。只能对前两者提供不同强度的证据。当前无法证明第三者。

## 外部评测档案

[Mao 等，2026](https://doi.org/10.1021/acsami.5c19073) 的[补充说明第 16 页](https://ndownloader.figshare.com/files/61202861#page=16)强调与 TEMPRO 和 NanoMelt 的 Pearson 相关系数比较。[补充表](https://doi.org/10.1021/acsami.5c19073.s003)及[原始工作簿](https://ndownloader.figshare.com/files/61202867)。采用 S8 的 118 行参考和第一列预测，以及 S10、S11、S12 对应的三列对照。前期已核重复面板相同。本次使用已发布的数值，不重新生成预测。未定位到原作者实际的逐行测量出处或该 TEMPRO 预测版本的训练清单。

[Ramon 等，2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC11730357/) 的[外测表](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/datasets/NanoMelt_83_external_dataset.csv)有 57 条注为 TEMPRO training，另两条为 TEMPRO ext test。前者有 13 个编号落在本次重建的 114 项内。保留原注，不据其字面直接认定 57 条全部参与拟合。第 46 项的 45 条核心对应沿用[原先行号](source/cross.csv)，本次不重新推断分子同一性。

## 最近的已有工作和未纳入资料

[Northcutt 等](https://arxiv.org/abs/2103.14749)讨论测试标签对模型排名的影响。[Kapoor 与 Narayanan](https://arxiv.org/abs/2207.07048)讨论评测中资料重叠导致的复现问题。[Sadinle](https://www2.stat.duke.edu/~rcs46/linkage_readings/2016-Sadinle-BipartiteMatching.pdf)研究跨档案二部匹配。本次采用确定性的一对一分配界限。贡献在于用同一组来源同时核对图上读数、分组与误差方向，给出档案条件改变时哪些结论仍然成立。既有统计方法不主张首创。

[另一公开项目的统计说明](https://github.com/yoav-ibi-ag/ag-thermo/blob/fc0f398eabd48e7ffc13d35a2b21ca96f32351ec/data/tm_predictor/report.md#L4-L7)自述有 77 条内部记录，主要口径是逐条留出后按组大小汇总秩相关。[公开资料清单](https://github.com/yoav-ibi-ag/ag-thermo/blob/fc0f398eabd48e7ffc13d35a2b21ca96f32351ec/data/public_tm/public_nb_tm.meta.json#L2-L12)交代两份公开资料的重合，未证明 77 条与这 764 条相互独立。目前只能确认与本处同名的一列 NanoMelt，无法对本次两种主要方法的相对排名做独立复核。未纳入或再分发。
