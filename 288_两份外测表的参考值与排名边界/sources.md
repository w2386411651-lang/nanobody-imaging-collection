# 资料来源和最接近的已有工作

[报告](研究结果.md) · [复算说明](README.md) · [问题记录](plan.md)

## 三份档案

1. [Mao 等，ACS Applied Materials & Interfaces，2026](https://doi.org/10.1021/acsami.5c19073)。[补充 PDF 第 4 页](https://ndownloader.figshare.com/files/61202861#page=4)给出年份口径，[第 16 页](https://ndownloader.figshare.com/files/61202861#page=16)列有外测 Pearson 比较。[补充表 DOI](https://doi.org/10.1021/acsami.5c19073.s003)对应[工作簿](https://ndownloader.figshare.com/files/61202867)。按首张标题和表头之后的行号计数。S8 的 B 至 D 列，S10 的 B 至 D 列，S11、S12 的 H 至 J 列为重复的 118 项名称、参考和预测。另读 S10 的 E 列和 S11、S12 的 K 列。S12 的 C 与 D 列另存 83 行面板参考和预测。所核范围是这些公开文件，未见逐行复测出处。
2. [Ramon 等，mAbs，2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC11730357/)。[作者存档第 13 页](https://api.repository.cam.ac.uk/server/api/core/bitstreams/452cdbad-c18d-48ce-b2fe-db7326602884/content#page=13)的外测段落称其中 59 条经过 Alvarez 等汇编。采用 [83 行外测表](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/datasets/NanoMelt_83_external_dataset.csv)的记录编号、参考、测法及来源栏。方法和实测秩序已与第 45 项输入逐行比较。
3. [Alvarez 与 Dean，Scientific Reports，2024](https://www.nature.com/articles/s41598-024-70101-6)。[归档说明](https://github.com/Jerome-Alvarez/TEMPRO)和[早期存档](https://github.com/Jerome-Alvarez/TEMPRO/blob/e28e7f34559cd5a552c43cf7a4e4bb44cdfa69bb/paper_results.zip)。实取的[固定版本](https://raw.githubusercontent.com/Jerome-Alvarez/TEMPRO/d2752834f16c30df1a684304a568ad1bac036583/paper_results.zip)与早期版本 Git 文件标识均为 1516671676b3c1c628d14ae83843c1d7589c1b85。使用 sdab_data.xlsx 的 567 行处理表和 raw_nrl_data.xlsx 的 166 行原始表，只核验表格记录、文献和现有统计。两文件与外测表存在资料承继。不能作为独立的模型胜负验证。

## 原始核对表

[Sensors，2014，表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC4118376/#t1-sensors-14-10846)及[原始 XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC4118376.1/PMC4118376.1.xml)。依据双层表头，第 2 列为 CD，共 14 个数值，第 3 列为 TFA，共 13 个数值。只用数值多重集上限。先将两边从小到大排序，最小二者若相容就成对移去，若不相容就丢掉不可能再匹配的较小者。任意交叉的可行匹配可改为顺序匹配而不损失对数，因此该计数给出最大值。

[Biotechnology Reports，2015，表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC5466252/#tbl0005)及[原始 XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC5466252.1/PMC5466252.1.xml)。第 2 列为染料法，共 19 个数值，第 3 列为 CD，共 18 个数值。数值外的标记不补零。行号保留表体中的分隔行。另做名称与 DOI 完全对应检查，名称只去首尾空白并忽略大小写。两个汇编条目可以指向同一原表行，保留重复计数标志。

核心 7 个 DOI 的组内数目从多到少为 [16](https://doi.org/10.1016/j.bbagen.2017.06.014)、[11](https://doi.org/10.3390/s140610846)、[9](https://doi.org/10.1016/j.btre.2015.01.001)、[5](https://doi.org/10.1093/protein/gzu001)、[2](https://doi.org/10.1021/acsomega.9b00730)、[1](https://doi.org/10.1016/j.molimm.2018.11.016)、[1](https://doi.org/10.1038/s41598-018-26338-z)。只对上述两篇做了原表数值核查。

## 另一项排序比较与方法背景

[Shishir 等的表 5](https://www.frontiersin.org/journals/bioinformatics/articles/10.3389/fbinf.2026.1832968/full)和[对应数据归档](https://github.com/FairuzShadmaniShishir/NbBayesLM/tree/23486688eb93b87f100cf2933b8d0c4b688f07f2/data)是第 45 项的预测来源。原文报告 77 条。前期重建出与印刷数字相容的 76 条，再排除 12 条名称或输入文本存疑者。这里只沿用既有 64 行名单和统计顺序，历史真实计分名单未经确认。同篇排序为本地新增问题。文献表 5 与 Mao 等的补充图 S13 使用不同对照，不能混为一项实验。

[区间数据的方差、协方差与相关系数计算](https://www.sciencedirect.com/science/article/abs/pii/S088832701630262X)研究统计量的可能范围。[区间不确定性下的统计计算](https://scholarworks.utep.edu/cs_techrep/305/)讨论已有算法与复杂度。这里利用两列固定预测共享同一参考列的结构，直接研究两种方法的成绩差。新增的是这些具体档案的出处核验、能在该表上达到的差值下界和翻转实例。没有证明数学工具首创，亦未发现能将 Tm-118 直接当作逐行独立复测凭据的公开资料。

## 尚未纳入的新资料

另有公开项目的[统计文件](https://github.com/yoav-ibi-ag/ag-thermo/blob/fc0f398eabd48e7ffc13d35a2b21ca96f32351ec/data/tm_predictor/loo_predictions.csv)和[自行撰写的报告](https://github.com/yoav-ibi-ag/ag-thermo/blob/fc0f398eabd48e7ffc13d35a2b21ca96f32351ec/data/tm_predictor/report.md)。自述的测量来源、比较对象及留出方法与当前问题不同，独立性及可再分发条件未核实。没有将它作为新证据，也没有再打包该资料。
