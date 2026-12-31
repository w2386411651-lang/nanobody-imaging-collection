# 证据来源及相关工作

[研究报告](研究结果.md)　[复核说明](README.md)　[事前及追加问题](plan.md)

## 对应关系

主要证据为 [Ramon 等的 NanoMelt 论文](https://doi.org/10.1080/19420862.2024.2442750)、[剑桥大学存档 PDF 第 11–12 页](https://api.repository.cam.ac.uk/server/api/core/bitstreams/452cdbad-c18d-48ce-b2fe-db7326602884/content#page=11)、[补充表 S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC11730357.1/KMAB_A_2442750_SM6728.docx)及[补充数据集 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC11730357.1/KMAB_A_2442750_SM6729.xlsx)。数据集列出来源标签，原文解释各标签背后的测量研究。表内行号从数据开始计数，Excel 行号需加一。第 1–95 行和第 160–193 行来自同一项新测量研究。95 与 34 描述的是样品选择来源。正文个别地方的 127、191 与其他段落及数据表的 129、193 不一致，原因未确认，故采用图 2、资料构成段落及归档行数互相印证的数目。

正文参考文献 44 是 [Kunz 等，2018](https://doi.org/10.1038/s41598-018-26338-z)，参考文献 8 是 [Rosace 等，2023](https://doi.org/10.1038/s41467-023-37668-6)。Kunz 组 64 行中 63 行明示旧目录号且均指向同一 DOI，另 1 行按整组说明。第 225 行有独立的旧目录链接。该判断属于测量研究归属，不能把重新分析值当成原文逐行刊载的温度。另 19 行根据论文归于 Gabriel Ortega Quintanilla 当时提供的未发表资料。未假定这项资料此后一直没有发表。

## 可追溯资料和缺失信息

归档固定在 NanoMelt 的 dc6a141f767aa1d913eb439b49f4df3563feca25 版本。[内部数据](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/notebooks/data/dataset_640.csv)中的来源标签与标识对照[文献目录](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/notebooks/data/NbThermo_database.json)，另见 [NbThermo 论文](https://doi.org/10.1093/database/baad021)。[外部 83 行](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/datasets/NanoMelt_83_external_dataset.csv)按 Source 核对，作图列只作对照。将 DOI 链接规范到小写 DOI，不合并预印本和期刊版。

235 行中 71 行显式链接 74 个目录号，与原 405 行内的 420 个目录号不相交。扣除 Kunz 组，129 行里只有 8 行明示 11 个目录号。原文另述 18 条旧记录涉及 14 个重复对象。公开编号不够逐项对上，故没有借名称补齐。历史关系情景仅使用明示连接，遗漏关系可能使这种情景的最大组更大。相同文献、共同处理、重复记录、同一实验批次是不同判断。

[原分层程序](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/nanomelt/model/modules/strat_nest.py)所对应的折号沿用第 41 至 43 项复核的[分层表](source/strata.csv)。前期核对的 448 个基础统计量提供间接支持，逐行实际拟合日志仍缺失。现有三轮只是归档重建。新表与历史预测没有互换。多重归属两行及单一归属 403 行保留先前快照，另用独立目录提取核对。

## 相关工作与贡献范围

[Bernau 等的跨研究验证](https://pmc.ncbi.nlm.nih.gov/articles/PMC4058929/)提出按研究评估可迁移性。[分组分层交叉验证文档](https://scikit-learn.org/1.8/modules/cross_validation.html#stratifiedgroupkfold)描述如何在完整分组时尽量保留分布。[DataSAIL](https://www.nature.com/articles/s41467-025-58606-8)将受约束划分表述为优化问题。这些思想和整数规划本身已有先例。

本次增量集中在这一资料的测量出处、给定配额下能获得直接对照的确切上限、达到上限的最少轮数，以及完整来源留出的逐行可行表与整数下界。没有宣称发明通用分组方法或已完成外部复现。结果对资料定义与约束有依赖，不作优先权断言。
