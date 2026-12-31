# 资料来源与最接近的工作

[报告](研究结果.md)　[复核](README.md)　[证明](proof.md)

## 固定资料

[Ramon 等的 NanoMelt 论文](https://doi.org/10.1080/19420862.2024.2442750)提供这项回顾性研究的背景。采用公开归档 dc6a141f767aa1d913eb439b49f4df3563feca25。参见[原表](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/notebooks/data/dataset_640.csv)、[基础预测](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/tree/dc6a141f767aa1d913eb439b49f4df3563feca25/notebooks/data/predictions_exp_blosum_640_mae_no_mean)及[原分层程序](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/nanomelt/model/modules/strat_nest.py)。沿用第 41 项的数值快照，取前 56 种基础设置、3 轮、每轮 640 行。折号按归档配置重建，受第 39 项 448 个基础统计量一致性核查支持，仍缺原始拟合日志。数值快照未含生物序列。主分析脚本校验各输入摘要。

来源按[归档的文献数据](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/notebooks/data/NbThermo_database.json)对应各行的 DOI，资料库说明见 [NbThermo 论文](https://doi.org/10.1093/database/baad021)。第 42 项已核对 403 条单一 DOI 映射及 228、447 两条多来源行。第 42 项的[新一轮分组](source/paper_linked.csv)仅在替代检查中使用，未将旧预测移到这份新表。原研究还有[外部测试资料](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/datasets/NanoMelt_83_external_dataset.csv)，不在本次配对设计内。

## 已有方法与新增内容

- [Bernau 等，2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC4058929/)讨论跨研究验证。[Jang 等，2026](https://onlinelibrary.wiley.com/doi/full/10.1111/gcbb.70173)重新比较文献汇编资料在不同拆分方式下的表现。研究领域不同，此处不挪用它们的效应方向或大小。
- [Montoya Perez 等，2019](https://doi.org/10.1177/0962280218795190)采用成对留出进行排序评测。我们检查的是既有交叉验证中同时被测试的记录，对象是连续温度差异，不能套用分类任务中的偏差结论。
- [Feldman 与 Zhang，2020](https://proceedings.neurips.cc/paper_files/paper/2020/hash/1e14bfe2714193e7af5abc64ecbd6b46-Abstract.html)及 [Ilyas 等，2022](https://proceedings.mlr.press/v162/ilyas22a.html)研究固定测试对象的预测与训练集组成之间的联系。专门设计的训练子集和反事实实验可提供额外信息。此处使用已有三轮，不能声称测到了特定训练记录的独立影响。
- 本项增加限定资料下的同一对、同一行比较，以及同时保持 58 篇训练人数的异源置换证据。分组构造另检查逐行和逐篇约束。没有主张首创分组验证、模型归因或首次揭示跨来源风险。

本地研究归档，有关数据的使用受相应来源条款约束。
