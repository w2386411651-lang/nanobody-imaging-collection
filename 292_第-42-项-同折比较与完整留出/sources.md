# 数据、相近研究与结论边界

[报告](研究结果.md)　[证明](proof.md)　[复核](README.md)

## 数据来源与重建

[Ramon 等的 NanoMelt 论文](https://doi.org/10.1080/19420862.2024.2442750)描述了 640 条记录上的评测与另行开展的外测。我们只研究交叉验证的分组问题。原研究另有[外部测试资料](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/datasets/NanoMelt_83_external_dataset.csv)。本项没有用组内分析替代或推翻外测。

固定版本为 dc6a141f767aa1d913eb439b49f4df3563feca25。[640 行原表](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/notebooks/data/dataset_640.csv)与[该版本的文献档案](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/notebooks/data/NbThermo_database.json)按行内编号连接，资料库说明见 [NbThermo 来源论文](https://doi.org/10.1093/database/baad021)。links.py 核查输入字节摘要，检查 403 条单一 DOI 记录，另提取两条合并行涉及的四个 DOI。独立的一次分折中，任何一条合并行都不能被分作两行。本包只保留评测所需的行号、方法、论文、分层、折号和同温对关系。没有分子序列、逐行温度或预测值。

[原分层实现](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/nanomelt/model/modules/strat_nest.py)按首次出现顺序排列类别，配置见[训练脚本](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/nanomelt/model/indiv_reg_train.py)。沿用第 41 项按种子 0、42、100 和原类别人数重建的折号。第 39 项在 56 组固定预测上复算的 448 个基础汇总值与归档舍入值吻合。折号重建仍有别于历史训练日志。第 41 项 source/numbers.json.gz 摘要为 e58f51bcadfa46733c1c5c7db07cfc12afc076317cd945494880bf872719ed1c，主安排[锁定](frozen.csv)后从其中的 Y 列按数值相等关系得到 [85 对同温记录](source/equal.csv)。分组的主目标从未排除同温对。

同组指 DOI 与原表的测量方法类别同时相同，包括归档标为 Other 的宽类别。相同类别不保证实验条件一致。原表中来源写为 NbThermo 的 405 行中，390 行含一个编号，13 行含同篇多个编号，另 2 行含多篇编号。其他 235 行虽有来源类别，未按同一索引建立逐条 DOI 关系。不同论文也可能共享实验室、材料或其他数据。

## 与已有方法的联系

- [Bernau 等，2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC4058929/)讨论跨研究评价的目标。该文的实证结果不能直接移植到纳米抗体。这里以可追溯 DOI 作为分组代理，不声称 DOI 等同于独立机构。
- [Airola 等，2010](https://proceedings.mlr.press/v8/airola10a/airola10a.pdf#page=4)讨论成对排序时跨折比较的问题。比较同一拟合下的顺序，与判断在新来源上的表现，是两个不同的评测目标。
- [Yassue 等，2021，CV-α](https://repository.lsu.edu/plantsoil_pubs/291/)以组合设计控制重复交叉验证中的分组重合。[van Dam、Haemers 与 Peek，2003](https://doi.org/10.1002/jcd.10024)研究可分解覆盖和重复次数。用分组设计覆盖样本对已有先例。
- 这里具体增加的是固定历史分组下的同源训练侧逐对计数、原有分层配额所造成的不可行性，以及同折补全与全篇留出两种目标各自的最小代价及可行安排。没有证明普遍最优的交叉验证方法、预测性能改善或文献优先权。

第 41 项的全局对照两表以同一行序保留为 [global.csv](source/global.csv) 与 [protected.csv](source/protected.csv)。归档和论文的使用仍受各自来源条款约束。研究仅作本地交付。
