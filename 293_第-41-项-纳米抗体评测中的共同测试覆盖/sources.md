# 资料与相近研究

[报告](研究结果.md)　[证明](proof.md)　[复核说明](README.md)

## 公开评测

[Ramon 等，mAbs，NanoMelt 研究](https://doi.org/10.1080/19420862.2024.2442750)分析 640 条表观热转变温度，另有 83 条外部记录。[剑桥大学存档全文](https://api.repository.cam.ac.uk/server/api/core/bitstreams/452cdbad-c18d-48ce-b2fe-db7326602884/content#page=8)区分了交叉验证与最终模型的外测。核对了[外测表](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/datasets/NanoMelt_83_external_dataset.csv)、公开文件列表和本地保留的外测记录。未核实到 83 条对应的七类回归方法与八种表示全部预测列，不能把单个集成的外部表现替代本项的 56 列验证。

归档版本固定为 dc6a141f767aa1d913eb439b49f4df3563feca25。原始[基础预测](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/tree/dc6a141f767aa1d913eb439b49f4df3563feca25/notebooks/data/predictions_exp_blosum_640_mae_no_mean)和[归档分数](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/tree/dc6a141f767aa1d913eb439b49f4df3563feca25/notebooks/data/performances_exp_blosum_640_mae_no_mean)沿用第 39 项按顺序核对的数值。原[分层程序](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/nanomelt/model/modules/strat_nest.py)按第一次出现排列类别，分轮使用[归档设置](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/nanomelt/model/indiv_reg_train.py)的 0、42、100。折号按同一类别人数及随机打乱规则重建。本项未执行来源程序。

[640 行原表](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/notebooks/data/dataset_640.csv)与[作者归档的 NbThermo 数据](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/notebooks/data/NbThermo_database.json)按编号查文献和温度，见 [NbThermo 来源论文](https://doi.org/10.1093/database/baad021)。归档中的 405 行直接来源为 NbThermo 的记录，按同一 DOI 判定可用的有 403 行，其中 390 个单编号，13 个同文献合并编号。2 个跨文献合并编号被排除。本地只有行号、分层、测量类别、DOI、温度、固定预测和既有汇总进入本项分析。资料受各自来源的条款约束。

## 最近的方法先例与贡献边界

- [Airola 等，2010，第 4 页](https://proceedings.mlr.press/v8/airola10a/airola10a.pdf#page=4)讨论跨折的成对排序与同折比较的区别。该文的 AUC 分析给出动机，不能直接推出连续温度预测具有相同偏差或方向。
- [Yassue 等，2021，CV-α](https://repository.lsu.edu/plantsoil_pubs/291/) 已使用格子设计组织重复交叉验证，研究重复同组及比较精度。[Yang 等的相关预印本](https://arxiv.org/abs/2304.03990)使用分块方式控制五次二折的重叠，目标为分类方法比较。分组优化本身已有直接先例。
- [CSPLib 的固定轮次分组问题](https://www.csplib.org/Problems/prob010/)包括减少重复结对的变式。本项的目标是最大化至少共同受测一次的不同对数，等于在固定总次数下最小化每对第一次以后的重复次数。三次相遇扣两次。若只数出现多于一次的对数，目标会不同。
- [Godsil 的组合设计讲义](https://www.math.uwaterloo.ca/~cgodsil/CO434-634/bigGeom2.pdf#page=49)说明三列正交阵与拉丁方之间的联系。九种编码使用经典结构。本项具体增加的是三次三折固定均衡配额下，全体与各层同时达到覆盖上限的区间判据、完整构造和在指定 640 行资料上的分组及小组保证。以上检索不穷尽所有等价的组合设计结果，不能证明优先权。

这是本地研究稿。分析、程序、计算、内部检查与文字用户指定方向及交付方式，未代拟真人的学术贡献、作者身份或外部复核声明。
