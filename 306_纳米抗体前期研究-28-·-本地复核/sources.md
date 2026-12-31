# 数据与方法出处

## 数据

Sigoillot 等，[Domain-interface dynamics of CFTR revealed by stabilizing nanobodies](https://www.nature.com/articles/s41467-019-10714-y)，Nature Communications 10, 2636 (2019)，DOI 10.1038/s41467-019-10714-y。[来源页面](https://pmc.ncbi.nlm.nih.gov/articles/PMC6572788/) · [原始工作簿](https://pmc-oa-opendata.s3.amazonaws.com/PMC6572788.1/41467_2019_10714_MOESM4_ESM.xlsx) · [本地原件](source/41467_2019_10714_MOESM4_ESM.xlsx)。保留原始文件字节，SHA-256 为 3177712db4b81a00a8c1f059ad65bacc52eed569b8fa93c906f5e75f2bce4dfd。新图与拟合为独立再分析，原作者没有审阅该分析。此包供本地复算。

仅分析首表 Figure1 a,b,c,d,e。第 4、17、30、43、56、70 行分别为 D12、T2a、T27、T4、T8、G3a 的标题。本次在每块中按行取得浓度和两侧各两孔。B、C 在报告中为条件记号，不等同工作簿的字母列。

| 实验块 | 浓度列 | B 侧两孔 | C 侧两孔 |
|---|---|---|---|
| 1 | A | B、C | D、E |
| 2 | F | G、H | I、J |
| 3 | K | L、M | N、O |

B 侧表头为 Biot-2PT-NBD1，C 侧为 Biot-F508del-2PT-NBD1。读取模块兼容此前两个补充表，证明只用首表。读数不作预先归一，不根据结果删除任何行。各实验块是同一来源内的重复，后续配对共享读数。

## 方法先例与本项边界

- Lindstrom (1995)，[Self-modelling with random shift and scale parameters and a free-knot spline shape function](https://doi.org/10.1002/sim.4780141807)。共同曲线与各对象移位、尺度参数有长期先例。本文每对保留独立形状，采用可行性计算。
- Tang 与 Müller，[Pairwise Curve Synchronization for Functional Data](https://www.stat.ucdavis.edu/~mueller/warp102.pdf#page=4)，第 4 页式 5。各对象的变换可诱导两两配准关系。本文只要求部分配对的纵向尺度可由各曲线共同尺度导出。
- Bernard 等 (2015)，[A Solution for Multi-Alignment by Transformation Synchronisation](https://www.cv-foundation.org/openaccess/content_cvpr_2015/html/Bernard_A_Solution_for_2015_CVPR_paper.html)。多对象变换的传递一致性是已有思想。本文用正尺度比让闭环换算乘积为 1。
- Stout (2018)，[Weighted L∞ isotonic regression](https://web.eecs.umich.edu/~qstout/pap/LinfinityIsoReg.pdf#page=4)，第 3 节。前驱下界与后继上界的比较属于已有保序可行性判据。本文将该判据与曲线尺度不等式组合，再分析这张表上的限制。

本次为针对性检索，未进行穷尽的系统综述。未把已有算法归为新发明。可独立复核的问题是这些特定条件下的 30 对计数、九组最弱响应的完整范围，以及改变一个零点所产生的反例。
