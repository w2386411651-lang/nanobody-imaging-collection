# 第 39 项的数据来源与相近工作

[结论](研究结果.md)　[数学说明](proof.md)　[复算步骤](README.md)

## 原论文与记录

- [Ramon 等发表于 mAbs 的 NanoMelt 论文](https://doi.org/10.1080/19420862.2024.2442750)及[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11730357/)。原文以外层测试组评价个体模型，重复三次。主比较采用表 1 的 Spearman 口径。[补充材料](https://pmc-oa-opendata.s3.amazonaws.com/PMC11730357.1/KMAB_A_2442750_SM6728.docx)中 S3 为 56 种组合，S4 为堆叠，分别取第三和第四张表。只提取这两张数值表。原文的四输入集成是独立的比较对象，不将基础模型第一名等同于成品 NanoMelt。
- [NanoMelt 作者归档的固定版本](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/tree/dc6a141f767aa1d913eb439b49f4df3563feca25/notebooks/data)。[预测表](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/tree/dc6a141f767aa1d913eb439b49f4df3563feca25/notebooks/data/predictions_exp_blosum_640_mae_no_mean)与[分数表](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/tree/dc6a141f767aa1d913eb439b49f4df3563feca25/notebooks/data/performances_exp_blosum_640_mae_no_mean)均固定在该版本。逐文件链接和 SHA-256 在[来源清单](source/manifest.json)。
- [分组代码](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/nanomelt/model/modules/strat_nest.py)的类别按首次出现次序编码，各类内重设打乱状态。三个种子 0、42、100 取自[归档设置](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/nanomelt/model/indiv_reg_train.py)。[指标计算](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/nanomelt/model/modules/utils.py)先保留三位有效数字。[简单平均法的汇总段](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/nanomelt/model/ens_averaging.py#L82-97)保存各次 MAE，求均值和标准差时传入末次标量。核查只读代码，未执行来源程序。
- [论文图 4 的绘图记录](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/notebooks/ensemb_plot.ipynb)读取不同系列的已存分数。简单平均的 MAE 列没有作为图 4b 的 Spearman 数值。堆叠系列中，按回归方法分组的 7 行与其余 16 行可分别复现为不同的标准差口径。这是数值核对，不等同于获得作者运行日志。
- [Kunz 等 2018](https://doi.org/10.1038/s41598-018-26338-z)与[NbThermo](https://doi.org/10.1093/database/baad021)是第 38 项的文献背景。[NbThermo 开发者快照](https://github.com/Valdes-Tresanco-MS/NbThermo/blob/f035d6266e247fa2dec8d7fc5135ba9519206604/src/app/dashboard/data/database.json)中相关 67 个编号的资料和温度字段与 NanoMelt 内嵌版一致。来源重合不证明测次、读出和实验条件逐行相同。没有将另一档案称为纠错版。

## 与已有工作的关系

[Northcutt、Athalye 与 Mueller，NeurIPS 2021](https://datasets-benchmarks-proceedings.neurips.cc/paper_files/paper/2021/hash/f2217062e9a397a1dca429e7d70bc6ca-Abstract-round1.html)已讨论分类测试标签变化与相对表现。[Maia Polo 等，NeurIPS 2024](https://papers.neurips.cc/paper_files/paper/2024/file/f4c6bec746b0aeca8c2cd15096f1ad1f-Paper-Conference.pdf)研究弱标签下的性能界。[Huang 等，ACS Omega](https://doi.org/10.1021/acsomega.9b04105)对比过不同稳定性读出下的预测表现。这些先例都提醒我们将读出和评测单位作为比较的一部分。

本项使用已知的中秩、整数消元、带预算优化与方差分解。方法上的具体工作是把九个相关测试组的共同二选一参照、并列时秩平方和、舍入误差和最小翻转代价一起核验。它没有证明比一般算法更快，未确立优先权。文件仅供本地研究，第三方资料适用原始授权条款。
