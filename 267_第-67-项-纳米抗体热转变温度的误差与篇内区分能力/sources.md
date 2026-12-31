# 资料版本、映射和既有方法

[复核方式](README.md) · [推导](methods.md) · [文献分组](source/sources.csv) · [匿名外表](source/external.csv) · [内部对照](source/internal.csv)

## 两份预测表

[Mao 等原文和补充材料目录](https://pubs.acs.org/doi/abs/10.1021/acsami.5c19073)把 S12 列为 Tm-83 与 Tm-118 的外部结果。按第 50 项保留的 [S12 工作簿](https://doi.org/10.1021/acsami.5c19073.s003)的[归档文件](https://ndownloader.figshare.com/files/61202867)左半 B3:E85 取正式结果，右半 H3:K120 只标记是否出现同一标识。早期数字来自 2025 年 2 月 19 日的 [Tm83.csv](https://github.com/jourmore/NBsTem/blob/ca7d2476f9f254e838c071893688c3c2d0cdad59/FASTA_CSV/Tm83.csv)。早期和正式是文档版本，不能推定模型更改经过。作者称外部评测，本文未独立验证训练隔离或盲测。当前复核使用本地既有数值快照，另核对公开论文目录，未重新下载付费全文。

[Ramon 等原文及图 6c](https://pmc.ncbi.nlm.nih.gov/articles/PMC11730357/)和[外部名册](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/datasets/NanoMelt_83_external_dataset.csv)用于核对方法与来源。依前次提取，按标识匹配，检查参考值，使用名册来源字段，去 DOI 前缀并转小写。D01 至 D14 按首次出现编码。U1 至 U3 为其余标签。D13 和 D14 是[第一条预印本引文](https://doi.org/10.1101/2024.08.28.609651)和[第二条预印本引文](https://doi.org/10.1101/2024.09.15.612864)，没有据此判断后续正式发表状态。

外表列依次为来源组、方法、是否对应 Tm-118、实测值、早期和正式 NBsTem_Tm、NanoMelt 的[2025 年 1 月具名日志](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/c11ec430ba75d0ff851cb462e6b3443db6d227fd/notebooks/ext_test_set_study.ipynb)、原表 NanoMelt 列、[2026 年 7 月具名日志](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/notebooks/ext_test_set_study.ipynb)。两份日志在主样本上的值相同。原表列与 1 月具名列有 63 个位置数值不同，多重集合完全相同。第 50 项已查过对应关系，这里用于检验分解。无法据此认定差异的产生环节或责任。

## 内部历史对照

[Ramon 等补充资料](https://pmc-oa-opendata.s3.amazonaws.com/PMC11730357.1/KMAB_A_2442750_SM6729.xlsx)、[NanoMelt 作者存档数值](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/tree/dc6a141f767aa1d913eb439b49f4df3563feca25/notebooks/data/predictions_exp_blosum_640_mae_no_mean)、[旧目录](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/notebooks/data/NbThermo_database.json)和[分折规则](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/nanomelt/model/modules/strat_nest.py)。使用既有折号重建，不能核实实际训练时所有输入。按[平均集成程序](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/nanomelt/model/ens_averaging.py)与存档数值的内部核对，true_top 参考已存全表 Spearman 成绩。k 不能解释为有效独立输入数。

内部 D 编码与外表 D 编码各自独立。按第 44 项的 records 顺序，把具有明确单一来源的旧目录 403 行按 DOI 与方法首次出现顺序编为 59 组，涉及 58 个 DOI。M1 对应原数据 1–95 和 160–193 行同一测量研究。M2 对应 96–159 行 [Kunz 等](https://doi.org/10.1038/s41598-018-26338-z)资料。另有一条同论文但测法不同的旧目录记录保留在 D 组。M3 为 23 条 [Rosace 等](https://doi.org/10.1038/s41467-023-37668-6)资料。19 条未明示 DOI 的资料和两条多重归属不纳入。f1、f2、f3 是三轮分别重建的外层折号。a 与 b 分别取 ave/true_top/k 及 stack/true_top/k，k=1 至 8。逐值比对了 29,712 个预测数、619 个参考数和 1,857 个折号。数值一致仍无法代替原始逐行运行日志。

## 文件校验值

上游资料为项目中已核对的固定快照。每个值为 SHA-256。离线复算直接读取本包的两张匿名数表。外表按第 50 项两张表相同行号取 group、method、has_link、actual、first、final、jan、printed、july。内部表按第 44 项顺序取 F、Y 以及 P 的 86 至 101 号列，列号从零开始。不附原始第三方笔记本或工作簿。

    c81cf4a2f564607b1ee8da243c4dc7a7df5149b27582a5097bf75c3a0eb2864e  ACS 61202867.xlsx
    121d622d8c3d6eda8f5d1f1ed739d10b86a55521cca9df455de962ad989b7e2d  Tm83.csv
    d6e74f91dab98beacfe87413c4a194995adda322473b8b67aa137f22e3f9e52f  NanoMelt_83_external_dataset.csv
    3b87dc863029deeea9667f8a4dc3fd42fbc21c7a090cd14d3a5fef1e8cd6ac51  50/scores83.csv
    e41b418748c74892176e4a8f4320cef88b0e8d19d1781d95fc5a09d000de3dcd  50/links83.csv
    e58f51bcadfa46733c1c5c7db07cfc12afc076317cd945494880bf872719ed1c  44/numbers.json.gz
    e26d38a6ea41999bb36b94d98f8f68bacd2c8db2752bc6ed76fc7b065b422ff5  44/records.csv
    bbcf5668bda77969bdd69809998a595eb3a15c93eac5c07edfb146f10f03172b  44/papers.csv

## 方法先例和贡献边界

[Shorrocks 的分解框架](https://doi.org/10.1007/s10888-011-9214-z)早已讨论按所有路径平均及分层因素。[已有 MAE 系统和非系统分解](https://pmc.ncbi.nlm.nih.gov/articles/PMC9937461/)和[一维有序配对方法](https://www.ism.ac.jp/editsec/aism/pdf/s10463-021-00788-1.pdf)说明分解与配对本身均有先例。本研究的增量是将公开预测表中的数值、测法、来源和篇内顺序逐层交换，给出路径依赖、参照分组和可达界限。未作世界首创或经过新实验验证的声明。
