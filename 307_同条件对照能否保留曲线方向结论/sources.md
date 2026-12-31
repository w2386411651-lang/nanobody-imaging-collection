# 公开数据与选择记录

2026 年 12 月 28 日。以纳米抗体、受体、结合、浓度响应、重复、图源数据等词在期刊正文、PMC 和数据仓库做定向检索。只作已发表数值比较。下面列出实际使用的工作簿和有代表性的筛查记录，不能据此声称系统检索穷尽所有数据。

## 原始文件

1. Sigoillot 等，[Domain-interface dynamics of CFTR revealed by stabilizing nanobodies](https://doi.org/10.1038/s41467-019-10714-y)，Nature Communications，2019。[原始文件](https://pmc-oa-opendata.s3.amazonaws.com/PMC6572788.1/41467_2019_10714_MOESM4_ESM.xlsx) 与[本地原件](source/41467_2019_10714_MOESM4_ESM.xlsx)。第 25、26 项已用过，作为内部对照。第一张工作表中三个块各占 5 列，首列 x，另两组各两孔。按列组和原始行号识别，不假设孔号在不同实验之间一一对应。
2. Heuninck 等，[TR-FRET between engineered nanobodies reveals the existence of endogenous CXCR4 oligomers](https://doi.org/10.1038/s42003-025-09166-6)，Communications Biology，2025。[原表](https://pmc-oa-opendata.s3.amazonaws.com/PMC12708788.1/42003_2025_9166_MOESM3_ESM.xlsx)、[补图](https://pmc-oa-opendata.s3.amazonaws.com/PMC12708788.1/42003_2025_9166_MOESM1_ESM.pdf#page=9)、[本地工作簿](source/42003_2025_9166_MOESM3_ESM.xlsx)、[本地补图](source/42003_2025_9166_MOESM1_ESM.pdf)。Figure S11 第 4–11 行和 18–25 行。两部分均为零加七个正浓度。每块含 12 列，依次四组三孔。X 三个块，Y 四个块。按同实验内每种标识的两列组三孔均值作差，X 用该次 VUN400 差值末点归一，Y 用 VUN700。只检查图示一致性，不据此识别“GD 301”或宣布精确还原软件流程。第 21 项用过相同工作簿的 S10，未找到此前使用 S11 数值做此分析的记录。
3. Saleeb 等，[Single-molecule validation and optimised protocols for the use of secondary nanobodies in multiplexed immunoassays](https://doi.org/10.1111/jmi.70059)，Journal of Microscopy，2026。[原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC12946855/)及[数据记录与补充说明](https://doi.org/10.5281/zenodo.14945366)。[工作簿原件](https://zenodo.org/records/14945366/files/Supplementary%20table%202%20-%20Raw%20data.xlsx?download=1) 在本地改名为 [Zenodo14945366_S2.xlsx](source/Zenodo14945366_S2.xlsx)，字节未改，MD5 与记录的 0d2b8beea61d28353211fe52d29cec84 一致。使用 SFig 2A–H，原表 E 标签为 SFig E，G 标签带尾空格。A 至 H 各自保留 524、521、668、516、507、520、523、519 个视野。C 有 9 个位置，其余为 7 个。B 列重复编号 1 至 3 仅在同一面板内使用。四舍五入仅用于显示。每一视野的原始行号、E/D 等权均值和按计数汇总的比例均可在 [imaging.json](source/imaging.json) 查到。

数据所有权归原作者。原论文开放许可可由各原文查阅。未改动原工作簿和补图 PDF，所生成的比较与图解为二次分析。工作簿摘要、各结果文件的校验值在交付包 SHA256SUMS.txt 中。

## 未纳入的近邻资料

- [α7 受体研究](https://doi.org/10.1038/s41467-023-41734-4) 的 Figure 6 可见两组细胞反应，横轴为另一配体，有缺项且未核实实测零点或细胞间配对。没有作为纳米抗体本身的重复剂量对照。
- [PTH 受体研究图 4](https://doi.org/10.1038/s41467-024-49068-5) 可核实六个正浓度，每位置只有两项响应，未见满足条件的同一系列多次实验。
- [eLife 图 2 数据](https://elifesciences.org/articles/54208/figures) 中探针为另一配体作用下的信号读出。七个正浓度、部分缺项，不能作实测零点校准。另有此前项目已筛查的同类期刊数据。未对这些不满足同条件重复对照定义的读数进行本项横移推断。
