# 来源、标识匹配和边界

2026 年 12 月 29 日，统计重分析。本地核验用作者公开材料。计算包内只保留所需的数值与标识核对结果，没有序列或生物实验设计。行号从首条数据起按 1 编号，不含表头。归档编号、手选表行号和基准表行号是三种不同的编号。

## 论文和可复核档案

[NanoMelt 原论文](https://doi.org/10.1080/19420862.2024.2442750) · [期刊正文](https://www.tandfonline.com/doi/full/10.1080/19420862.2024.2442750) · [PMC 公开 XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC11730357.1/PMC11730357.1.xml)。本文核查图 2b 及图注、Melting curve fitting 段和式 (1)。图注写出两次测量、平均值和误差条，汇总数字约 0.26°C。方法段说明主用 350 和 330 nm 分别拟合的中心温度均值，有些样品改用比值。作者已经指出比值与单通道可能相差约 3°C。本项不把这个既有观察称为新发现。

原作者 GitLab [固定版本](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/tree/dc6a141f767aa1d913eb439b49f4df3563feca25/notebooks/data)，提交号 dc6a141f767aa1d913eb439b49f4df3563feca25。采用以下四个文件。

- [手选读数表](https://gitlab.doc.ic.ac.uk/api/v4/projects/sormanni-lab%2Fnanomelt/repository/files/notebooks%2Fdata%2Fmanually_selected_full_study_all_temps.csv/raw?ref=dc6a141f767aa1d913eb439b49f4df3563feca25)的 D1、D2、Avg Tm 与 Std Tm。主分析包括 129 行中全部四格齐全的 100 行。单通道两次之间的逆序计数在前期其他研究中已检查，本项检验跨测次的通道差。
- [原图绘图记录](https://gitlab.doc.ic.ac.uk/api/v4/projects/sormanni-lab%2Fnanomelt/repository/files/notebooks%2Fnanodsf_plots.ipynb/raw?ref=dc6a141f767aa1d913eb439b49f4df3563feca25)的图 2b 部分。只读取文本，确认数据路径、排序字段、误差条来源、均值和文件名。未重新执行来源笔记本。
- [作者存档的拟合数组](https://gitlab.doc.ic.ac.uk/api/v4/projects/sormanni-lab%2Fnanomelt/repository/files/notebooks%2Fdata%2Fnanomelt_fitted_results.pkl/raw?ref=dc6a141f767aa1d913eb439b49f4df3563feca25)。只从核验过摘要值的文件静态提取已知字段，未运行归档内对象。47 个标识各 2 份，顺序按文件出现先后。94 份归档包含比值迹、两个校正通道和各自拟合网格。只有 35 个标识与手选表逐字匹配。按出现顺序对应 D1、D2，59 个采用双通道的测次与原表相差最多 0.00000048°C，10 个采用比值的测次相差最多 0.00000261°C，剩下 1 个在手选表空白。对 29 个双通道配对，反向对应时各自四格的最大偏差均至少为 0.02684°C。没有替换失败的标识或利用温度强行配对。
- [640 项基准表](https://gitlab.doc.ic.ac.uk/api/v4/projects/sormanni-lab%2Fnanomelt/repository/files/notebooks%2Fdata%2Fdataset_640.csv/raw?ref=dc6a141f767aa1d913eb439b49f4df3563feca25)。手选表名称只剥去开头整数和一个空格，匹配基准表 name。129 行中 101 行能唯一匹配，均与两位小数精度相容。匹配分析是事后补充。在本项 34 个两次完整重拟合的样品中，33 个得到唯一对应，手选表 80 号未得到唯一对应。参见[匹配清单](source/keycheck.csv)。

[独立光学数据来源](https://doi.org/10.1038/s42003-025-09458-x) · [原始工作簿](https://pmc-oa-opendata.s3.amazonaws.com/PMC12881589.1/42003_2025_9458_MOESM4_ESM.xlsx)。2026 年 frataxin 论文图 5 采用染料荧光。Figure 5 中 A 配 B:C、D:E 为两个蛋白对照。M、S、Y、AE 分别配紧接的四列，前两列单独纳米抗体，后两列复合物。前 3 组和对照取行 2–301，最后一组取 2–322。AE 表头留空，按相邻组版式、数值范围、行数判为最后四列的横轴。第一点至第二点回退，主分析保留，另按计划去首点检查。未把缓冲液作为独立样品。A1–A4 与 B1–B4 依表格顺序，P1、P2 为对照。采用同一公式做压力测试，未认定原作者使用该公式。

## 既有方法与贡献边界

- [Bland 与 Altman，2007](https://www-users.york.ac.uk/~mb55/meas/bland2007.pdf#page=5)讨论含重复观测的方法比较、个体与方法交互项。四格平方和分解和同一对象配对均有成熟理论。
- [Žoldák 等，2017](https://doi.org/10.1002/pro.3170)已研究强度比值可能偏移。这里比较通道间相对差异、误差条口径及同一归档的温标敏感性，不把比值视为独立金标准。
- [蛋白展开热力学及模型综述](https://www.mdpi.com/1422-0067/24/6/5457)与[两态模型分析](https://doi.org/10.1017/S0033583516000044)说明平衡热力学解释下的绝对温标。[NIST 的 SI 定义](https://www.nist.gov/pml/special-publication-330/sp-330-section-2)给出摄氏和开尔文的原点关系。
- [Golub 与 Pereyra 的变量投影工作](https://doi.org/10.1137/0710036)是把线性系数消去后拟合非线性参数的先例。切线及隐式导数均有既有数学基础。此处以这两种工具量化已发布读数的系统敏感性。定向检索没有确立本研究的优先权。

复算只检验这些确定版本，不声称涵盖作者所有原始数据、历史流程或当前线上模型。所有第三方资料的署名、再分发和使用许可归相应原作者及发布方。本地包不作为预印本或投稿版本。
