# 数据出处与版本核查

2026 年 12 月 30 日。本项只提取已发表的匿名数值、汇总量和状态标记。所有比较都在同一研究的同一测量口径内进行。编号相同不保证来自同一批物理样品，同一组的不同读数也未必按实验编号一一对应。

## 1　板上信号与表观亲和力

[Dal Maso 等，Nature Communications，2025，图 1](https://www.nature.com/articles/s41467-025-60134-4#Fig1) · [正式图 PDF 第 3 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC12117155.1/PMC12117155.1.pdf#page=3) · [原始档案](https://zenodo.org/records/11084812)

- [图 1A 工作簿](https://zenodo.org/records/11084812/files/DalMaso_et_al_Fig1A.xlsx?download=1) 的 Feuil1 第 18–37 行，B 为原编号。C、E 为两种条件的板上信号均值，D、F 是对应的对照，I–L 是各自离散量。原文图注注明三次独立实验的均值和标准差。图上有散点，本分析不从散点推定逐次测量值。第 16、17 行是整图阳性和阴性对照，不纳入 20 组。第 53 项已分析本工作簿。
- [图 1C 工作簿](https://zenodo.org/records/11084812/files/DalMaso_et_al_Fig1C.xlsx?download=1) 中 Feuil2 的 A5:C14 和 D5:F14 是左右两个并列的编号及其两种条件。第一条件用 B 和 E，第二条件用 C 和 F。每个编号均与图 1A 的 B 列及本簿分表核对。原表单位 nM 与 µM，统一换算到 nM。两个星号仅表示更换了处理条件，不能当作原条件的精确数字。NBD 为该测定未检出结合，NM 为未测量。约号另标。第一条件数值为三次测量的均值和 SD，第二条件为单次测量，两者的测量方向也不同。实际分析范围见[输入表](source/observations.csv)。
- 归档的三个分表之间，第一条件报告值和 SD 逐格一致。第二条件明细有两处斜杠，程序按合表对应的 NBD 对位，不把斜杠解释为独立的未检出证据。依据正式图逐格检查，两条件共 40 格中 39 格一致，18 个数值（含其他处理和约值）、11 个 SD、单位与星号均相符。唯一差异是第二条件合表 **F9**。附件为 NBD，正式图为 NM。F10 均为 NBD。
- [正文第 8 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC12117155.1/PMC12117155.1.pdf#page=8)列出的六组与正式图一致。[补图 S14，第 18 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC12117155.1/41467_2025_60134_MOESM1_ESM.pdf#page=18)有五组定量读数。现有证据不能说明差异的原因。保留工作簿原标记，在[检出对照](detection.csv)中并列报告附件口径 NBD 与正式图口径 text_NBD。主分析、第二条件的所有定量比较均不受 F9 影响。
- 图 1A 和 1C 两个原始文件的 SHA-256 分别为 `70841e81aa4fe371c18f3735ebd155ac0a34500898406dabd44ee4a1dd133b05` 与 `5c40a508d85e63d266acefae75f2100986b8116aee2e4a57d1ef100a8fc0f01f`。

## 2　荧光标签工具的两种测量背景

[Fridy 等，Nature Methods，2014，表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC4272012/#T1) · [期刊排印 PDF 第 4 页](https://lab.rockefeller.edu/chait/assets/file/14_Fridy_NM.pdf#page=4) · [作者手稿 PDF 第 23–24 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC4272012.1/PMC4272012.1.pdf#page=23) · [开放 XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC4272012.1/PMC4272012.1.xml)

仅用表 1 第一段 25 个单域编号的第 3–5 列，排除其后的组合及另一标签系列。第 3 列是以 nM 计的解离常数。第 4、5 列是两个背景中的信噪比，分别来自酵母和人源细胞中两种不同的标记蛋白。表中未列出逐次数字。背景同时改变了多个因素，不能将结果归因于某一因素。

| 取数口径 | 第 3 列 | 第一背景有效行 | 两背景都有效 |
|---|---|---:|---:|
| standard，主口径 | 默认表面等离子体共振测量（SPR） | 19 | 7 |
| standard_only | 同上，另去掉双方法行 | 18 | 6 |
| footnote | 仅用脚注所示微珠测量 | 7 | 2 |
| merged | 两种方法合并，首行取默认方法 | 25 | 8 |
| merged_alt | 两种方法合并，首行取脚注方法 | 25 | 8 |

期刊脚注 a 对应手稿脚注 1。第 1 行第 3 列有两个数，前一个带脚注。XML 的 xref 不是末位数字。第 5 列有 17 个 ND，排印版明确为未测定，本项一律保留缺测。两份 PDF 和手稿 HTML 中的 75 个原始单元格均与[提取表](source/signal.csv)相符。第一列编号依据 XML 的 tbody 顺序，从 1 开始。

| 原件 | SHA-256 |
|---|---|
| XML | `bf4600e4b755d72f7778187bca5894191ab32d39f2dd36d777f88790f65f5f9f` |
| 排印 PDF | `847ee283166cae664fa4184b94eb62cf6fcf631896292c23179191cbaae1b2c2` |
| 作者手稿 PDF | `5db72f7da3a4aab63624b5bbd4fb6c1a8ea7c1a9487d9deaaa9a23b8baf7b451` |

## 3　已有方法与本项范围

[区间序的表示理论](https://www.lehigh.edu/~gi02/fishburn.pdf)涉及两个分离区间的先后关系。[Diaconis 与 Graham](https://mathweb.ucsd.edu/~ronspubs/77_04_spearmans.pdf)给出排列位置绝对差与逆序数之间的不等式。[Zeng 等的工作](https://arxiv.org/abs/2501.11696)研究有缺失值时的位置差界，[bosfr 文档](https://cran.stat.auckland.ac.nz/web/packages/bosfr/refman/bosfr.html)也给出由此约束 Kendall 统计量的做法。本文对一列完整、另一列部分记录的特殊情形直接计算同向对数。所用基准独立实现了相应的数学不等式，并非运行该软件包得到的原样输出。

两篇原文均讨论了总体趋势。这里核对的是严格反例、同一组反复使用产生的约束、同编号跨背景差异及未测量组的边界。两篇论文未使用同一套测量，不能视为独立复现同一数值。没有证实方法或应用的学术优先权。
