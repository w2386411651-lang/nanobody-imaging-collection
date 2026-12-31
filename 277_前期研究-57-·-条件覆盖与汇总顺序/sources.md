# 来源、数字位置与复用关系

这里只分发数值摘录、定位方法与复算材料。三个工作簿只读，各自的提取程序启动时先比对 SHA-256。原始出版物保留其各自的权利与署名。不同论文的条件、对象和终点均未合并。网页与离线资料以图号和表号相互定位。

## Cao 等，2022

[论文与图 4](https://www.nature.com/articles/s41467-022-28507-1#Fig4) · [PubMed](https://pubmed.ncbi.nlm.nih.gov/35145136/) · [原图 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC8831599.1/41467_2022_28507_Fig3_HTML.jpg) · [原图 4](https://pmc-oa-opendata.s3.amazonaws.com/PMC8831599.1/41467_2022_28507_Fig4_HTML.jpg) · [来源工作簿](https://pmc-oa-opendata.s3.amazonaws.com/PMC8831599.1/41467_2022_28507_MOESM3_ESM.xlsx) · [正文 XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC8831599.1/PMC8831599.1.xml)

- 工作簿 SHA-256 为 `db86f488a8ba0c16fbeedabcd0bb06e4b7991eede28c763fca094feae219c4c6`。核对的 XML 为 `55746a43c286d9599b901db787eb64be0a49f8b6c15ab87f2e1d5f81c0724d02`。
- Figure 3c、4c 的 N12:O19 以及 Figure 4d、4e 的 L12:M18。前两张的数值由 nM 转为 µM 后才比较。四表索引列标题相同，按不同标签值从低到高编码为 −1 至 4。4d 在工作表中按 3、2、1 出现，4e 按 4、3、2 出现。原值和公式分别在 [cao.csv](source/cao.csv) 与 [cao_stats.csv](source/cao_stats.csv)。
- Figure 4g 的 B5:E12 及 B24:E30。B 列用来核对标签，C:E 是百分数尺度的信号。U＝上块，V＝下块。六个共同数值标签按 U 首次出现顺序另编为 1 至 6。U 第 12 行为第 7 标签，V 没有对应行。两个单列标明 control 的行 13、31 无数值标签，排除于两个比较口径。保留所有非正读数。取数见 [signal.csv](source/signal.csv)。图注的 n＝3 适用于这里的信号，不能把 4d、4e 的三行跨条件拟合值同样解释。
- 同一工作簿曾用于 2026 年 12 月 28 日的其他专题，其中包含 4g 信号的不同分析。这里新核对的是四个拟合列、六对排序和权重边界。没有把这个工作簿作为完全未见的盲测。

## Suresh 等，2025

[原文](https://doi.org/10.1016/j.jbc.2025.110886) · [图 4E、H](https://pmc.ncbi.nlm.nih.gov/articles/PMC12765194/#fig4) · [方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC12765194/#sec3.17) · [工作簿](https://pmc-oa-opendata.s3.amazonaws.com/PMC12765194.1/mmc2.xlsx) · [补充表 S1，文件第 6 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC12765194.1/mmc1.pdf#page=6)

- 工作簿 SHA-256 为 `550c6fa045e697b155e0521ccaf53349188d96e8f461d8106a61dddf0262c743`，补充 PDF 为 `dd4ed46699c4a96dbbb1edc0cbd52aef35e5b966d90321e59cd444a8277b6901`。第 8 表 P2:T8、第 10 表 V11:Z16。层标签分别在 P、V 列，X、Y、Z 依次提取自 S、T、R 及 Y、Z、X。按存储数字计算。
- [visible.csv](source/visible.csv) 沿用第 56 项的组内编号。跨组必须重排。A 是 E 表第 3、4 行，对应 H 表第 14–16 行。B 是 E 表第 5、6 行，对应 H 表第 12、13 行。E 的第 7、8 行在 H 的参数区没有同标签数值。H 曲线区不能补作参数行。没有把工作表顺位当作条件。
- [table.csv](source/table.csv) 沿用第 56 项手工核过的补表第 9、10 条、正文中心和图注计数。补表按页内表题定位。当前复算主分析从逐行数据开始，未依赖该手工摘录。图注与补充材料计数的差异也见于[预印本第二版](https://pmc.ncbi.nlm.nih.gov/articles/PMC12747262/#F4)和[该版补充资料](https://pmc-oa-opendata.s3.amazonaws.com/PMC12747262.2/media-1.pdf#page=6)，原因未查明。前期工作簿已见，属于开发材料。

## Götzke 等，2019

[原文](https://www.nature.com/articles/s41467-019-12301-7) · [开放正文](https://pmc.ncbi.nlm.nih.gov/articles/PMC6764986/) · [补图 6c，第 7 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC6764986.1/41467_2019_12301_MOESM1_ESM.pdf#page=7) · [工作簿](https://pmc-oa-opendata.s3.amazonaws.com/PMC6764986.1/41467_2019_12301_MOESM4_ESM.xlsx)

- 工作簿 SHA-256 为 `132f30dcb6fdabbc36c4805bfb4f83a9783e2b402e1fe5bc17798151f247f775`，补图 PDF 为 `e87cdd873642e96ba4162a36e2aeb1334f5192a9f1db6fba0172d096cefecf59`，正文 XML 为 `cd833bd2533028759eb9ac81cb26b2b40623ee6ba28b06ce4dfd4ccacdcb993a`。
- 第 3 表 Supplementary Figure 6，D:F 列，第一组 A 取 5、9、13、19 行，第二组 B 版取 26、30、34 行，C 版取 40、44、48 行。这些名称仅在本材料内有效。A 的第一种行标签有三条，另一种有一条，B 和 C 没有与 A 相同的标签。第一组三行分析仅指 A 的前一层，不能与 B、C 配成对。
- 核对 J3:M10、J25:M34 的单元格引用和缓存数值。共享公式由主公式沿行列位移还原。见 [tag.csv](source/tag.csv) 及 [tag_stats.csv](source/tag_stats.csv)。M 为 K/J 复核列。L 为直接列出的常数。第一组 L7 空白，L8 均值也落入 L9 的引用范围。第二组两个分块的原行标题序号分别为 1、2、3 和 1、2、2。S27、S28 的静态标记分别为 4、3，同补图计数。不能据此恢复两版间的逐次对应。
- 选择时已有公式范围和两分块的线索，具体数值随后读取。此材料用于检查另一团队的汇总一致性，不是 Suresh 组间效应的独立重复。

## 统计前例

[分式优化边定理，Cambini 与 Martein，第 175 页](https://convexoptimization.com/TOOLS/GeneralizedConvexity.pdf#page=178) · [出版社章节](https://link.springer.com/chapter/10.1007/978-3-540-70876-6_8) · [Cohen 与 Fausti，定理 2.6](https://arxiv.org/pdf/2309.02413#page=6)。具体推导与本地检验见 [方法](methods.md)。分层分布变化造成的顺序差异在统计学中早已有研究。本例的两端缺失使它区别于每层都有两组的经典例子。
