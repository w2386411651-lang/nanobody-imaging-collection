# 可追溯来源与边界

## 新增逐次数据

[Suresh 等，JBC，2025，110886](https://doi.org/10.1016/j.jbc.2025.110886) · [PubMed](https://pubmed.ncbi.nlm.nih.gov/41197736/) · [方法说明](https://pmc.ncbi.nlm.nih.gov/articles/PMC12765194/#sec3.17) · [图 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC12765194/#fig4) · [正文 XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC12765194.1/PMC12765194.1.xml)。

- [公开数值附件](https://pmc-oa-opendata.s3.amazonaws.com/PMC12765194.1/mmc2.xlsx) 的第 8 张工作表 R3:T8 和第 10 张工作表 X12:Z16 按 K_D、结合速率、解离速率排列。对应 P、V 列的条件按首次出现顺序匿名化，各自有 2+2+2 行和 2+3 行。原行号和存储数字见 source/visible.csv。三列为存储数值，样式为三位有效数字的科学记数形式。逐次记录包括不同条件，不自动视作同条件独立重复。第 9 表未见对应第 11 条汇总的完整三列数表，不从曲线重新拟合。
- [补充 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC12765194.1/mmc1.pdf#page=6) 文件第 6 页，页脚为 5。按页内印为 Table S1、表题为 Binding constants of the different complexes 的表定位。数据行 9、10 对应 E 和 H。最后一列给出样本数 6 和 5。倒数第二列不作为误差。相应六项数及正文数字在 source/table.csv，均以原基本单位保存。图注 n 另列 4、3。正文与汇总表差异仅报告观察，不推测原因。
- 原始文件 SHA-256 按 XML、数值附件、补充 PDF 顺序为 `e24fd73e1fb2acc44228715e4b6dd0b59d556a0951c4dbc561f4308fe64dae60`、`550c6fa045e697b155e0521ccaf53349188d96e8f461d8106a61dddf0262c743`、`dd4ed46699c4a96dbbb1edc0cbd52aef35e5b966d90321e59cd444a8277b6901`。
- [Reichert 应用说明表 1](https://www.ablelab.eu/wp-content/uploads/2012/11/ApplicationNote2-ReichertSPRSmallMoleculeBindingReproducibility3805.pdf) 与 [XanTec 的转载](https://www.xantec.com/products/spr_biosensors/application_notes_02.php) 是同一份普通模型体系的四次测量，按[表格图](https://www.xantec.com/material/images/products/spr_biosensors/applications_02.2.png)核对。仅取动力学列，平衡估计单列保留，未作同一估计值替代。第一行按显示半末位不满足逐次比值，故只测试数字实现，不拿它检验原作者的方法。另查 [ABRF 多实验室比较图 12](https://jbt.abrf.org/article/153644-the-abrf-mirg-02-study-assembly-state-thermodynamic-and-kinetic-analysis-of-an-enzyme-inhibitor-interaction.pdf#page=19)，没有把图上柱高当作精确原始数据。

## 第 55 项延续材料

- [Fridy 等，2024，表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11401214/#tbl1)。从表体第一行起计数，A、B 为首两组，C、D 为同表扩展。四个上限、四个两阶段拟合行单独留存，纳入 32 行。速率的表头量纲与列名不一致，按列名对应。原始 XML 及排版核对记录在 source/study55.zip 内的 sources.md。
- [van Schie 等，2023，表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC10208171/#t0001)。表注三次、标准差，方法另有两或三次说明，主分析固定取三次。第 55 项另测了全按两次的敏感性。两表均未核实原程序的运算流程。
- 上一项精简包校验值为 `222d34e40c7d2dcbb253e3abff57727ef90f40064d8b8150a9485e47af222cd1`。本项复算时重新解压并生成旧判定，不依赖其他研究目录。

## 方法对照

[均值之比和比值均值的比较研究](https://www.sciencedirect.com/science/article/abs/pii/S1751157713000722) 已讨论两者与分母相关性的关系。[NIST 一阶误差传播](https://www.nist.gov/pml/nist-technical-note-1297/nist-tn-1297-appendix-law-propagation-uncertainty) 包含协方差项。特定统计程序可通过变换输入测试输出关系，见[回归系统的蜕变测试研究](https://www.sciencedirect.com/science/article/pii/S016412122100159X)。上界推导用到[总变差距离](https://mathworld.wolfram.com/TotalVariationDistance.html)和[重排不等式](https://web.williams.edu/Mathematics/sjmiller/public_html/389/articles/Riasat_BasicsOlympiadInequalities.pdf#page=25)。

本次将这些原理用于误差定义和中心规则的联合审查，给出几何中心下的区间证书、已有论文逐次数据对照及程序测试的分离下界。未完成穷尽检索，不主张这些基础原理首创。
