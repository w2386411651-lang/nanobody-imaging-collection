# 原表、范围和既有工作

分析日为 2026 年 12 月 30 日。所有数值来自已发表的体外研究表格。小数尾零和指数决定各自的末位。行号从表体第一行起算，不采用分子名作编号。仅交付汇总及数学证明，不分发论文附件。证明用的正数向量全部为构造例。

## Fridy 等，2024

[A new generation of nanobody research tools using improved mass spectrometry-based discovery methods](https://doi.org/10.1016/j.jbc.2024.107623)，JBC。[表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11401214/#tbl1) · [归档 PDF 第 7 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC11401214.1/PMC11401214.1.pdf#page=7) · [方法第 12 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC11401214.1/PMC11401214.1.pdf#page=12) · [早期排版第 30–31 页](https://lab.rockefeller.edu/chait/assets/file/2024%20Fridy%20JBC.pdf#page=30) · [附图](https://pmc-oa-opendata.s3.amazonaws.com/PMC11401214.1/mmc1.pdf) · [归档 XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC11401214.1/PMC11401214.1.xml)。

从 XML 表 tbl1 的 40 个表体行提取。列 2–4 按表头依次作 X、Y、Z，列 5–7 为对应 SEM，第 8 列为 n。两个速率的表头单位似与列名相反。若照其单位相除将得到 M⁻¹ 而非表中 K_D 的 M。第二篇的速率单位与常用约定一致。仅按数字及列名计算，保留这一疑点。核对两版表的科学记数与单侧上界符号，未据其他版本改值。未在核查到的方法及代表性曲线中找到逐行配对数据、每项 SEM 来源与传播次序的完整说明。

主要工具组 A、B 为 1–12、13–21，纳入 10+8 行。扩展 C、D 为 22–29、30–40，纳入 8+6 行。5、11、13、36 只有上界，34–35、38–39 属两阶段模型，均不进 32 行判定。第 19 行的三个误差数字与第 16 行显示相同，本分析前已知此线索。不能由此认定原因。XML 的 SHA-256 为 `8e16b026daa7f5787826615a081f94723ef44cac9c866e74b8abc0c4eef9425b`。

## van Schie 等，2023

[GlycoVHH](https://doi.org/10.1080/19420862.2023.2210709)，mAbs。[表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC10208171/#t0001) · [归档 PDF 第 6 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC10208171.1/PMC10208171.1.pdf#page=6) · [方法第 13 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC10208171.1/PMC10208171.1.pdf#page=13) · [归档 XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC10208171.1/PMC10208171.1.xml)。

表 t0001 的末六列按 Z 均值与 SD、X 均值与 SD、Y 均值与 SD 排列。对照 PDF 与 XML 的 8 行 48 个数字。表注明确三次，方法文字提到两或三次，未找到逐行其他 n、SD 分母或汇总先后顺序。主分析按表注取 3，另以全表 2 重算。材料来自另一团队，使用 BLI，第一表用 SPR。两者不构成控制其他因素后的仪器比较。XML 的 SHA-256 为 `165a4153c22670a525e787fe9d247d64c7f032a8a3beab5f4d6dea0cbba55bae`。

## 与既有方法的关系

- [NIST TN 1297 附录 A](https://www.nist.gov/pml/nist-technical-note-1297/nist-tn-1297-appendix-law-propagation-uncertainty) 给出含协方差的一阶误差传播。对 b/a 求偏导可直接得到 P 的相关项扩展。一阶关系不能保证精确等于逐次比值的样本误差。
- [PathOS 的一致性检查综述](https://handbook.pathos-project.eu/sections/5_reproducibility/consistency_in_reported_numbers.html) 讨论 GRIM、GRIMMER、SPRITE 等工作。[SPRITE 原始预印本](https://doi.org/10.7287/peerj.preprints.26968v1) 和 [rsprite2 文档](https://cran.r-universe.dev/rsprite2/doc/manual.html) 涉及离散回答的可行分布。这里的读数可取连续正数，三列逐次有精确的乘积关系，额外问题是两个算法的可行集合是否相交。没有做穷尽的优先权检索，未主张首创。

内部计划见 [plan.md](plan.md)，未公开注册。在观察两表的计算结果后补做精确集合交集、重复数分界、同值构造和投影加强证明。这些是探索性结果。材料不是按结果随机抽取，不据此比较仪器优劣、推断研究质量或指称作者错误。
