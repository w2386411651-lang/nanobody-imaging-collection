# 纳米抗体前期研究 16　如何解释结构与结合百分数

[两页中文简报](output/pdf/nanobody_heatpath_zh.pdf)　[可离线调节误差](index.html)　[研究结果](研究结果.md)　[证据与计算](证据与计算.md)　[问题与分析计划](plan.md)

**重要口径补充**　早先 Vincke 表 2B 三项分析的 17.55 个百分点是跨热历程换算的表内误差下限。原文的 CD 和活性测量经历不同加热过程。同一行不能作为同一次冷却后结构与结合比例的证明。本次新增 Omidfar 表 1 是升温阶段结构组成，同样不能充当上述独立复验。

## 原表和排除依据

- [Omidfar 等，2007，DOI](https://doi.org/10.1042/BA20060104) · [书目](https://pubmed.ncbi.nlm.nih.gov/16848761/) · [可检索的全文副本](https://www.academia.edu/112583611/Studies_of_thermostability_in_Camelus_bactrianus_Bactrian_camel_single_domain_antibody_specific_for_the_mutant_epidermal_growth_factor_receptor_expressed_by_Pichia)。第 48 页表 1，两次核查均依赖同一份数字文本，未取得第二份独立出版版面。第 43、45–46 页的方法和正文区分升温阶段的组成、冷却后的光谱和另一路结合测量。原表 [reported.csv](reported.csv) 中 V 是一种单域抗体，G 是原文整抗 IgG2–IgG3 对照。两者各六个温度行。最后五项均为百分数，只有前四项应合计 100。不把同一材料的六个温度算作六种纳米抗体。
- [Vincke 等，2009](https://doi.org/10.1074/jbc.M806889200) · [方法，第 3 页](https://bib-pubdb1.desy.de/record/92374/files/J.%20Biol.%20Chem.-2009-Vincke-3273-84.pdf#page=3) · [表 2B，第 5 页](https://bib-pubdb1.desy.de/record/92374/files/J.%20Biol.%20Chem.-2009-Vincke-3273-84.pdf#page=5)。沿用本地已有的 [table2b.csv](table2b.csv)，按原表编号记录十行。第 2 行结合未测，主分析九行。第 6 行熔解温度缺失不影响本次两项分析。两行的 ND 均未填零。
- [Dumoulin 等表 5](https://orbi.uliege.be/bitstream/2268/22269/1/Dumoulin_2002.pdf#page=11)的结合端是表观亲和力比，非上述 ELISA 活性百分数。[Ewert 等表 1](https://plueckthun.bioc.uzh.ch/wp-content/uploads/Publications/APpub0219.pdf#page=4)给出了四份活性与荧光恢复概括，没有四个对应 CD 恢复数。[Ikeuchi 等图 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC8523659/#Fig2)为光谱及吸光度曲线，没有核实同口径的冷却后逐行配对。[另一份 VHH 研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC11602439/)报告部分复性，但没有给出热后功能可逆性读数。
- 本轮在公开论文及数据仓库中检索热可逆性、CD 恢复和结合恢复相关资料。未找到另一份可核实、同定义且至少四行的独立冷却后配对表。这是本次检索的边界，不断言其他数据不存在。

## 复算

在解压目录执行，前三条仅需 Python 3.12 标准库，保留断言。前两条只核对已附结果，不带 --save 时不覆盖文件。最后一条可选，另需 NumPy、SciPy，实测 2.5.4 和 1.18.1。

    python -B geometry.py
    python -B predict.py
    python -B verify.py
    python -B optional_lp.py

- [geometry.py](geometry.py) 计算固定组成、直线与平面、活性限制、变化余量和删行结果。[geometry.json](geometry.json) 中 V.frontier 对应任意两个端点活性的共同线性解释。V.activity_weight 对应强制按表中活性选混合比例。V.leave_one 用原表行号和从 0 开始的四项列索引。构造的坐标仅为数学反例，不是测得的分子成分。
- [predict.py](predict.py) 复算九行留出预测、全排列与未知行分界。[prediction.json](prediction.json) 的 full.by_row 是逐行预测，baseline 是不含未知行的九行拟合对它给出的预测。真实活性仍缺失。
- [verify.py](verify.py) 独立验证构造、对偶界、留出误差和插值范围。[optional_lp.py](optional_lp.py) 用线性规划重算两组的四个极值及 V 组逐一删行的六个极值。网页中的结构余量和活性余量可分别调节，第二页未知行滑块是单独问题。
- [计划](plan.md)记录哪些数值已被预览。三行插值证明、连续区间界限、强制比例的双重检验、删行权重和未测值折点分析为事后数学检验。它们不是预先独立确认的生物机制。

随包提供 SHA256SUMS.txt，覆盖清单之外的全部交付文件。未分发论文全文。全部为既有材料的本地 AI 再分析，未发表。
