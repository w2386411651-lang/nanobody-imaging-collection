# 数据来源与可核查程度

Rafal Kowalewski, Susanne C. M. Reinhardt, Isabelle Pachmayr, Shuhan Xu, Luciano A. Masullo, Ralf Jungmann. [Molecular mapping in DNA-PAINT via modified Gaussian Mixture Modeling](https://doi.org/10.1038/s41467-026-70198-5). Nature Communications (2026). [PMC 正文与附表](https://pmc.ncbi.nlm.nih.gov/articles/PMC12976027/) · [作者在 Zenodo 的公开数据](https://doi.org/10.5281/zenodo.18429674)。

## 同一论文的两类材料

图 3 的抗 GFP 纳米抗体标记 Nup96 来自一个细胞。这里复用第 74 项公开数据重算的 [942 对核孔分段表](source/pores.csv)，其 SHA-256 为 `52deb76b8d75fb0f6c4a8f628f2cd5c0016ca7bc6eebabf7d9db75bef1595b6a`。在原始视野里，两路中心互为唯一最近且相距不超过 30 纳米，排除复用原始定位行的孔。第 12 次对齐按高度分两环，各路各环以全体点的八阶相位分为八段。该表来自公开坐标的独立重建。未得到作者确认的逐孔对照，不能从总表确定段与段的对应，也未能从原档案复原论文所有汇总读数。上一项保留了空间配对、角度和边界核验。

图 2i–k 为同一研究中的二维标尺，固定 3×4 个位置，间距 10 纳米。正文以约 6% 缺失估计平均约 11.3 个位置。六组分别对应同一样品的不同成像条件，每种条件一次。只在同组内比较，不假定不同组的对象可以逐一对应。[源工作簿](https://pmc-oa-opendata.s3.amazonaws.com/PMC12976027.1/41467_2026_70198_MOESM7_ESM.xlsx) 的 Figure 2k 工作表 F2:J7 用于核实数字。校验值 `096a5a9681f2c92ec1cd4835ec6e1f65b0c47bf7b977dedf30715141500ba4f5`。各组的列位置、整数假设和舍入规则详见[分母推导](moments.md)。

[原档案](https://doi.org/10.5281/zenodo.18429674)中 g5m.rar 全长 10,708,357,550 字节。本项只读取快速索引和 38 个相关成员，按成员验证大小与 CRC32，保留解压后 SHA-256。未做整包校验。[清单](source/members.csv)有原路径、索引和字节范围。编号对应本次清单，非论文原编号。

|组|相对间距约值|定位行|GA|G5M|共同输入数|
|---|---:|---:|---:|---:|---:|
|A|1.71|68|73|71|247|
|B|2.29|85|90|88|270|
|C|2.91|102|107|105|343|
|D|3.55|17|22|20|254|
|E|4.76|34|39|37|303|
|F|5.99|49|54|52|360|

输入取带 filterframe 的共同定位表，算法取其对应的 centers_filter 文件。每路索引号减一对应没有最后 filter 后缀的版本。另核对 F 的 55、56 号文件。没有把 valid_picks.yaml 内的名单当作两路计数的共同分母。工作簿标签与实际整数计数解释的差异、帧筛选及最终版本均可能影响重建。[逐版本均值](source/counts.csv)与[子集条件](denominator.csv)分别列出。

原论文与 2026 年数据档案按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 引用与再利用。本次调整名称、单位和索引，提取数值，重新配对、拟合参照、推导、统计并重绘。文中阈值及反例由本地重算得到，原作者未对这些解释背书。

## 与已有方法的关系

- [Thevathasan 等，2019](https://doi.org/10.1038/s41592-019-0574-9) 将核孔用作结构参照。第 74 项复核过其二维档案，二维投影与本次分环的双点读数不等价。
- [Jungmann 等，2016](https://www.nature.com/articles/nmeth.3804) 用空间可分的标尺读数比较计数结果。[Strauss 等，2018](https://www.nature.com/articles/s41467-018-04031-z) 研究了标称位置与实际可寻址程度。这里不把 12 个设计位置视为 12 个已经逐个证实的真实点。
- [Sage 等的定位软件评测](https://bigwww.epfl.ch/publications/sage1903.pdf)及[评测指标说明](https://srm.epfl.ch/srm/metric.html)区分匹配、漏检、多报与定位误差。已知真值时可以据此评分。这里对称错配与 Jaccard 只反映给定参考网格下的相容性。
- [最大若干项之和的优化](https://www.sciencedirect.com/science/article/pii/S0020019002003708)已有数学研究。本次用有序和的阈值表示计算离散旋转下的极限，给出完整推导和数据上的可达证明。没有主张发明该通用数学恒等式。

本次查阅了核孔结构参照、分子计数、标尺位置可用性、定位软件评测和有序和优化工作。最可核查的新增内容是指定档案中随配对约束变化的临界数及具体名单。检索不足以确认全球首创性。
