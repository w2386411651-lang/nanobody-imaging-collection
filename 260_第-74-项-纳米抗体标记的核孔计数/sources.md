# 证据来源与原件核查

## 单细胞三维档案

Rafal Kowalewski, Susanne C. M. Reinhardt, Isabelle Pachmayr, Shuhan Xu, Luciano A. Masullo, Ralf Jungmann. [Molecular mapping in DNA-PAINT via modified Gaussian Mixture Modeling](https://doi.org/10.1038/s41467-026-70198-5). Nature Communications (2026). [PMC 正文与附表](https://pmc.ncbi.nlm.nih.gov/articles/PMC12976027/) · [作者在 Zenodo 的公开数据](https://doi.org/10.5281/zenodo.18429674)。

原图 3 的材料为一个细胞中用抗 GFP 纳米抗体标记的 Nup96。每个核孔有核质侧和胞质侧两环，每环八个方位，每个方位对应两个相邻位置。图 3b 引用相邻结构位置距离 10.9 nm。作者说明 GA 对核质环的整体重建较差。该差异可能影响定向和分段，不可由调整点数去除。

[补充表 4，PDF 第 26 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC12976027.1/41467_2026_70198_MOESM1_ESM.pdf) · [源工作簿](https://pmc-oa-opendata.s3.amazonaws.com/PMC12976027.1/41467_2026_70198_MOESM7_ESM.xlsx) · [原件摘要](source/papers.csv)。工作簿 Supp. Figure 13 中 B3:C6 为胞质环，E3:F6 为核质环。四档是零、一、二和两个以上，不给出最后一档的确切点数。与补充表的四行逐格核对。图 3f 的 A3 至 D3 是双点段百分数。对 A 至 D 列分别用表列双点段除以 8 倍标称孔数，乘 100，误差均小于 0.000001 个百分点。不能由此确定未列段的原始状态。[原表摘录](source/published.csv)。

数据包 g5m.rar 全长 10,708,357,550 字节。只读取快速索引及选定成员，未声称整包校验。[成员清单](source/members.csv) 记录相对路径、从零开始的索引号、压缩档案字节偏移与跨度、解压后 CRC32、字节数和 SHA-256。逐项核对压缩头与索引、解压后 CRC32 和长度。未运行原档案中的脚本。

|材料|GA|G5M|使用范围|
|---|---|---|---|
|原视野中心|299|219|在各自的表中查找同一高度和位置精度，取回原始位置|
|局部原始点|295|217|读取 originalLocs 中的相对横纵位置、高度和精度|
|第 12 次对齐|254|127|已对齐的坐标，最后一列为孔号，首三列为纳米坐标|
|分环位置|257、256|130、132|以孔号和高度交叉核查第 12 版两个环的分组|
|各次导出|同目录 1 至 12|同目录 1 至 12|每一行与局部记录的组号和精度核对，多版只作敏感性分析|

以档案表中数值格式计算，原视野 z 和 lpx 乘 130 后的组合在两个表内分别有 11,786 和 15,658 个唯一值，与各自总行数完全相等。这里的组合为 (z,130×lpx)，与原视野 x、y 转为纳米时一样采用单精度乘法。逐点用该键找回来源，再减局部坐标。每个孔内所有点给出完全相同的横纵平移。第 12 版分环文件中，G5M 标为 CR 的组对应负 z，NR 对应正 z。GA 文件标为 lowz 和 highz，按同一坐标约定分别列为 CR、NR。交换两环名称不影响整孔结果。若有其他轴定义，应重查分环名称。

2026 论文及该档案分别按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 使用。本文摘录了数字，调整列名、单位和索引，并重新配对、统计和绘图。原作者没有被请求认可本次解释。第 12 版的图是坐标渲染，没有将原图做像素反演。

## 独立来源和最近的工作

- [Thevathasan 等，Nature Methods，2019](https://doi.org/10.1038/s41592-019-0574-9) 用核孔作为结构参照，并讨论在二维合并方向上从有无定位反推有效标记率。原文登记 S-BSST257，现公开档案 [S-BIAD8](https://www.ebi.ac.uk/biostudies/studies/S-BIAD8) 的 [文件清单](https://ftp.ebi.ac.uk/biostudies/fire/S-BIAD/S-BIAD0-99/S-BIAD8/Files/smlm_data.tsv) 可逐表查证。使用全部 28 份 GFP 纳米抗体来源的计数文件，已核对远端长度。一个中断文件经 4,096 字节重叠校验后补齐。[源表清单、摘要与网址](source/ref_sources.csv)。只提供衍生统计。详见 [二维资料说明](reference.md)。
- 2026 论文引用的 47% 标记效率来自 [Hellmeier 等，2024](https://doi.org/10.1038/s41592-024-02242-5)，即上一个专题使用的论文。不能把这一外部近似值当作本次 942 对孔中每个位置的真值。2026 年工作和 2024 年工作有作者重合。
- [Chao 与 Jost，2012](https://doi.org/10.1890/11-1952.1) 讨论了稀释比较中样本数量与覆盖程度的区别。本文只使用有限总体无放回计数，未套用物种覆盖率估计。双点段的概率式来自基础组合计数。

查阅了 Nup96、核孔标记率、不同点定位算法、G5M、GA、等量抽取与双点计数相关文献。本次检索支持开展上述配对核验，无法据此确认首创性。
