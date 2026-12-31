# 原始来源、授权与复核范围

## 主论文与六份工作簿

Joschka Hellmeier, Sebastian Strauss, Shuhan Xu, Luciano A. Masullo, Eduard M. Unterauer, Rafal Kowalewski, Ralf Jungmann. [Quantification of absolute labeling efficiency at the single-protein level](https://doi.org/10.1038/s41592-024-02242-5). Nature Methods (2024). [PMC 正文、扩展图、补充文件与源数据](https://pmc.ncbi.nlm.nih.gov/articles/PMC11399078/) · [图 3](https://www.nature.com/articles/s41592-024-02242-5/figures/3) · [补充表 4](https://pmc-oa-opendata.s3.amazonaws.com/PMC11399078.1/41592_2024_2242_MOESM1_ESM.pdf)。

来源为开放存档 PMC11399078.1。[工作簿原始地址与逐文件 SHA-256](source/origins.csv)。下文编号取附件名 MOESM 后的数字，和文章的表号分开使用。

|编号|论文位置|本次用途|
|---|---|---|
|6、7|图 3b、3d|刺激和未刺激。H、J 为目标和参照分子数，M、O 为经校正、未校正的成对比例|
|10|扩展图 8|两个同名工作表的 L 列为逐细胞标记率。按表名和行号对齐，再核对每一行 B 至 K|
|4、8|图 1 与扩展图 4|61 与 25 个有计数的行中，12 行 B 至 N 全同|
|9、10|扩展图 7、8|36 与 45 个有计数的行中，18 行完全相同，覆盖 10 号表未刺激组全部 18 个读数|

计算区域数乘每个区域面积等于总面积，计数除以总面积等于原表密度。用同一状态的区域数、单区面积、总面积、参照数及参照密度连接三路，键在每路唯一。G 路行序决定自编编号 S1–S9、U1–U6。方法章节说明在同一感兴趣区域分析三组 EGFR 数据。没有原始实验编号，不能验证批次归属。图 3 注和补充表 4 在刺激组列出 9 个细胞。6 号表第 2、3 行 L 列标 n.a.，相应 M 至 O 空缺。第 12 行计数按 9 个、两种成对比例按 7 个读数复现。未找到两行缺值的明确解释，不能假设随机缺失。

将原件按上表数字命名为 4.xlsx 等，放入同一目录。在安装 openpyxl 的 Python 上执行 `python source/extract.py 原件目录`。可再以 `python -S source/independent.py 原件目录` 直接解析三份主工作簿的压缩 XML，逐项交叉检查 45 行各 9 个字段。这是同源提取的复算，不构成外部验证。

## 坐标来源

Ralf Jungmann. [Labeling Efficiency Datasets](https://doi.org/10.5281/zenodo.10718927), Zenodo，版本记录 10718927。来自 labeling_efficiency_data.rar，34,341,626,774 字节。仅读取公开快速索引和选定文件的字节范围。可读索引 211 项，未见名称含 EGFR 的项目，不能排除另有未索引或更名材料。未下载整个档案，未验证整包散列。目录中的图号不能直接替代论文图号。

[15 个原始文件的完整相对路径、偏移、字节数、CRC32 与 SHA-256](source/members.csv)。每个压缩成员的头与索引、解压长度和 CRC32 已核对。以其中 Figure1 目录内的两个视野为 A、B。编号是索引从零开始的位置。

|视野|参照坐标与正向距离|目标坐标与各自反向距离|
|---|---|---|
|A|107 → 113|129 → 135、136 → 142|
|B|163 → 169，另查 162|186 → 192、193 → 199、200 → 206|

按文件清单解出原件到同一根目录，或按索引号命名为 107.npz、113.csv 等。用装有 NumPy 的 Python 执行 `python source/extract_points.py 原件目录`。会验证全部字节摘要，仅保留已有聚类中心 x、y 和对应原序距离，得到 [27,205 行摘录](source/points.csv)。162 的 1,701 行仅作另一版参照，不配距离列。其余 25,504 行都有对应距离。原文方法给出的有效像素大小为 130 纳米。未使用表中模型拟合距离，也未调整换算因子来获得匹配。主点集的参照数和目标数未在原文图 1 的工作簿中逐行对上，不能直接指定原图中的细胞。没有从摄影帧重新做定位。

两项来源均按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 使用。已抽取、改列名、自编索引、合并、翻译和计算，所有派生量与图形由本次复核生成，原作者未被请求认可这些解释。

## 相关方法的先例

- [Bland 与 Altman，1999](https://pubmed.ncbi.nlm.nih.gov/10501650/) 讨论同对象的测量差与方法一致性。这里用有符号差、平均绝对差和极差，不以稀少且嵌套的细胞估计人群一致性界限。
- [多来源捕获与再捕获的历史及理论](https://pubmed.ncbi.nlm.nih.gov/7485050/) 提供条件命中率换算总体的基本背景。本例标记率是最近邻拟合量，未取得真实交集计数。
- [Identifying intermolecular interactions in single-molecule localization microscopy](https://pmc.ncbi.nlm.nih.gov/articles/PMC12107154/) 已用二分图处理可能配对。本次采用无权最大匹配计数和同数目顶点覆盖，只为验证几何上限。原论文的扩展图也已提示固定距离阈值可能高估标记率。

检索覆盖论文题名、EGFR、nanobody、single molecule localization microscopy、labeling efficiency、method agreement 和 bipartite matching 等组合。尚未确立全球首创性。
