# 数据、已有工作与本次新增内容

## 已知完整位置的模拟

[Maria Theiss 等，Simulating structurally variable nuclear pore complexes for microscopy](https://pubmed.ncbi.nlm.nih.gov/37756700/) · [论文全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10570993/) · [BioStudies S-BSST1058](https://www.ebi.ac.uk/biostudies/studies/S-BSST1058) · [9 个包的文件名、原始网址、坐标表与摘要](simulation/sources.csv)。

该工作已提供可变形核孔的结构模拟和标注坐标。逐包核对全部九个千孔的 Nup96-C 条件。每孔 32 行，完整几何已知。坐标表没有每个位置实际标记成功与否的独立标签。文中的参考配对与可见子集由本次计算产生。条件之间可能共用随机变化，不把 9,000 个记录当成独立实验。此前另查图例五孔包，未纳入主分析。包内只提供必要的数值摘录、派生统计、流程与原件校验信息。复查请遵循 [EMBL-EBI 使用条款](https://www.ebi.ac.uk/about/terms-of-use/)。

## 真实公开档案

Rafal Kowalewski, Susanne C. M. Reinhardt, Isabelle Pachmayr, Shuhan Xu, Luciano A. Masullo, Ralf Jungmann. [Molecular mapping in DNA-PAINT via modified Gaussian Mixture Modeling](https://doi.org/10.1038/s41467-026-70198-5). Nature Communications (2026). [PMC 正文与附表](https://pmc.ncbi.nlm.nih.gov/articles/PMC12976027/) · [作者在 Zenodo 的公开数据](https://doi.org/10.5281/zenodo.18429674)。

本次图 3 复用第 74、75 项中该细胞的空间配对与角坐标。原始文件出处见[核孔索引](pore/originals.csv)和[逐行身份检查](pore/identity.csv)。两份中心表的平均帧字段分布覆盖采集期的多个阶段，未找到给同一批点独立留出的后续核孔观测，不能把标尺的时间切分移到图 3。

图 2 时间核查使用[30 个成员](source/members.csv)，从 g5m.rar 快速索引和必要的字节范围读取。逐项核对记录头、解压长度、CRC32 与 SHA-256，不宣称校验整个 10,708,357,550 字节归档。来源与前次图 2 相同，增加了原始视野内已选择的各帧定位。A 至 F 的采集目录依次为 3、5、7、10、18 和 27 mW。前段行来自文件名含 filterframe 的共同输入，中心取带最终 filter 后缀版本。后段来自 locs_picked.hdf5。没有运行原作者脚本，不能排除早先筛选、对齐或校正使用过整个记录。

另看了 F 组的 barcodes.hdf5，成员号 43，解压后 SHA-256 为 `8c67d0125f2e6287abc5872f892860e574041a69e68d1cb48b979ca010c8857b`。原文 Methods 中 DNA origami analysis 说明四角用于结构筛选。此表 5,410,308 行中没有逐对象内部 12 处的占位字段。给每个位置匹配最近的候选标尺中心，40 至 50 纳米环带内共有 80,650 行，0 至 20 纳米共 1,540 行。[按半径计数](source/radial.csv)仅为初筛，没有对环带面积归一化，也不能确证内部身份。六组原始选区[两两平移检查](source/field.csv)以半像素分箱，高峰周围 0.8 像素内仅有 3 至 5 对，和错误方向对照相近，未确认同一标尺跨采集配对。只对同一采集内具有逐行映射的对象作前后比较。

该篇论文和档案以 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 许可。保留署名、引用、原始标识和更改说明。此处提取数值子集，改变坐标框架与存储格式，重建时间窗口、逐孔对应和评分，重新作图。原作者未背书本次解读。

## 方法已有基础

- [Thevathasan 等，2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6768092/)已用核孔作定量显微结构参照。圆拟合、质心和互为最近邻都是已有几何工具。
- [Sage 等的定位软件评测](https://bigwww.epfl.ch/publications/sage1903.pdf)区分匹配、多报和遗漏。本文在模拟中按两个成员的身份计算误配及漏报，在未知真实身份的档案中只谈报告数量及覆盖。
- [Gneiting 与 Raftery 的概率评分研究](https://sites.stat.washington.edu/raftery/Research/PDF/Gneiting2007jasa.pdf)和[评分规则综述](https://scoringrules.readthedocs.io/en/latest/theory.html)提供了评价预测分布的背景。此处的核得分仅比较后续定位分布。
- [Hellmeier 等，2024](https://doi.org/10.1038/s41592-024-02242-5)研究绝对标记效率。该资料不能给本次 942 对单孔逐扇区的完整性标签。

本次新增的是这批模拟数据中可审核的共同距离范围、位移界及反例，单细胞中条件冲突的数量，以及六组同物体后段定位与等点数比较。一般几何事实和配对工具已有基础。没有证据证明世界首创或能替代实验验证。
