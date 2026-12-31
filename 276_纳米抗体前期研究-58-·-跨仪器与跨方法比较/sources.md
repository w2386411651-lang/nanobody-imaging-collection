# 来源与取数边界

本地分析日为 2026 年 12 月 30 日。只附统计数字、图上坐标及其来源位置，原论文和图片归原权利人。不同论文间未按相似名称强行配对。所有图号、仪器号和行号只用于回查。

## 多实验室基准

[López-Méndez 等，欧洲生物物理学杂志，2021](https://doi.org/10.1007/s00249-021-01532-6) · [正文](https://pmc.ncbi.nlm.nih.gov/articles/PMC8519905/) · [原 PDF 第 12 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC8519905.1/PMC8519905.1.pdf#page=12) · [第 13 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC8519905.1/PMC8519905.1.pdf#page=13) · [XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC8519905.1/PMC8519905.1.xml)。

- 归档 PDF 保存为 8519905.pdf，SHA-256 为 `c77fb29563a0a10368537b908cf03bb179632d2534a70260907d67c2c91be36a`。XML 保存为 8519905.xml，摘要为 `43fd9d2368786c820b99bdf418afaca57652ecf7a9ba3fe2ab656d4b6d45a796`。
- 同一相互作用、40 台仪器、34 个组。A、B 分别为 TRIC 信号的 MOAA 和 PALMIST 集中分析，C、D 为荧光信号的相应集中分析。U 和 V 是两路的用户报告，不是另外两种独立技术。原文表 3、4 以及图 10–13。另一体系和其他对象不纳入。作者对 TRIC 的拟合形式另有讨论，此处只核对公开估计，不裁决哪种模型正确。
- 图 10a、b 直接用 PDF 内的 1500×2100 图片读取。纵向行号有 N01–N33 去掉 N28、N32，另有 P01–P09。误差条和圆圈同色，采用半径约 6 像素的环形模板并避开中心水平条。按横轴 0 和 1200 刻度定位，左右面板原点约 205.5、964.65 像素，末刻度 656.2、1414.65。提取 [205 个圆心](source/raster.csv)，包括 159 个集中估计、38 个 U、8 个 V。U 缺 N10、N14。V 只在 N02、N06、N10、N13、N14、N17、N20、P05 出现。图 10d 底部用户行的绿点独立按连通区域读取，[8 点](source/dots.csv)不按仪器号猜测对应。
- 图 11、13 是 PDF 矢量散点。使用轴刻度中心确定原点和每 nM 的 PDF 点数，去掉图例，把每点的填充和描边作为一个中心。[坐标记录](source/vector.csv)包括 155 个二维点。图 11 的绿点为 A、U，蓝点为 A、B。图 13 的红点为 C、A，蓝点为 D、B。先依路径顺序提出候选号，再用图 10 两个坐标交叉验证。只有图 13 两组各 39 点用来构建主矩阵。图 11 用作独立读取的交叉核对。图 10 的 N14 另三格保留。表 3 前一段另报被原作者排除的 A 估计 1170 nM，恢复这一格仅作敏感性对照。
- 原注中央误差条为 68.3% 拟合区间，用户误差含义不同。图 10a 部分蓝色边界未定，另有图外边界。没有把裁图边缘当作实际端点。根据圆心附近同色水平线段，每端向内收缩 9 像素以避开点半径与端帽，读不到足够长线段的一侧仅保留点中心。[缩短后的可见线段](source/inner.csv)仅用于展示一种敏感性情景，不是拟合区间的精确重建。
- 核查了四份电子附件目录和图表，未取得逐台机器可读的中心表。正文已给出相关系数和不同信号的差异。本文新增的是共同换算的容量和不能同时满足的具体约束。

## 同文方法对照

1. [Birchenough 等，2021，表 1](https://link.springer.com/article/10.1007/s00249-021-01524-6/tables/1) · [8189969.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC8189969.1/PMC8189969.1.xml)。第 3、6 列 SPR、ITC，以 S、I 表示。表体第 1、2、3、5、7、9、10 行有两列数字。另三行在另一条件，SPR 未测。表注三次测量，未明确 ± 是哪一种误差，保留原值。
2. [El Turk 等，2018，表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC6032363/#pro3412-tbl-0001)和[表 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC6032363/#pro3412-tbl-0002)。全文网页保存为 el.html。表 1 末列 ITC 为 I，表 2 第 5、7 列为 SPR 的速率比 K 和平衡拟合 E。前五行同名，K 的第 2 行未测，表 1 第 6 行没有对应行。两种 SPR 来自同一组记录。表 2 的拟合误差不能直接当作表 1 的 SD。两表所在 section 按 UTF-8 字节计算的 SHA-256 分别为 `2448089022f3acb96656b1a90edb57a87892cea3dca55feeaeca923df3f33b48` 和 `e40fec73234513c2276dca0ba9b234087190e2a41abb075d4bc82ff26d024bcf`。
3. [Guardiola 等，2020，表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC7344977/#pharmaceuticals-13-00134-t001) · [7344977.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC7344977.1/PMC7344977.1.xml)。两行，K、E 分别为同一平台的动力学和平衡两种拟合。原文讨论过二者差异。
4. [Tso 等，2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9279169/) · [附表 S5–S6，PDF 第 22、23 页](https://ars.els-cdn.com/content/image/1-s2.0-S0006349522003630-mmc1.pdf#page=22)。保存为 tso.pdf，摘要 `14041f2595e76065ed654ebb6f4bc3ac529d8f3d3c8ae82d9fbde90f8e49b910`。三组，S、I 各三项。原文 µM 转 nM。S5 的区间为每次拟合提供的信息，S6 缺同类区间。没有按行号认定两法逐次配对。与第一篇有作者和研究材料的重合，条件也有差别，不作跨实验室独立验证或跨文换算。

[直接表列数据](source/direct.csv) · [三次记录](source/tso.csv) · [基准研究表列摘要](source/published.csv)。未对不同实验方案之间的差异作单一原因归因。

## 方法前例

[Bland 和 Altman，1999](https://pubmed.ncbi.nlm.nih.gov/10501650/)讨论方法一致性及对数尺度。这里量化有限个点上最大偏差的最优值，不估计总体一致性限。正矩阵按对数最大误差近似、对角缩放和最大环均值已有系统研究，见 [对数切比雪夫近似的相关预印本](https://arxiv.org/abs/2205.10969)。本研究不主张环判据为新定理，应用增量见本地方法与研究结果。
