# 证据来源与提取清单

只用已发表体外测量的数值。原图和论文不随包分发。2026 年 12 月 30 日整理。

## 多实验室主资料

[López-Méndez 等，2021](https://link.springer.com/article/10.1007/s00249-021-01532-6)　·　[原始 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC8519905.1/PMC8519905.1.pdf)　·　[XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC8519905.1/PMC8519905.1.xml)

34 个组、40 台仪器。N01 至 N33 中没有 N28、N32，另有 P01 至 P09。N、P 表示型号。图 12 比较两个体系在同一设备的 TRIC 读数，原作者已指出相关性弱，不能把它作为本次发现。原文也讨论了拟合模型的适用性。本次只核对公开估计的可预测性。

| 原文位置 | 提取与用途 |
|---|---|
| [图 4a，第 7 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC8519905.1/PMC8519905.1.pdf#page=7) | [80 个带编号参照值](source/fig4.csv)。嵌图 826 × 2202。横轴 0、160 μM 对应第 162.4、800.55 像素。红圈用圆环模板。蓝圈部分受线段遮挡，改为逐行目视读图，取整到像素。蓝圈 py 是行定位，strength 留空。读图已见其他图坐标。 |
| [图 5，第 8 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC8519905.1/PMC8519905.1.pdf#page=8) | 另一体系的两个集中算法间散点。39 个可见蓝点路径，按顺序提出编号，N05 和 N33 可能重合。主分析仅取 N30 的 B 列参照读数。 |
| [图 10a、b，第 12 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC8519905.1/PMC8519905.1.pdf#page=12) | [带编号的纳米抗体读数](source/raster.csv)。嵌图 1500 × 2100，按横轴 0 和 1200 nM 定位。A、B 为 TRIC，C、D 为荧光。前项已读过本图，未作独立盲样。 |
| [图 12、13，第 13 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC8519905.1/PMC8519905.1.pdf#page=13) | [图 5 及 12 的坐标](source/coords.csv)和[图 11 及 13 的坐标](source/vector.csv)。用刻度中心拟合轴，剔除图例，每点填充与描边合一。主分析用图 12 横坐标及图 13 两组纵坐标 A、B。次分析用图 13 横坐标 C、D。A、C 对应 MOAA，B、D 对应 PALMIST。图 11 与用户列不进入主计算。 |

**缺失和裁切**　图 4 的 N02 缺参与者所报误差，集中读数在。图 10 的 A 列 N14 被原作者排除，正文给出 1170 nM，只在 restore 恢复。其他三列 N14 在 all 和 restore 保留。图 10 的 B 列 N01、N14、N16、P09 上界未定，N01、N16 下界未定。D 列 N15 上界未定，N22 上界 1800 nM，超出图示。没有将裁切位置当作端点。用户 U 缺 N10、N14，V 仅有八行。原文集中估计的误差条为 68.3% 拟合区间，像素区间只对绘图定位而言。

**匹配**　要求带编号两轴坐标与候选散点之差均不超过两图各一像素的宽度之和。[逐点候选表](match.csv)中图 12 的 39 个 A 点各有唯一候选。38 个 B 点中有一个候选可为 N25 或 N30。这两台在图 13 的 B 纵坐标相同，在图 5 的 B 坐标也相同。主读数将可见点记给 N25，N30 从图 5 取 X。[替代结果](overlap.csv)含互换、改取带编号图、当作重合及仅保留一台。图 5 中若干候选不唯一，主分析所用 N30 在该图的候选唯一。其余位置使用路径次序推定，只作敏感性分析。路径数不能证明原始表删过行。

[汇总核验](summaries.csv)用 40 台参照读数。A、B 的均值约为 54.8 μM，以 n 为分母的标准差为 11.0、11.6 μM，与表 1 精度相合。另给出 n−1 分母。汇总相符不能代替编号核对。

## 其他两篇的算术对照

- [Birchenough 等，2021，表 1](https://doi.org/10.1007/s00249-021-01524-6)和 [XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC8189969.1/PMC8189969.1.xml)。[表格摘录](source/direct.csv)中只读 study=B、col=S、数据行 1 和 3，原表第三列 19 ± 5 与 5 ± 4 nM。表注为三次测量，未将正负号解释成特定置信水平。其余行不使用。
- [Díaz-Galicia 等，2026，图 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC13127243/#cpz170360-fig-0004) · [PDF 第 33 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC13127243.1/PMC13127243.1.pdf#page=33) · [XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC13127243.1/PMC13127243.1.xml)。正文引用前述两个值，图 4A、4C 为对应名称。另两面板不同，不混用。[两行手工转录](source/extra.csv)的图列值为 43 ± 1、177 ± 2 nM，另两列相除并换成 nM 得 44.036、99.301。图中参数可能来自不同汇总，现有图文不能判定原因。名称相符不保证材料同批、条件或分析过程一致。

检索了多实验室原研究、相关文献中同名参照材料的复测、跨测量程序可比性和中位数删除统计。此次未取得第二批能逐台、逐体系与研究组同时匹配的多实验室数据，不能断言它不存在。[ISO 技术委员会介绍](https://committee.iso.org/files/live/sites/tc334/files/ISO-TC334_Commutability_document_2023-03.pdf)讨论了参照材料的适用范围。本次两体系比较不构成正式互换性认定。

## 源文件 SHA-256

    PMC8519905.1.pdf   c77fb29563a0a10368537b908cf03bb179632d2534a70260907d67c2c91be36a
    PMC8519905.1.xml   43fd9d2368786c820b99bdf418afaca57652ecf7a9ba3fe2ab656d4b6d45a796
    PMC8189969.1.xml   d4582fc72f98d1172a1e975f43fd67239402d7c7896ee4ec0b0142ea3db7b5c3
    PMC13127243.1.pdf  ec372f78441027018325f526e05e03a697a5600737cc33e090fdf02fbd920767
    PMC13127243.1.xml  efa71ab05a9ea3b3f67dea700d2f32afde96e31132a9b16c9db5258740a5716e
