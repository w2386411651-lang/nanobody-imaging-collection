# 原始论文、读图位置与证据限制

下列研究由各原作者完成。本地资料保留数值与读图规则，不包括第三方原图、论文全文或额外生物材料信息。按公开论文的行序和图面左右编号。未将四篇不同的测量视作一个样本。

## Tsukahara 等，2022

[期刊正文与图 4](https://academic.oup.com/intimm/article/34/8/421/6605847)　[期刊简版正文](https://oup.silverchair-cdn.com/article-minimal/6605847)　[DOI](https://doi.org/10.1093/intimm/dxac022)

- 图 4A 的两张图以 L、R 表示左、右。纵坐标为 217 nm 的圆二色谱信号，黑点为升温，空心点为降温。图 4B 的热后结合以自身参照归一化。两项为同一标识的不同测量，图 4B 在各温度另行停留、冷却，图 4A 为连续扫描。无同一热史的联合分布。
- 取简版网页为图 4 提供的 m_dxac022f0004.jpeg，520 × 579，SHA-256 为 6b1e58bd13b09f08bca0bb03e79578a0a18dbcd5db724ef1b7b73ce94efec176。左上第一像素中心记为 (0,0)，向下 y 增大。不同大小图请重新校准，不套用这些坐标。使用页面原有图片链接，无需响应中的临时访问参数。
- [端点转录](source/cd.csv)记录 20、30、100°C 的位置窗口。左右 20°C 横坐标约 43、306，30°C 为 68、331，100°C 为 243、506。按局部图形与灰度分布估计，不以单个最黑像素定中心。两次 AI 读图对照后采用第二次的范围。空心和实心重叠，特别是左图冷端和两图热端，无法精确分解每个点。主模型对两个子图分别允许共享热端 118 至 132。备选采用表内黑点、空心点各自可见范围或都放宽到 118 至 132。区间属于分析者设定。
- [结合图](source/binding.csv)末点的横坐标约 245、510。两幅图各自 0% 对应 y 在 332 至 333，100% 对应 252 至 254，纵轴顶端为 120%。标记中心约 y=319.8 和 310.2。宽窗包含可见端帽及额外边距，未将端帽解释成 95% 区间。第 9、65 项已有左图正文 16% 或其他端点信息。这里首次在本系列按图 4A 的回程跨度与 4B 两个 100°C 末点并列核算。

## Vincke 等，2009

[期刊 DOI](https://doi.org/10.1074/jbc.M806889200)　[原文第 5 页](https://bib-pubdb1.desy.de/record/92374/files/J.%20Biol.%20Chem.-2009-Vincke-3273-84.pdf#page=5)　[测量定义第 3 页](https://bib-pubdb1.desy.de/record/92374/files/J.%20Biol.%20Chem.-2009-Vincke-3273-84.pdf#page=3)

[表 2B](source/a.csv) 与 [表 3B](source/b.csv) 的 Reversibility 与 Restored activity 两列。沿用第 66 项的行序并回查原表。A1 与 B6 均为共同参照。A2、B5、B7 未报告结合。A6 未给温度但两列完整。印出的 93.0 在转录中为 93。两种测量的温度历程和分母有差别。± 列属于温度，未拿它给光谱或结合指定误差。

## Ewert 等，2002

[公开原文第 3 页](https://plueckthun.bioc.uzh.ch/wp-content/uploads/Publications/APpub0219.pdf#page=3)　[表 1 和脚注第 4 页](https://plueckthun.bioc.uzh.ch/wp-content/uploads/Publications/APpub0219.pdf#page=4)

见 Temperature-Induced Denaturation 段落，四条 VHH 的荧光信号恢复超过 80%。表 1 末列为另行受热后的相对活性。四条读数按原序录在 [ewert.csv](source/ewert.csv)，只分析共同门槛所能携带的信息。没有将正文中的大于号变为逐行 80% 或 100%。± 的压力测试允许超过 100%。本轮使用公开原文文本复核，未把图 3 的示例当作四条完整曲线。

## Yang 等，2023

[期刊 DOI](https://doi.org/10.1016/j.jhazmat.2023.131958)　[作者公开稿图 4，第 22 页](https://escholarship.org/content/qt74f3f6gr/qt74f3f6gr_noSplash_0f3b0fb53a58058f5184041a5e81f8fa.pdf?t=skb2f7#page=22)　[原文说明第 12 页](https://escholarship.org/content/qt74f3f6gr/qt74f3f6gr_noSplash_0f3b0fb53a58058f5184041a5e81f8fa.pdf?t=skb2f7#page=12)

- 使用第 65 项取得的公开稿，PDF 的 SHA-256 为 3b7a031d4cf32dfbc200b3886a5f7d3de19b4d1a094d7516ab1c5513a454b76d。第 22 页首个内嵌图解码提取文件的 SHA-256 为 4547a1c9eb86aff0c99fd19a3091a2c9e164d7b8daaf7ad212f9ebe234661814，1950 × 1695。前项涉及图 4A、4C。本项仅取 4E 的五类读数，图 4A 的结合率不能充当该降温过程的同步功能读数。
- 横轴顺序为 Helix、Antiparallel、Parallel、Beta-Turn、Rndm.Coil。A 是各组首根绿柱，H 是最末红柱，C 是蓝柱，对应 20°C、100°C 与回到 25°C。起点终点温度不同。[像素测读](source/heights.csv)保留 15 根柱的中心横坐标 x、水平偏移 offset、5 种阈值所得柱顶和 y=1044 处的颜色。以左上角为原点，纵坐标向下。从 y=565 开始，取 RGB 三通道中最小值首次严格小于指定阈值的 y。主分析取 offset=0 和 t140。其他阈值及左右偏移 1 像素作为复核。各设置最大柱顶偏移 3 像素。
- 纵轴刻度 0、10、20、30、40、50% 的 y 约为 1067、970.5、874.5、778、681.5、585.5。柱高相加大于 100 的原因不能从图中确认。不同数据拟合或取整方式都需原始材料才能核实。归一化只是构造反例的分析假设。转移表和三时点配对全部为数学构造。

## 与已有数学工作的关系

[McShane–Whitney 延拓](https://lmcs.episciences.org/6105/pdf#page=3)给出从局部取值构造受变化率约束函数的既有背景。[Dobra 与 Fienberg 的边际表界限](https://pmc.ncbi.nlm.nih.gov/articles/PMC17264/)讨论边际固定时列联表单元格的可行范围。本项给出与当前图表相符的特定反例和逐步可检验证明，不主张发明上述数学方法。检索未覆盖所有数据库和未公开结果。
