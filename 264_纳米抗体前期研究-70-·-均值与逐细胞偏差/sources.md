# 证据位置与数据边界

## 单细胞荧光

© 2020 Agnieszka A. Gil、César Carrasco-López、Liyuan Zhu、Evan M. Zhao、Pavithran T. Ravindran、Maxwell Z. Wilson、Alexander G. Goglia、José L. Avalos 与 Jared E. Toettcher。[论文](https://doi.org/10.1038/s41467-020-17836-8)　[原始工作簿](https://pmc-oa-opendata.s3.amazonaws.com/PMC7426870.1/41467_2020_17836_MOESM12_ESM.xlsx)　[图 2 所在页](https://pmc-oa-opendata.s3.amazonaws.com/PMC7426870.1/PMC7426870.1.pdf#page=4)　[图 5 所在页](https://pmc-oa-opendata.s3.amazonaws.com/PMC7426870.1/PMC7426870.1.pdf#page=9)　[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。本项目摘录信号与背景，改用匿名组号，自行选定窗口、归一化和分析，原作者未参与。

原始工作簿 SHA-256 为 94ac46cc460981107df7cac8b05cbd8fcbd74e0f7fed80bd14cbf55c7f5e5fe2。原文 PDF 为 ece95430a5784e87caa8680e5668af46f8d5d38132ffe41af4b204ba3623082f。

|工作表和行号|组别|可供核对的内容|
|---|---|---|
|Figure 2c-d，第 4 至 129 行|L 长组|10 个细胞，126 帧，各帧有背景，时间列到 2500 秒|
|Figure 2c-d，第 133 至 176 行|S 短组|10 个细胞，44 帧，前 28 帧有背景，最后有背景的时间为 540 秒|
|Figure 5d，第 3 至 193 行|P|一个代表性细胞，191 帧，含背景|

- 图 2 表内每三列为一组。每个细胞前两列逐行核对帧号和秒数。第 3、6 至 30 列按 3 的步长取均值读数，第 33 列是背景。图 5d 取第 2 至 4 列。输出 [gil.csv](source/gil.csv) 保留工作簿行号和时间索引。用 openpyxl 读取后，再通过标准库直接检查原文件内部表格，共核对 2,236 个信号或背景数和 16 个空白背景位置。
- 图 2c、d 面板内的文字标签顺序与图注指向不完全一致。工作簿两段的方向、长度和平均曲线分别与较长和较短的图相符，但长组秒数列延伸超过图示约 25 分钟的横轴。这些情况不足以证明原始数据错误。本文按行号和工作表时间解释，不将标签顺序作为证据。工作簿没有单独给出所有画图处理。本文使用自己的三帧算例，保留不同分母和背景的压力测试。[作者提供的程序库](https://github.com/toettchlab/Gil2020)说明其内容为另一种测量的参数拟合，未据此声称还原了图 2 的原始程序。
- 主比较时点按工作簿的秒数列定位。每个窗口从下列位置开始，用当前帧和接下来的两帧。长组为 0、600、1200，短组为 0、200、480。图 5d 两组三窗分别为 420、1200、2160 和 2520、3240、3720。计算顺序为逐行减背景、在窗内取平均、同一细胞相对首窗归一。图 5d 只取相对变化，不重建论文任意单位的强度尺度。细胞身份由原工作簿的固定列提供，未对原始显微图进行重新追踪。
- 未补填短组背景缺失处的数值。长组 3 帧的中段窗首帧为 120 至 740，末段为 960 至 1400。短组中段为 120 至 300，末段为 440 至 500。均每次移动一个帧间距。对读图范围内的所有组合给出结果，不把高度重叠的窗口当成独立样本。图 3b 与本项所需的完整窗口定义不同，未将各块直接合并。
- 分类标签另从每个细胞的三窗信号按自身起点 ±2%、±5%、±10% 划分，边界在区间内。三分位分析直接用各组扣背景的 30 个窗均值排序，取第 10、11 个之间和第 20、21 个之间的中点作切口。两类分析的分母和所问问题不同。

## 光谱

[Yang 等，图 4D 与 4E，公开稿第 22 页](https://escholarship.org/content/qt74f3f6gr/qt74f3f6gr_noSplash_0f3b0fb53a58058f5184041a5e81f8fa.pdf?t=skb2f7#page=22)　[期刊论文](https://doi.org/10.1016/j.jhazmat.2023.131958)。沿用第 65、69 项公开原件。PDF 的 SHA-256 为 3b7a031d4cf32dfbc200b3886a5f7d3de19b4d1a094d7516ab1c5513a454b76d。图 4 首个内嵌图片提取文件为 4547a1c9eb86aff0c99fd19a3091a2c9e164d7b8daaf7ad212f9ebe234661814，1950 × 1695。图 4D 暗绿、红、蓝三条端点谱分别对应初始、热端、冷却。高温部分红色接近，初始绿色也与相邻曲线相似。按 [读图规则](digitization.md) 保存 [像素范围](source/yang.csv)。主规则为 color，半宽 3 像素，纵向上下各扩 2。未命中缺色列默认省略，axis 为整轴外包，ink 为彩色痕迹。loose 扩大颜色门槛后可误收浅色压缩痕迹，故追加 supported，要求颜色符合宽松门槛、最小通道不高于 150、5×5 局部内有至少 4 个符合点。该处理也不能保证已正确识别相近颜色。所有数值均以对应颜色窗口包含真实读数为前提。图 4E 的 [旧柱高](source/normalized.csv) 单独用于归一化距离对照。

© 2007 Olichon、Schweizer、Muyldermans 与 de Marco。[公开 PDF 图 3A](https://pmc-oa-opendata.s3.amazonaws.com/PMC1790891.1/PMC1790891.1.pdf#page=4)　[论文](https://doi.org/10.1186/1472-6750-7-7)　[CC BY 2.0](https://creativecommons.org/licenses/by/2.0/)。PDF 的 SHA-256 为 05cd8c6ec394f6a3a5da5c2d8eba9ad3a44d8911ca8e7a2c3a4a2ac7794c7e2a。重新读取 PDF 矢量指令，以初始参照、热端参照、回程参照三条图段为 A、H、C。材料测量背景有差异。各波长 [纵向窗口](source/olichon.csv) 的单位是 0.001 pt，线宽为 987 个单位。取局部刻度与全轴内插位置的并集外包，横纵各扩 0.5 或 1 条线宽。仅有一处完整线宽窗口碰到贝塞尔曲线，以控制点凸包外包。没有假设这三个参照是同一份材料中逐分子跟踪的数据。

## 数学先例与复核范围

[边际固定时的列联表界限](https://pmc.ncbi.nlm.nih.gov/articles/PMC17264/)和[三时点类别的五种变化路径](https://www.mdpi.com/2071-1050/14/24/16489#table_body_display_sustainability-14-16489-t002)均已有研究。有限矩信息给出锐界也有[其他统计应用](https://web.mit.edu/dbertsim/www/papers/MomentProblems/orderstatistics.pdf)。这些文献仅作背景，本报告的有限样本推导、可达实例和核算见 [方法](methods.md)。不将统计工具或分类恒等式称为首创。

若要核对原始文件，在解压目录另备同版本的 gil.xlsx、yang.pdf、olichon.pdf，安装依赖后执行以下可选命令。会覆盖 source 内对应的数字摘录，建议使用单独副本。

    python source/read_cells.py gil.xlsx
    python source/check_cells.py gil.xlsx
    python source/read_graphs.py yang.pdf olichon.pdf

本地压缩包仅收录摘录和二次分析。没有原始全文、显微图片或工作簿附件。
