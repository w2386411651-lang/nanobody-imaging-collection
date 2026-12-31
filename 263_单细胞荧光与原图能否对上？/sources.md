# 原始材料、位置和复核范围

本地研究稿，对已有公开测量做二次统计。归一化、匿名组名、中文图形、误差推导及解读均由本项目另行制作。原作者没有参与核验本报告。原始 PDF 和工作簿未打入本包。

## 1　Gil 等，2020

© 2020 Agnieszka A. Gil、César Carrasco-López、Liyuan Zhu、Evan M. Zhao、Pavithran T. Ravindran、Maxwell Z. Wilson、Alexander G. Goglia、José L. Avalos 与 Jared E. Toettcher。[论文](https://doi.org/10.1038/s41467-020-17836-8) · [第 4 页图 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC7426870.1/PMC7426870.1.pdf#page=4) · [源工作簿](https://pmc-oa-opendata.s3.amazonaws.com/PMC7426870.1/41467_2020_17836_MOESM12_ESM.xlsx) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。

- PDF 的 SHA-256 为 ece95430a5784e87caa8680e5668af46f8d5d38132ffe41af4b204ba3623082f。原表为 94ac46cc460981107df7cac8b05cbd8fcbd74e0f7fed80bd14cbf55c7f5e5fe2。
- Figure 2c-d 表第 133–176 行对应 S。第 4–129 行对应 L。强度在 C、F、I、L、O、R、U、X、AA、AD，背景在 AG。每组内按列号固定身份。前一项 [数值摘录](source/gil.csv) 中另含 Figure 5d 的 P 组，不纳入本次分析。两次读取合计检查 2,236 个数值和 16 个空背景，含 P 组。第 8 列指第 8 个细胞所在 X 列，未改动原表。
- 图 2c、d 的图注为各 10 个细胞的均值和标准差。面板内的标记与图注所指顺序有歧义。只按持续时间和方向对应，短组对左图，长组对右图。前 44 和 76 个时点，表格时间从 0 秒开始，每帧相隔 20 秒。短组 AG161–176 为空，扣背景时只用前 28 帧，保留背景时用 44 帧。长表 1,500 秒后不作图表对照。原文第 10 页关于两个时点的处理不能确定整段曲线的换算方式。[作者程序库](https://github.com/toettchlab/Gil2020)涉及另一项参数拟合。
- [读取曲线](source/chart_read.py)用两个 PDF 解析器重读中心路径和灰带三角形顶点，逐坐标差 <0.0002 印刷点。两者读取同一 PDF，并非两个测量。按同一横坐标归并上下边缘，取上下差的一半作为标准差。校准基于[刻度](source/ticks.csv)，短组纵轴为 80、100、120，长组为 60、80、100。相对中心线，上下边界的中点偏差小于 0.003 个百分点。读图线宽取均值曲线的笔画宽度，半宽约为 0.421 点。它仅是容差示例，不是作者给出的不确定度。
- [原始坐标](source/chart.csv)中 sec 为按帧号预期的工作簿时间，[换算表](published.csv)中 estimated_sec 源自图的横坐标。最大差 S 约 0.0268 秒，L 约 0.0292 秒。扫描全工作簿 22 个表、1,080,598 个同列连续三元数字片段，[没有找到](source/matches.csv)与上述强度或背景连续三数完全相同的额外位置。[扫描量](source/sheets.csv)按表列示。此检验排除不了错列、四舍五入、变换、其他版本或未公开的原始文件。

## 2　Danielsson 等，2023

© 2023 Brooke E. Danielsson、Bobin George Abraham、Elina Mäntylä、Jolene I. Cabe、Carl R. Mayer、Anna Rekonen、Frans Ek、Daniel E. Conway 与 Teemu O. Ihalainen。[原文及变更历史](https://www.nature.com/articles/s41467-023-39563-6) · [图 1f](https://pmc-oa-opendata.s3.amazonaws.com/PMC10313699.1/PMC10313699.1.pdf#page=3) · [源工作簿](https://pmc-oa-opendata.s3.amazonaws.com/PMC10313699.1/41467_2023_39563_MOESM6_ESM.xlsx) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。出版社 2025 年 6 月 23 日的说明涉及补图 7a。本次只用图 1f。

PDF 的 SHA-256 为 52fa446631d3fb967ff92b5dbc384f8ec8916f08d8acba0a28e80ee75353e787。工作簿为 d9e12739319053df3e37b607e65431f6286345ee6e9f44d63d126d5a815d43f7。

Figure 1f 表每列是一条已归一的细胞荧光读数。第 3–251 行共 249 点，时间在 B 列。C:T、U:AL、AM:AY、AZ:BM 依次匿名为 D1、D2、D3、D4，共 18、18、13、14 条。D4 是普通荧光对照。表中 D1 和 D3 使用 TS，图上为 SS，依原表分块、组名和数量对应，不跨块接续编号。论文标注 1–3 个生物学重复，不能把所有细胞视作独立重复。

方法中的扫描次序文字与数表标号并非完全直观，第 9 个记录已明显下降。逐列检查最初 8 个点的均值约在 0.99993–1.00014。第 9、21、80 点分别约为 2.02、5.05、19.93 秒。原表直接取平均的三个时刻依次为 D1 0.447、0.819、0.952，D2 0.475、0.892、0.972，D3 0.741、0.983、0.998，D4 0.342、0.403、0.423。与图中起落和分组高低大体一致。图是栅格图，仅做目视趋势核对，没有检验每个点和误差带。第 81 点 20.1851 秒已超图示范围。全表到 62.5738 秒。数据摘录见 [external.csv](source/external.csv)，未经二次归一的组均值和样本标准差见 [external_traces.csv](external_traces.csv)。

## 3　Loreau 等，2023

© 2023 Loreau 等。[eLife 原文](https://doi.org/10.7554/eLife.79343) · [图 9C 及图注](https://elifesciences.org/articles/79343/figures#fig9) · [第 20 页](https://pmc.ncbi.nlm.nih.gov/articles/PMC9886281/pdf/#page=20) · [源工作簿](https://cdn.elifesciences.org/articles/79343/elife-79343-fig9-data1-v2.xlsx) · [署名许可](https://creativecommons.org/licenses/by/4.0/)。

工作簿的 SHA-256 为 80b755666a238c69a9f5278153d475e91ed395b0f163eb18d120ed0eba8952f1。Fig. 9B,C - FRAP 表内 C4:F8 与 I4:L33 的四个编号分别一致。图注明确四个不同实验各一只幼虫，用两个区域的荧光比值。初始 5 帧与后续 0–29 分钟分开记录，单位不同。以首 5 帧平均为基准，取后续第一点与最后 5 个点算偏差。L9 的四条记录不与 D 或 S、L 合并，也没有据此估计跨研究的效应量。
