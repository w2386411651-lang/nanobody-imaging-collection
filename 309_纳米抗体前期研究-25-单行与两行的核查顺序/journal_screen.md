# 期刊原表的选择与复核

2026 年 12 月 28 日，依据[本轮计划](plan.md)选表。以纳米抗体、受体、直接结合、饱和或浓度曲线与原始数据等词检索期刊页面，通过 Europe PMC 核对 DOI 和 PMCID，查看 PMC 原文的图注、工作表位置及原始文件。记录有限的目的性检索，不是系统综述。本次只按能否还原直接体外结合读数选择，未依据曲线拟合来决定取舍。与开发表不同，两篇新文献的计量均为细胞读出，不能理解为分子占有率。

## 1　与原开发论文未发现同名作者的来源

Thibaut Laboute 等，Nature Communications 2026，[原文和图 1e](https://pmc.ncbi.nlm.nih.gov/articles/PMC12834959/#Fig1) · [出版方](https://doi.org/10.1038/s41467-026-68339-x) · [原工作簿](https://pmc-oa-opendata.s3.amazonaws.com/PMC12834959.1/41467_2026_68339_MOESM4_ESM.xlsx) · [本地原件](source/41467_2026_68339_MOESM4_ESM.xlsx)。原文 © 作者 2026，[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。工作簿的 SHA-256 为 b56cdce3ebd7b92898faaea42c5e682799a1dd167606645751101098880a9f6e。

[图 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12834959.1/41467_2026_68339_Fig1_HTML.jpg) 的 e 图横轴是纳米抗体浓度的以 10 为底对数，单位 M，纵轴为阳性细胞百分比。图注明示 3 次独立实验。工作表 figure 1 的第 9 行对应 E，C9 的终点为流式结合，G9 和 Q9 的横轴文字均为 log Nb20b20。重复字符串原样核对，用图 1d、e 标明的 Nb20 与浓度单位解释。图 1g 是时间轴，不能将传感曲线上的时间点当作平衡浓度数据。

|分组|原始块 RAW|作者归一化块 Normalized|本轮定位|
|---|---|---|---|
|J_mGlyR|横轴 G10:G16，响应 H10:J16|横轴 Q11:Q17，响应 R11:T17|受体组，七个浓度各三列|
|J_CTRL|横轴 G10:G16，响应 K10:M16|横轴 Q11:Q17，响应 U11:W17|同图对照，七个浓度各三列|

横轴由 e 转成 10^(e+9) nM，范围 0.001 至 1000 nM。未把最低浓度当成零。原始块和归一化块的工作表行号差一，依浓度逐项配对。归一化块顶层表头分别是 mGlyR 和 CTRL，第二层都沿用 mGlyR:1 至 3，保留顶层区分。全部 42 个原始读数非空，含确切数字 0。[原始数值](source/journal.json)为主，[归一化数值](source/journal_normalized.json)仅供核对。后者来自同一实验，不能重复计数。

两个块在各自组内可用正斜率的仿射关系从原始块还原。由两端观测估算直线，mGlyR 为 3.39520144861928×原值−3.31598008148484，CTRL 为 3.28857221156481×原值−0.07125239791724。用有理数计算，两组各 21 个对应值的最大绝对偏差分别小于 6×10⁻¹³ 和 5×10⁻¹⁶。只说明两个块的数值对应，未推断论文的归一化流程。与 [2025 年开发资料](https://pmc.ncbi.nlm.nih.gov/articles/PMC12408334/)的 PMC 署名按姓和名比较，未发现同名作者。未由此推断所有实验或误差相互独立。

## 2　与开发论文存在共同作者的迁移对照

Cangsong Shen 等，Nature Communications 2026，[原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC13168656/) · [出版方](https://doi.org/10.1038/s41467-026-70640-8) · [原工作簿](https://pmc-oa-opendata.s3.amazonaws.com/PMC13168656.1/41467_2026_70640_MOESM4_ESM.xlsx) · [本地原件](source/41467_2026_70640_MOESM4_ESM.xlsx)。原文 © 作者 2026，[CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/)。工作簿的 SHA-256 为 26a80c0b7103f4697b120ea08ff7a70fc32e7e1af09d2805c8c4a3c5dbce9ef1。与开发论文共有 Philippe Rondard 和 Jean-Philippe Pin。单列为跨表迁移，不视作独立团队重复。

|分组|工作表名|浓度列，nM|阳性事件占总数百分比|
|---|---|---|---|
|S_4C10rFc|Extend data Fig. 1f|B6:B12|C6:E12|
|S_4C10mFc|Extend data Fig. 1f|B6:B12|F6:H12|
|S_5E9mFc|Extend data Fig. 1f|K6:K12|L6:N12|
|S_4C10Bi|Extend data Fig. 1h|B7:B14|C7:E14|

全部是纳米抗体衍生的 Fc 融合或双价格式。工作表均标出 N = 1、2、3 三个读数列，未据此假定跨组、跨浓度或者列间独立。1f 含原始零浓度，1h 不含零点。保留工作表给出的有效数字，不用理想稀释倍数生成横轴。1b 为不同受体条件而非浓度，1c 的 B、Q 两块各只有五个浓度，未达本轮至少六点的标准。纳入[四组数据](source/shen.json)共 29 个位置、87 个响应，无缺失。

## 3　其他备选与未核实项

- [VUN701 与 ACKR3](https://pmc.ncbi.nlm.nih.gov/articles/PMC11139983/)的[原表](https://pmc-oa-opendata.s3.amazonaws.com/PMC11139983.1/41467_2024_49000_MOESM11_ESM.xlsx)中可见 β-arrestin 招募与竞争曲线。未将这类功能或竞争读出视为直接结合。
- [KOR 状态监测](https://pmc.ncbi.nlm.nih.gov/articles/PMC7052193/)图 1 的饱和结合是放射配体在纳米抗体存在与否下的测量，横轴与响应不符。[AT1R 研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC11561159/)的可见 PMC 补件目录仅列补充 PDF。[GCase 研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC12117155/)图 1 呈现多个抗体的比较和时间读数，其 PMC 附件列表无逐点表格。
- [黏附型 GPCR 研究](https://www.nature.com/articles/s41589-025-01896-2)可见资料包括功能曲线，未能取得足以确认直接浓度结合读数的公开原表。未确认不代表原文没有对应数据。

- [LGR4 结合研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC12462478/)的[开放附件](https://pmc-oa-opendata.s3.amazonaws.com/PMC12462478.1/41467_2025_63410_MOESM4_ESM.zip)中，统计工作簿 SFig.3d、SFig.5b 分别有六、五个浓度列，但首列均为秒，含 5500 行动态信号，未将任何自行挑选的时间点当作平衡读数。SFig.5a 是功能读出，5c、5d 是竞争条件。

## 4　复读

使用 Python 运行 [journal_read.py](journal_read.py) 和 [shen_read.py](shen_read.py)，直接解析原件的 OOXML 数值，以分数表示，统一沿浓度升序排列。每行由 nM 浓度、工作表原行号和三个响应组成。另以 [journal_check.py](journal_check.py) 和 openpyxl 3.1.5 的十进制回读复核所有 42、42、87 个读数及横轴、行号，逐项一致。该检查仅验证转录。原工作簿未改动，以上加工为本地复核材料。
