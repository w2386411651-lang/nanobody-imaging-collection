# 纳米抗体前期研究 · 光谱形状和读图误差

[离线交互页](index.html)　[两页中文简报](output/pdf/nanobody_spectral_rank_zh.pdf)　[研究结果](研究结果.md)　[证据与计算](证据与计算.md)

[原计划](plan.md)　[读图补充](extraction_plan.md)　[组合对照](arc_plan.md)　[事后删点检查](robustness.md)

本地研究记录，未作同行评议，未对外发布。2007 年为方法开发材料，2021 年的同图结合数据和 2014 年局部图形已在先前工作中见过。没有把共用来源或重复数字化当作新增独立实验。

## 离线复算

解压后从本目录执行，实测 Python 3.12。不要用 -O 禁用断言。前两项只需标准库，第三项另需 NumPy，第四项再需 Pillow。全部可离线运行。

    python -B verify_global.py
    python -B verify_omissions.py
    python -B analyse.py
    python -B pixels.py

第一、二项用分数复核图 2D 的临界值及两张图的最少删点界。第三项从[图形区间](intervals.json)和[矢量线段](chart_paths.json)复算，并对照 [results.json](results.json) 和 [triples.csv](triples.csv)。第四项从包内原图核验图 2C、2D 关键读取。曲线索引 0–4 依次表示红、绿、蓝、青、洋红，各三元组按零起始索引标注。区间内的 null 表示未见该颜色。额外余量等于零仅表示存在可相容的图形。

## 从源文件另行核查

[依赖版本](requirements.txt)。完整本地工作目录已运行这三项。压缩包没有收录源论文、溶菌酶数据和 2024 年 TIFF。若要从原文件重读，把两份 PDF 分别命名为 study.pdf、og14.pdf，把 2024 年原图命名为 arc.tif，连同 hewl_far_UV.dcs 放入 inputs 目录。可将第一个参数换成实际路径。以下命令只读并比对文件。相同目录中的 --save 选项会重建相应派生文件，正常核验无需使用。

    python -B extract2007.py inputs/study.pdf
    python -B export.py inputs
    python -B demo.py inputs/hewl_far_UV.dcs

[导出程序](export.py) 从 2014、2021、2024 年图重读 43 套窗口，含多项敏感性检查。[2007 年图形提取](extract2007.py) 重新生成矢量线段并核验。[溶菌酶对照](demo.py) 复核 120 条扫描，示例文件的 Git 对象标识为 e58996659eb89774cd8b443c4e887dafcac9a477。源文件哈希见读取代码。压缩包内的 SHA256SUMS.txt 按文件列出校验值，不含清单自身。

## 资料来源和更改

- © 2021 Emina Ikeuchi、Daisuke Kuroda、Makoto Nakakido、Akikazu Murakami、Kouhei Tsumoto。[Scientific Reports 原文和图注](https://pmc.ncbi.nlm.nih.gov/articles/PMC8523659/#Fig2) · [PDF 第 3 页](https://www.nature.com/articles/s41598-021-98977-8.pdf#page=3) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。[figure2.png](inputs/figure2.png) 将 PDF 内嵌图按原尺寸保存为 PNG，[网页图](inputs/figure2_web.jpg) 来自 [PMC 图库](https://pmc-oa-opendata.s3.amazonaws.com/PMC8523659.1/41598_2021_98977_Fig2_HTML.jpg)。未裁切图片。数字化、阈值、图形判读和证明由本项目另作。
- © 2007 A. Olichon、D. Schweizer、S. Muyldermans、A. de Marco。[BMC Biotechnology](https://doi.org/10.1186/1472-6750-7-7) · [study.pdf 第 4 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC1790891.1/PMC1790891.1.pdf#page=4) · [CC BY 2.0](https://creativecommons.org/licenses/by/2.0/)。提取 PDF 矢量坐标，按两种刻度计算读图范围，增加数学复核。沿用前一项资料摘录。
- Akazawa-Ogawa 等，2014。[原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4140921/) · [og14.pdf 第 11 页](https://ir.library.osaka-u.ac.jp/repo/ouka/all/71278/JBC_15666-79.pdf#page=11)。仅读取图 10C 的局部范围。
- © 2024 Godoy Muñoz 等。[PLOS ONE 原文](https://doi.org/10.1371/journal.pone.0300453) · [图 2](https://doi.org/10.1371/journal.pone.0300453.g002) · [arc.tif 原尺寸](https://journals.plos.org/plosone/article/figure/image?size=original&id=10.1371/journal.pone.0300453.g002) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。由图中线条生成区间，增加跨方法与同图比较。
- PCDDB，DichroCompare [文件](https://github.com/pcddb/dichrocompare/blob/main/hewl_far_UV.dcs)和[说明](https://github.com/pcddb/dichrocompare/blob/main/help.html)。只附派生统计。背景在本分析波段有重复。未将其作为纳米抗体数据。

以上来源作者未参与本次分析。本文不代表其判断。
