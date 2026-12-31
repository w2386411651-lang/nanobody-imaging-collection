# 三种体外读数与光谱的四点检验

[交互试算](index.html)　[两页简报](output/pdf/nanobody_spectral_contrast_zh.pdf)　[中文报告](研究结果.md)　[推导与对照](证据与计算.md)

先写[问题与停止条件](plan.md)，看图后补记[分析细则](addendum.md)。第一篇的波长选择和第二篇的等距位置选择均属探索。检查第二来源之前另存[复验计划](replication_plan.md)。第二篇原定四点迁移没有成功。程序和文本

## 离线复算

从本目录打开 index.html 即可离线查看。以下命令在解压目录执行，使用 Python 3.12，不加 -O。前两条只用标准库，后两条需要 NumPy 2。

```text
python -B contrast.py
python -B independent_figure.py
python -B analyse.py
python -B check.py
```

[输入图段](chart_paths.json) 来自第一篇论文的矢量图，[列范围](columns.json) 来自第二篇的像素判读。[results.json](results.json) 含各模型数值、原始解及复核所需的对偶权重。上述步骤检查已摘录的图表，不能取代原始实验数据。

若已取得下列两个原始 PDF，可使用 [依赖清单](requirements.txt) 中的版本另作文件级检查。在本目录下运行，以下路径为示例。

```text
python -B extract.py inputs/study.pdf
python -B second_reader.py inputs/study.pdf
python -B independent_figure.py inputs/second.pdf
```

[extract.py](extract.py) 使用 pdfplumber 从原文解析矢量图形，[second_reader.py](second_reader.py) 独立用 pypdf 解析图形操作符，按有理数复核四点涉及的十二个窗口与四根柱高。两个程序均已对本地原件运行。原始 PDF 不在压缩包中。离线核算不需下载外部内容。若在单独副本中重建数据，给 extract.py、independent_figure.py 的原件复核命令末尾以及 analyse.py 添加 --save 会覆盖该副本内的派生文件。

## 来源与许可

- Olichon A, Schweizer D, Muyldermans S, de Marco A. BMC Biotechnology 7, 7 (2007). [原文](https://doi.org/10.1186/1472-6750-7-7) · [原始 PDF 第 4 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC1790891.1/PMC1790891.1.pdf#page=4) · [图 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC1790891.1/1472-6750-7-7-2.jpg) · [图 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC1790891.1/1472-6750-7-7-3.jpg)。PDF SHA-256 为 05cd8c6ec394f6a3a5da5c2d8eba9ad3a44d8911ca8e7a2c3a4a2ac7794c7e2a。© 2007 Olichon et al. 原图依 [CC BY 2.0](https://creativecommons.org/licenses/by/2.0/) 许可。保留图表坐标，重建曲线几何、抽取读数、增加标注与数学比较。单位换算、重新绘制和解释均为本次再分析，原作者未参与。
- Akazawa-Ogawa Y et al. J Biol Chem 289, 15666–15679 (2014). [PMC 原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4140921/) · [大阪大学机构库 PDF 第 11 页图 10C](https://ir.library.osaka-u.ac.jp/repo/ouka/all/71278/JBC_15666-79.pdf#page=11)。PDF SHA-256 为 08696d3a6037af1b075e43b3922c9c02fef6eee3b886496ebcdad4de6d3e8293。仅保留图上位置的读数与统计结果。该图与本项目此前图 10B 的核查来自同一研究。
- 公开搜索还核对了 [2017 年另一项研究](https://doi.org/10.1093/abbs/gmx037) 和 [开放计算数据集](https://zenodo.org/records/21637705)。未确认有同一起始分母的结构、可溶单体和热后结合三项直接读数，故未作为主研究证据。未进行系统性文献综述。
