# RT4 与 FDG 的临床汇总复算

[中文研究报告](研究结果.md) · [离线交互图](index.html) · [推导与限制](数学核验.md) · [计算输出](results.json)

本地审阅版，2026 年 12 月 24 日。解压后用浏览器打开 index.html 即可使用，无须联网。页面只在点击外部文献链接后才会访问期刊。新成果由用户自己决定发布。本包不含第三方原文、图片、逐人临床记录及人工提取的配对点清单。

## 复算资料

[Long 等，BMC Medicine 24, 66 (2026)](https://doi.org/10.1186/s12916-025-04589-8) 的原文与首份补充材料来自 [PMC12866200](https://pmc.ncbi.nlm.nih.gov/articles/PMC12866200/)。下载链接对应本次核验的版本。将两份资料存入同一个 inputs 目录。

| 文件名 | 来源与用途 | SHA-256 |
|---|---|---|
| rt4.pdf | [原始 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC12866200.1/PMC12866200.1.pdf)，临床方法，第 8–9 页计数，第 11 页图 6，第 12 页图 7 | 4066edd709dfd4fc4d730fb893b0fbca641787fb782cc1d123c74c921f6d191d |
| rt4_supp.docx | [原始 DOCX](https://pmc-oa-opendata.s3.amazonaws.com/PMC12866200.1/12916_2025_4589_MOESM1_ESM.docx)，补表 1 和 2 | e7067c3485b9a5b6bbe6cffb09ffc0d29d477af97475749e54446193673a4abd |

此外用[注册记录](https://clinicaltrials.gov/study/NCT06851663)和[另一项独立研究](https://doi.org/10.1172/JCI185408)核对对照范围。它们不参与计算。临床单位与图中刻度、颜色、区域、印刷标签由人工阅读与程序校验相结合。程序检查版本、文字定位点、刻度像素及表格，不对临床图像读片。

## 运行

实测 Python 3.12.14。代码不联网。安装依赖需要本地包或访问包源。下面的 inputs 可以替换为已有目录路径。不要使用关闭断言的 -O 选项。

```text
python -m pip install -r requirements.txt
python -B run.py --inputs inputs --out repeat.json
python -B test_rt4.py repeat.json
```

[主程序](run.py)未设置 --out 时会覆盖 results.json。如需在本地核对选出的像素，可加 --cert local_pixels.json。运行 [view.py](view.py) 可用 results.json 重写交互图中的数据。未修改输入时无需重写。解压后没有原文也可单独运行 python -B test_rt4.py 检查随包的结果、数学关系、合成图形和反例。此步骤不检验原图像素。

| 文件 | 内容 |
|---|---|
| [check_moments.py](check_moments.py) | 直接解析补表 XML，生成和核验 36 组正实数构造，只输出汇总 |
| [markers.py](markers.py) | 搜索彼此分离的图 6C 证据像素，候选数量是可证下界 |
| [verify.py](verify.py) | 有理数复核颜色、距离、方向和分组均值，计算额外检出的均值和排名保证 |
| [check_pixel.py](check_pixel.py) | 独立的像素权重分摊与卷积验证，可单独以 PDF 路径为参数运行更多情景 |
| [test_rt4.py](test_rt4.py) | 236 项整数排名比较、人数动态规划、从无到有的分配、几何和反例检验 |

results.json 中 source 对应原文和补表，patient_summary 与 bar_scenario 为两种计数口径。synthetic 为合成反例，extra 是额外灶的均值与计数界。ranks 各行依次为应严格超过的 FDG 读数个数、可保证的额外灶数、比较值上界。markers 和 weighted 记录两套图像计算。使用主半径和刻度容差的首行是主要读图结果。

[原始问题](plan.md) · [读图前追加记录](extensions.md) · [首轮读图后追加分析](followup.md) · [事后排名分析](ranks.md)。记录用于区分探索顺序，没有公开时间戳或预注册效力。包内 SHA256SUMS.txt 用于检查交付文件，另两份第三方原始资料在运行时单独核验。
