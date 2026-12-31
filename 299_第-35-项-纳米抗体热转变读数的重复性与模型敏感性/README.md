# 第 35 项　纳米抗体热转变读数的重复性与模型敏感性

**本地审阅版　2026 年 12 月 29 日**　[四页简报](output/pdf/nanobody_channels_zh.pdf)　[离线交互图](index.html)　[中文报告](研究结果.md)　[推导](math.md)　[来源](sources.md)

解压后打开 index.html，无需联网。第一页可在 5 个采用比值信号的样品、各 2 次测量之间切换。图下方的小表固定展示第 65 行。第二页选 100 个通道齐全样品中的任意一行。第三页可查看去残差对照，并逐行查两次拟合值的标准差和名次。第四页切换外部信号组。图是固定版本的数值快照，曲线图每三个点显示一个。完整数值用于分析。

这里讨论的是体外测量资料的计算敏感性。一次测量的两个信号通道共享条件。原表的四格样本标准差、两次代表温度的样本标准差、换拟合方式导致的温度移动分别回答不同问题。温度和位移均以 °C 表示。C、K 分别代表方程中直接用摄氏数值或绝对温度的倒数。

## 快速核验

在解压后的本项根目录运行。合辑内路径为 35_channels。使用 Python 3.12 的标准库即可，保留断言。

```text
python verify.py
python checks/ranking.py
```

第一项用有理数核对四格平方和、协方差与通道方向，检查测次合并、拟合剖面、多起点、33 项两位小数标签的误差界。输出 n=33、total=9.41、one=0.014703125。第二项从每次代表温度另算 34 行的均温和两次标准差，复核[名次](checks/ranks.csv)与[20 种排序比较](checks/orders.csv)。表中 min_gap_degC 是两种拟合都须满足的最小样品间差距。两项快速核验读取已算好的结果，均不重拟合。

## 数值重算

用可写目录和单独的 Python 环境。实测为 Windows x64，Python 3.12.14、NumPy 2.5.4、SciPy 1.18.1、openpyxl 3.1.5。已装好依赖时无需联网。保留各目录层次，不要在根目录另加 CSV 和 JSON，避免清单计数变化。不要使用关闭断言的优化模式。

```text
python rerun.py
python checks/ranking.py
```

rerun.py 复制 source 中的 6 份输入，在 tmp 下新建独立目录，运行核心分析，逐份对照 18 份 CSV 和 JSON 的 SHA-256。输出目录显示在开头，复算结果保留。不同版本的优化器或线性代数库可能产生尾数差异，遇到摘要不一致应核对逐行数值、收敛标志和样品对应关系。后加的两份排序表由第二条命令另行验证。图表、文字和 PDF 不参与数值重算。

## 从归档原件重建

如需复核数值提取，先按[版本与链接](sources.md)在 originals 目录放入下列 6 个文件。保留原始字节，不要用表格程序另存。公开归档未整包附入，提取过程校验内容摘要。拟合档案只静态读取数据标记，来源笔记本只读取文本。

- manually_selected_full_study_all_temps.csv
- nanomelt_fitted_results.pkl
- nanodsf_plots.ipynb
- PMC11730357.1.xml
- dataset_640.csv
- FXN.xlsx（外部数据原件 42003_2025_9458_MOESM4_ESM.xlsx，仅改名）

```text
python rerun.py originals
python checks/ranking.py
```

原件模式会更新本目录的 [run_check.json](run_check.json)，建议在副本内操作。交付版记录来自原件模式，同一环境重建的 6 份数值输入与 18 份核心结果逐字节一致。包内 SHA256SUMS.txt 列出除它自身以外的文件摘要。

## 核对路径

| 想核对什么 | 程序 | 主要数据 |
|---|---|---|
| 手选读数与存档逐字匹配 | extract.py、grid_data.py、linkage.py | source 目录与 [匹配表](source/keycheck.csv) |
| 原图均值与标准差 | spread.py、paired.py | [逐行核对](reconcile.csv)、[拟合匹配](fit_match.csv) |
| 跨测次复现、重抽样、留一预测 | repeat.py | [平方和](decomposition.csv)、[预测](prediction.csv) |
| 两种温标与求解对照 | temperature.py、direct.py、single.py、stress.py | [比值](ratio.csv)、[直接拟合](direct.csv)、[单通道](single.csv)、[多起点](stress.csv) |
| 基线与外部近似 | freedom.py、transfer.py | [参数拆分](freedom.csv)、[外部检验](external_results.csv) |
| 原表选择与两次合并 | summarize.py | [测次](run_labels.csv)、[汇总](labels.csv)、[概览](summary.json) |

行号从第一个数据行起算。id 是拟合归档编号，row 是手选表行号，benchmark_row 是基准表行号。未匹配、缺一次或未收敛的记录按原状保留。使用来源与限制见[资料页](sources.md)。本包供个人审核，尚未经同行评议。
