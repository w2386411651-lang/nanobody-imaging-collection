# 第 24 项　纳米抗体体外读数的选择顺序与统计限制

[先看四页简报](output/pdf/nanobody_uncertainty_zh.pdf) · [离线交互图](index.html) · [中文研究报告](研究结果.md) · [逐组汇总](overview.csv)

2026 年 12 月 28 日。本地研究材料，未发布、未投稿、未经外部复现。文件中的模型均用于检查既有读数，不提供真实结合机制或疗效判断。本专题未代为确认署名。

## 核心文件

- [完整原表与删行方案](drop.json) 中 omit 为分组内按横轴升序排列的零基序号，sheet_rows 是原工作表行号。每个 curve 按常数、振幅一、常数 K 一、振幅二、常数 K 二依次存储。单一成分时只有前三项。术语“删行”指暂时不向曲线施加该行约束，原值从未改写。
- [零偏差方案核验](rows_audit.json) 列出纯单饱和项以及线性背景加单项的逐套结论。[星号单元格敏感性](drop_missing.json)只把 E1 的 F8 标为缺失。
- [自由选择](widen.json)、[锁定首次选择](locked.json) 的 keep 是保留行的零基序号，lo 和 hi 是最小扩大量的有理数界。计算从全体保留行组合得到下界，再构造一条实际饱和曲线证明上界。[独立复核](widen_audit.json)同时检验是否有同样好的替代组合。[背景敏感性](background.json)给出阈值证明。
- [主表配对](aligned.json) 的符号次序由 order 指明。其他组见[全部面板](panels.json)，符号按正号优先的笛卡尔积排列。整数扫描分数的单位为原刻度千分之一。不要混同均值扫描、观测范围相容性、概率和实验数。
- [判据与先例](prior.md)和[最优常数](sharp.md)给出假设和证明。[核验一](verify_scores.md)复算主表分数，[核验二](verify_align.md)重建合并计数。额外表的独立核查覆盖原序分数。行配对压缩计数另见 [panel_alignments.py](panel_alignments.py)。
- [主计划](plan.md)、[追加计划](external_plan.md)、[统计补充](metric_plan.md)记录形成顺序。最少放宽行数、坚持首选与非负背景核查是观察结果后增加的探索。

## 原始资料

1. Oosterlaken 等，Nature 2025，[论文](https://www.nature.com/articles/s41586-025-09265-8)和[未改动的原工作簿](source/41586_2025_9265_MOESM4_ESM.xlsx)。图 1c 与扩展图 1e。文章标注 CC BY-NC-ND 4.0。主表 G1 对应 B5:E12，G2 对应 B14:B21 与 F14:H21。按工作簿十进制文本和数值精确读取。
2. Toyoda 等，Nature Communications 2023，[论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10282093/)和[未改动的原工作簿](source/41467_2023_39310_MOESM4_ESM.xlsx)。图 1b。文章标注 CC BY 4.0。追加资料的表头、来源和权利信息详见[来源说明](extra_notes.md)。

工作簿随本地复核资料保存。原件与本次分析分开，未授予额外再发布许可。若考虑公开，应另核对所需材料的权利范围与署名。

## 从两份工作簿开始复算

本次使用 Python 3.12、NumPy 2.5.4、SciPy 1.18.1。在此目录使用下行命令。需已安装相应依赖且当前目录可写。无需联网。原版和复算版的换行、浮点优化与库版本差异可能引起字节不一致。

```
python -B rebuild.py
```

程序创建临时副本，仅读取两个工作簿、分析程序和版式模板。重建后逐字节比对 23 个 JSON、CSV 和 HTML 文件。PDF 是交互页在联合选择两行状态下按 A4、背景图形开启、无浏览器页眉页脚的打印输出，未纳入自动字节比对。原始工作簿、报告和 PDF 另在压缩包的 SHA256SUMS.txt 中列出校验值。

若只核查主要几何结论，以下命令只需 Python 标准库，在已解压的专题目录运行。核验会重新写入对应的检查报告。

```
python -B read_main.py
python -B read_extra.py
python -B verify_rows.py
python -B verify_widen.py
python -B background.py
python -B verify_metric.py
python -B verify_scores.py
python -B verify_align.py --tamper-test
python -B verify_extra.py
```

报告中的“独立”指另一套计算实现使用同一原件，并非独立研究团队提供的新实验。所有结果都可在本地自行复核。
