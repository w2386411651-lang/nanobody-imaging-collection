# 纳米抗体评测分组和原图核验

[四页中文简报](output/pdf/nanobody_source_zh.pdf) · [离线交互查询](index.html) · [研究报告](研究结果.md) · [核验方法](proof.md) · [原始出处](sources.md) · [分析顺序与修改](plan.md)

本地审阅。以两次公开归档和一篇原始研究为线索，核查参考温度、留出分组和模型排名是否能同时成立。材料不含分子输入、上游工作簿、原文 PDF 或外部程序。统计表含归档数值，全部来源归原作者，未经公开发布审查。

## 离线复核

解压后进入根目录，使用 Python 3.12，保留断言。以下四条命令不需额外依赖或网络。均只读并核验现有结果。verify.py 使用另一套匹配和统计实现，并会在有清单时校验 SHA256SUMS.txt。该命令可能需要约半分钟。

```
python -B verify.py
python -B split.py
python -B graph.py
python -B impact.py
```

- [分组边界](split.csv)按单栏和双栏计算最少最多交集。六组为 2017 关键 16、核心 45、共同编号 51、可追溯 59、Tm-83 的 57、Tm-118 与归档预测一致的 57。check_split.py 以最小费用流独立计算。无法完整匹配时交集留空。[局部候选数](local.csv)不要求同时完成配对。[重建行号](mapping.csv)采用 0.00001 °C 的双栏口径。id 是 567 行表内的数据行号，ordinal 是 114 行表的数据行号，从 1 起计。
- [分层标记](strata.csv)中 held 为空表示没有对应编号，1 表示与留出表相交，0 表示有编号且没有落入该组。没有把 0 自动改写成拟合记录。source 中 panel 与 held 是匿名归档数值，external 的 actual 为 Tm-118 参考，other 为同编号汇编值。cross 是第 46 项沿用的原行号，doi 是其书目子集。
- [全部分数](scores.csv)及[归档分数](archive.csv)保留 Pearson、MAE、RMSE 和决定系数。full 为 118，outside 为未定位的 59，trace 为可追溯 59，held 为重建交集 15，restored 为 15 加未定位 59，remainder 为有编号的其余 44。后缀 agree 要求两版本 TEMPRO 预测相差不超过 0.005 °C。core_held 和 core_nonheld 将核心 45 按是否重建为留出分为 11 和 34。core_keep 与 only16 是分别去掉 34 和 12 条后的名单。original、core、catalog 分别指原表、保留的核心记录改用汇编、保留的全部可追溯记录改用汇编。
- [名单控制](alternatives.csv)中 assignments 计产生相同交集的完整匹配数量。[逐篇剔除](leave.csv)仅涉及能追溯的 DOI。[临界半径](breaks.csv)的 signed_radius 符号表示领先方向，绝对值是等宽扰动时的打平边界。weighted_halfunit 为各参考值的末位半单位按判据权重加权，Tm-118 栏统一使用 0.005 °C。以上精度均用于判断数值关系。
- [图形相容计数](compatible.csv)及[额外记录](extra.csv)由匿名 [geometry.csv](source/geometry.csv)复算。fixed 为固定图例的匹配数，unrestricted 为允许重排的上限，extra_fixed、extra_free 为覆盖所有行还需的最小额外余量。center 为可辨中心，cvar 加入校准与阈值变化，ink 纳入整个可见标记，ink9 和 wide 进一步放宽。BCD 允许同一对象在 B 与 C 任选。[方向检验](figure_effect.csv)中 only16 仅改变图上行，core_others 及 catalog_others 将相应其他行切换至汇编。hybrid 对能辨认的中心只允许上下两像素，其余按 ink。另有[相交条件](intersection.csv)。

## 完整包的可选上游校验

需要 openpyxl、numpy、Pillow、pypdf，外部文件的出处见 sources.md。将 2024 年 6 月初版另存为 early.zip，7 月以后版本为 paper_results.zip，2017 年 PMC 作者稿为 kunz17.pdf。把 Mao 的工作簿和 Ramon 的外测文件置于 inputs 文件夹，名称分别为 acs_61202867.xlsx 和 NanoMelt_83_external_dataset.csv。以下命令在核对散列后比较[版本记录](history.csv)、发布的数据列、图上刻度和匿名对应表。

```
python -B history.py early.zip paper_results.zip
python -B figure.py kunz17.pdf paper_results.zip inputs source/cross.csv
```

旧核对表和图例读法是条件输入。归档版本、图像尺寸或源文件不同应先分别检查，不直接覆盖旧表。计算一致不保证历史身份、训练独立性或实验归属正确。
