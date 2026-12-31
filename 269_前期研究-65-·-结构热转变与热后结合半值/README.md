# 前期研究 65　·　结构热转变与热后结合半值

[四页简报](output/pdf/nanobody_midpoints_zh.pdf)　[交互图](index.html)　[全文](研究结果.md)　[原始来源](sources.md)　[数学附录](methods.md)

在三篇论文的原图范围下，任何共同非降换算的最坏误差都至少为 20°C。读数余量和跨论文差异会显著改变该值。四页简报同时列出削弱与消除这一界的条件。仅供本地审阅。

## 复核方式

解压到可写目录，在目录中用 Python 3.11 或更新版本运行以下命令。只需标准库，不用联网，无须原始论文文件。会覆盖同目录中 11 张计算结果表。请保留原始换行并关闭优化模式。

    python reproduce.py

[计划](plan.md)　[补充问题](extension.md)　[第一次计算后加做](posthoc.md)　[论文证据](sources.md)　[推导和复核方法](methods.md)　[冻结校验值](source/frozen.md)

## 阅读顺序

- [逐行对应](source/summary.csv)、[每处信号](source/points.csv)、[图形纵坐标](source/axes.csv)为输入。J、C、H 是主组，Y 和 T 作为外来对照。F 是 H 同一篇的融合形式。光密度只用于 C。其余均用百分数。inf、-inf 表示相应方向无界。空格表示无相应观察值。
- [逐条范围](records.csv)中 tm_lo、tm_hi 为 Tm 端点，lo、hi 为跨线下上界，choices 为各分支。diff 为半值区间减 Tm。can_recover 为允许回升的状态数，patterns 为总状态数，gaps 为不相接的缺口数。
- [结果对照](scores.csv)的 direct 为直接采用 Tm，additive 为共用一个加法校正，constant 为统一输出常数，monotone 为共用非降曲线。separate 表示允许每篇独立建模，free_offset 为共同曲线加不限幅度的分篇平移。D_at_5 等是达到指定最坏误差所需的最小校正跨度。温度均用 °C。
- [顺序对](pairs.csv)、[路径约束](constraints.csv)、[跨度与误差](frontier.csv)、[每组达到界的实例](solutions.csv)依次给出完整计算。比较符号 > 在 comparisons 栏用作从左到右的有向边标记，左项 Tm 较低。shift 为分篇平移，f 为非降值，fitted 是两者之和，allowed_point 是允许区间内的一项，distance 为两者距离。
- [留出一篇](transfer.csv)记录训练平移范围和留出篇最有利的最坏误差。[删除影响](removals.csv)列出容许不同误差时的所有最小删除集合。仅针对共同非降曲线。
- [敏感性](stress.csv)、[各情景的区间](ranges.csv)与[额外余量的数值转折](breaks.csv)记录各项假设变动。pp 为加减百分点，tm 为显示半格之外再加减的 °C，q 为目标百分比。first 改首点参照，last 改末次下穿，wide 加入宽读数。grid3 仅限 J、C、Y 三个共有横坐标，clip 将位置截平至 40–70°C。base 为主组三篇，addY 加 Y，five 另加 T，fusion 再加 F。no 表示指定项移除。

离线入口依次调用 [主计算](analysis.py)、[敏感性检查](stress.py)和[另一套复核](verify.py)。前两者共用[基础计算](public.py)。PASS 仅代表输入、输出和声明的算术检查通过，未检验真实实验误差。
