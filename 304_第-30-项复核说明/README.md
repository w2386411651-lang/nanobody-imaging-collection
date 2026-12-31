# 第 30 项复核说明

打开 [index.html](index.html) 可离线查看图表。拖动共同指数，第一页展示各对区间，第二页同步展示能解释三组数据的最低半高点倍数。页面只做显示精度的计算。其余材料包括 [PDF](output/pdf/nanobody_coverage_zh.pdf)、[研究结果](研究结果.md)、[组检验证明](theorem.md)、[形状与区间证明](shape_notes.md)、[坐标和方法先例](sources.md)。

## 离线重算

在本目录的可写副本中运行。不需要联网或账号。不要用关闭断言的优化开关。

- 精确核验主要计算，运行 `python -B rerun.py --quick`。仅使用 Python 标准库。重建 7 个 JSON 文件并核对 SHA-256，另对 472 种配对设置做第二次有理数消元。对数函数部分使用高精度十进近似，见形状说明。
- 完整核验，运行 `python -B rerun.py`。本次测试环境为 Python 3.12.14、openpyxl 3.1.5、NumPy 2.5.4、SciPy 1.18.1。按此环境比较 13 份计算文件的字节内容，写入 [run_check.json](run_check.json)。不同平台、版本或数值库可能给出不同的数值见证或末位小数，导致字节核对失败。数学结论应另看分数与区间证书。
- 运行脚本会在 tmp 下建立临时副本。原表仅供读取。外部引用网页不参与计算。SHA256SUMS.txt 收录打包文件的散列，不含散列表自身。

## 核验路线

1. [cohort.py](cohort.py) 调用 [extract.py](extract.py) 和 [read_cftr.py](read_cftr.py) 的原表读取函数，生成 [cohort.json](cohort.json)。不需单独运行从前项沿用的读取模块。110 条曲线中包括拆开的技术列，118 对比较与 27 个分组存在数据复用。
2. [hill.py](hill.py) 以分数重建 [配对表](pairs.csv)、[计数](counts.csv)、[整组表](groups.csv) 和 [配对](hill.json)、[整组](groups.json) 见证。feasible 表示有解，same_K 是共同半高点，upper_half 是两边最高浓度都至少达到半高，both_inside 还要求两边首正点都不超过半高。endpoint_bound 为仅用末点的上限，max_fraction 为固定指数上确界，attained 表示上确界能取到。没解的上确界留空。JSON 中 H=2.5 写作 5/2，避免按斜线拆键，直接读记录内字段。main 与 secondary 的定义见 [计划](plan.md)。
3. [shape.py](shape.py) 导出 [shape.json](shape.json)。[triples.py](triples.py) 用一维直接法重算全部共同 K 组，保存 [冲突行与反例](triples.json)。其中 tlo、thi 以原始轴的 h 次幂计，K 字段用 M。临界容差的左右端分别是不能通过和已经通过的有理数。分组原则见 [事前补充](joint_plan.md)。
4. [exponent.py](exponent.py) 以向外包围的整数平方根覆盖 1≤h≤2，[结果分段](exponent.json) 内 yes、no、active 分别代表整段通过、整段不通过、只由相交的两条约束决定。[spread.py](spread.py) 对 [最低跨度见证](spread.json) 核验。同一组在这里改用 nM 表示。h=2 时 T 为 K²。该连续追查与双对数凹性均是探索性补充。
5. [verify.py](verify.py) 直接在两个半高点幂组成的平面做第二次有理数消元。全部 472 项都核对了可行性、共同 K、覆盖、内部半高点及有解项的坐标下界。这一路使用共享的原表提取。[alt_hill.py](alt_hill.py) 调用 [independent.py](independent.py) 的另一套读表方法，对 18 对直接比较按两套设置、两个指数运行 1824 次线性规划。72 项分类一致，可行项的精确上确界都落入对应数值二分区间。见 [数值结果](alt_hill.json) 和 [汇总](audit.json)。
6. [source_check.py](source_check.py) 从 CFTR 源文件单独核对 T27 的表头、空格与数值。以不同的数值求解方法检查三对 K 区间及 h* 上下各百万分之一的相容性。见 [结果](source_check.json)。所有程序来自同一分析过程，不代表外部团队复现。

本项只做公开体外数据的数学核验。图表、结果文件和代码用于本地核查，未经独立同行评议。
