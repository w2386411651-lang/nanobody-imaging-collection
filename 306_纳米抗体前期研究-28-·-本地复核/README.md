# 纳米抗体前期研究 28 · 本地复核

先打开 [index.html](index.html) 或阅读[四页中文版](output/pdf/nanobody_shared_zh.pdf)。完整论证见[研究报告](研究结果.md)、[数学附录](theorem.md)和[来源记录](sources.md)。图表不需要联网。工作簿来自原研究，曲线与汇总为本地再分析。

## 复算

在本目录内使用 Python 3.12，保持断言启用。单独执行下列第一条命令只用标准库。第二条另需 openpyxl、NumPy、SciPy，并做独立数值复核。实际验证环境为 Python 3.12.14、openpyxl 3.1.5、NumPy 2.5.4、SciPy 1.18.1。

```text
python -B rerun.py --quick
python -B rerun.py
```

复算只把源数据和分析程序复制到新的临时目录，从头计算，与原目录中的结果逐字节比对。快速版核对 5 个主要有理数证书，完整版本还包含浮点复核和明细表，共 11 个文件。不同库和求解器版本可能给出不同的等价浮点解，可优先看快速版。完整复算通过后更新 [run_check.json](run_check.json)。压缩包中的 SHA256SUMS.txt 标识交付时的文件。

## 阅读顺序

1. [事前问题](plan.md)与[后续问题](overlap.md)、[敏感性设定](sensitivity.md)按提出顺序保留。课题基于旧表，计划为本地记录。
2. [read_cftr.py](read_cftr.py) 读取工作簿原始十进制数。[cover.py](cover.py) 提供区间与单对比较函数。[sharp.py](sharp.py) 重算第 27 项全域计数上界，输出 [sharp.json](sharp.json)。
3. [graph.py](graph.py) 与 [witness.py](witness.py) 构造共用读数和尺度的可行解。[proof.py](proof.py) 生成 [evidence.json](evidence.json)，[verify.py](verify.py) 不依赖上一步的保序求解器，直接比对原始位置和保存的构造，生成 [audit.json](audit.json)。
4. [threshold.py](threshold.py) 分别考察 T8 每一段与所有端点，包括完全持平的条件，见 [threshold.json](threshold.json)。[sensitivity.py](sensitivity.py) 另查单个零点与浓度精度，见 [sensitivity.json](sensitivity.json)。
5. [alt.py](alt.py)、[alt_overlap.py](alt_overlap.py)、[alt_threshold.py](alt_threshold.py) 分别给出原表另读与数值计数、端点优化、逐区间优化。[compare.py](compare.py) 逐项对比，见 [compare.json](compare.json)。这些是独立实现，未增加独立数据。

## 表格字段

[逐点表](witness.csv)每个实例 348 行。raw_1 和 raw_2 为双孔，allowed_low、allowed_high 为该实例允许范围，fitted_original 为原读数单位的拟合，fitted_minus_blank 为扣除均值零点后的数值，scale 是本条曲线换算系数，scaled_response 为两者乘积。excel_row 回指[原表](source/41467_2019_10714_MOESM4_ESM.xlsx)行号，列对应见[来源](sources.md)。

[重叠区间表](overlap.csv)每例九行。positive_overlap_factor 是交集最大正浓度除以最小正浓度，W_percent 用缩放后的端点差除以两侧缩放后原始极差中较大的一个再乘 100。每例最小 W_percent 即 Q 的百分数。

basic_2_5 与 basic_1_2 是预先设定的两项共享值检查，下标是 1/H 的分数。flat 与 peak 对应图中的两条曲线。near_flat 与 near_peak 是接近连续上界的一组设置。另八套 corner 构造仅存于精确证书，部分角点不满足 G3a 方向排除条件，仅用于证明插值。CSV 用小数方便阅读，精确计算请用 JSON 中的分数。

数据均为本地保存。没有送审、对外推送或代为发布。
