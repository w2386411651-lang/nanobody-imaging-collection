# 第 31 项离线复核

[离线图表](index.html) · [四页简报](output/pdf/nanobody_unpaired_zh.pdf) · [研究报告](研究结果.md) · [数学证明](theorem.md) · [来源与坐标](sources.md)

图表中选择 123 或其他排列，仅改变测量在各行间的对应，不会改写工作簿。第一张图列出 6 种关键情况，第二张图为 6×6 组合。绿色表示至少有一组参数满足约束。图表使用已证明的组合判据，数值为显示方便而四舍五入。

## 从源文件重算

在解压后的可写目录运行。仅用本地文件，不联网。请保留断言。完整副本内的 SHA256SUMS.txt 可核对原文件。

- 快速复算可运行 `python -B rerun.py --quick`。用 Python 标准库重新读表，从原值复核两行证书和基线范围，比较 4 个 JSON 文件的字节内容。
- 完整复算可运行 `python -B rerun.py`。在本地 tmp 临时副本重建 16 个计算结果，并更新 [核对清单](run_check.json)。测试环境 Python 3.12.14、NumPy 2.5.4、SciPy 1.18.1、openpyxl 3.1.5。浮点求解器在不同平台可能产生不同的可行见证和末位小数，影响整文件散列。核心推导采用原表十进数所对应的分数。
- 如需单独复核某步，按下面的顺序在副本内运行对应文件。脚本目录下应有 source 子目录以及所附六份工作簿。[最初计划](plan.md)与[选表补记](selection.md)区分主核查和探索性问题。

## 文件对应关系

1. [reader.py](reader.py) 读取源文件、工作表及列坐标，将选中位置按升序存为 [panels.json](panels.json)。每条记录包括 x、表内行号和经过方向处理的原始读数。另有 [三列算术核查](column_audit.csv)、[三元组的共同差值](same_shift.csv)、[均值及样本标准差](summary_check.csv)、[重复数据索引](relations.json)。
2. [solve.py](solve.py) 计算[带编号的块](labelled.csv)和[行内身份不确定的组](ordering.csv)。前者代码顺序为 12、13、23、123，后者为至少一种、原列、所有排列，1 表示通过。CSV 中开头零可能被电子表自动隐藏，请作文本读取。best、file、worst 为放宽量下确界的保守上端，gap 为最后和最先通过之差。H=free 表示未知共同基线、无幅度倍率上限。d 以比例表示。详见 [labelled.json](labelled.json) 和 [ordering.json](ordering.json)，关键字以分数存储，points 中固定基线时为 s 的端点，未知基线时为 s 和按 D 归一的 b。
3. [count.py](count.py) 用另一路消元求出所有顺序敏感案例的精确计数、最少改变行数和明确的相反例子。[counts.json](counts.json) 中 new_order 键为行号，列表元素从 1 开始编号。s 为 K 的负 h 次幂，core 每行是一个 a s + c b + e ≤ 0 的系数三元组和是否严格的标志。固定零点时 b 已被吸收。只有前后顺序是数学反事实，原始工作簿没有改动。
4. [short.py](short.py) 给出[两例简短证书](short_proof.json)，其中 order 内部编号从 0 开始。第一例固定基线，pt 第二分量按原始方向取负。第二例自由基线，用原表单位。[two_rows.py](two_rows.py) 直接检查 PD-L1 案例的[必要不等式与充分构造](two_rows.json)。[baseline.py](baseline.py) 对[可行基线](baseline.json)求区间。端点后的两个布尔值依次表示左右端点是否开放。
5. [alt_tnf.py](alt_tnf.py) 用不同读表程序和数值规划核对 [TNFR1](alt_tnf.json)。[independent.py](independent.py) 独立读取三组关键资料，复核 [列偏差和关键排列](independent.json)。[verify.py](verify.py) 核对全部关键阈值和小例穷举，见[验证计数](verify.json)。

用户仅授权本地交付，发布由用户本人决定。本包包含完整第三方附件，供核查使用。原文、原表的授权与衍生分析应分别核实。
