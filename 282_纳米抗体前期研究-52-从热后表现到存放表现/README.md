# 纳米抗体前期研究 52　从热后表现到存放表现

[交互图](index.html) · [四页中文简报](output/pdf/nanobody_storage_zh.pdf) · [完整报告](研究结果.md) · [计算证明](proof.md) · [数据归属](sources.md) · [计划与追加项](plan.md)

本目录供本地审阅。保留目录结构打开 index.html 即可切换读图容差与观察范围。网页、PDF、Markdown 是固定版本。图表基于公开体外读数。这里没有新样品、临床结果或投稿记录。

## 复算

在解压后的副本根目录，以 Python 3.12 依次执行。主计算只用标准库，可断网运行，复算会重建同名数字表。请保留原有目录结构和换行。

```text
python -B freeze.py
python -B readings.py
python -B orders.py
python -B paired.py
python -B reverse.py
python -B sensitivity.py
python -B optical.py
python -B radius.py
python -B grid.py
python -B verify.py
```

可选的 [linear_check.py](linear_check.py) 需要 NumPy 与 SciPy 以及后者自带的 HiGHS。用 python -B linear_check.py 运行，独立核对 49 个差值端点。无这些依赖时，其余检验仍可执行。verify.py 会检查当前包的 SHA256SUMS.txt，使用原始文件，勿用表格软件重新保存。清单不包含压缩包自身或输入图片。链接见数据出处。

## 如何使用通用比较函数

[rank_bounds.py](rank_bounds.py) 可单独取出使用。每一行都是一个位置，字段名是同一组对象，字段值是从上到下的像素区间。顺序从小信号到大信号。省略缺测项。用一个与原论文无关的纯数字例子验证方向。

```python
from rank_bounds import thresholds, difference_bounds

rows = [dict(a=(0, 0), b=(3, 3)), dict(a=(15, 15), b=(0, 0))]
print(thresholds(rows, 'ab', 'ba'))           # (3, 3)
print(difference_bounds(rows, 'ab', 'ba', 2)) # (-19/2, -2)
```

函数用精确分数返回结果，第一项为最早可打平的半径，第二项为第一个排序严格落后所需半径的下确界。若严格落后永远不可能则返回 None。若第二项为零，需检查初始差值判断是否已可能严格落后。差值函数的两个端点使用纵向像素单位，若换成信号单位，请遵循[数学说明](proof.md)中的共同轴约定。

## 文件索引

| 数据及程序 | 用途 |
|---|---|
| [freeze.py](freeze.py) · [排序表](source/freeze.csv) | 只读取既有三幅热后图。K01 至 K24 是按代码内排列顺序生成的编号，跨研究不表示同一材料 |
| [readings.py](readings.py) · [读数](points.csv) · [刻度](ticks.csv) · [复核差](differences.csv) | 整合两份估读，保留共同范围、基线和缺失标志 |
| [orders.py](orders.py) · [全部排序](orders.csv) · [预定次序](scores.csv) · [汇总](summary.csv) | 比较给定次序和事后最佳。within 列为只要求每条曲线不增的代价，joint 另加排名约束 |
| [逐对](pairwise.csv) · [删除](leave_one.csv) · [覆盖](tolerance.csv) · [连续分段](segments.csv) · [跨图](transfer.csv) | n_ab 统计 a 信号确定大于 b 的位置数。leave_one 的 second_score 在 F 是展开起始温度，在 J 是半衰期 |
| [paired.py](paired.py) · [范围](paired.csv) · [可行坐标](witnesses.csv) · [倒序核对](reverse.csv) | 同一组中心下的差，extra_pp_for_delta 只适用于差值，base_loss 列始终用基础余量 |
| [临界点程序](radius.py) · [结果](radius.csv) · [示例](radius_witness.csv) | 像素从初始范围起算。more_to 列在扣除 2 像素后按名义纵轴换算 |
| [放宽](sensitivity.py) · [固定余量](fixed_pp.csv) · [误差线情景](wide.csv) · [分数范围](score_intervals.csv) | 额外百分点、可见端帽和输入评分范围分别检验 |
| [光学计算](optical.py) · [比值](optical.csv) · [差值](optical_diff.csv) · [次序](optical_loss.csv) | 共享分母、零点与端帽。outline 是柱顶，bars 是误差线 |
| [独立检查](verify.py) · [小型整数枚举](grid.py) | 保序可行性、集合覆盖、连续段数、共同中心、行序和精确边界检查 |

F、J、WA、WB、O 对应[数据出处](sources.md)所列四篇论文的五幅图。W 合并 WA 与 WB 的排序约束，两图纵轴尺度相同，位置不合并。J_clear 留四项都清晰的 6 处。J_complete_below 为 7 至 10 处，J_tail_no10 为第 7 至 11 处排除第 10 处。J_early 为前六处。WA_clear 去第 3 处，WB_clear 去第 2、3、4、6 处。F_strict 只留第 2、8、10、11 天。

报告数字保留适合阅读的位数，主排序计算、差值与半径采用分数。有首尾盖线的图不保证每个端点都能识别。原始图片受各自版权条款约束，压缩包未包含图片。
