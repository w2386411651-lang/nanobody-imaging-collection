# 第 37 项　转变尺度不确定时的读数复核

本地审阅版　2026 年 12 月 29 日。先打开 [交互图](index.html) 查看 47 组中任一组的两次记录。第二页可在旧选点与等距对照间切换。亦可查看[三页简报](output/pdf/nanobody_scale_zh.pdf)、[中文报告](研究结果.md)、[中文速查表](结果速查.csv)与[原始资料](sources.md)。合辑内目录为 37_scale。

## 不依赖拟合程序的核验

在本项目录的副本内运行。使用 Python 3.12 标准库，不关闭断言。全量检查逐段执行区间运算，需要一些时间。

```text
python lower_check.py
python portable_check.py
python certify.py
python negative_test.py
python summarize.py
```

- lower_check.py 检查[反例证明](lower.md)的局部恒等式和有理界。任意 n 的构造仍需阅读证明。
- portable_check.py 只读 portable.json，生成 portable_bounds.csv。两者可单独复制到空目录。使用保留的 2,111 条读数核对主分析 94 份区间，不读取完整信号。轻量包附同一程序。
- certify.py 用 source/observations.json 和 final 目录的 376 份记录核对全部可行参数、排除权重及闭段覆盖，输出 checked.csv。详见[连续证明](math.md)。只检验界和见证参数，不要求求解器最优。对不同舍入版本，修改输入并同步改散列无法自动得到适用的新证书。
- negative_test.py 只在内存破坏第 36 号测试副本的六种信息，确认核验程序拒绝缺段、负权、错误内解、越界尺度、全零权重和矛盾端点。
- summarize.py 汇总结果并更新 results.csv 和中文速查表。使用 final 中的解、checked.csv、portable_bounds.csv、grid.json 与 source 中的旧记录。表中 full、sel、nine 分别指全部观测、旧选点、等距九温度，fixed 代表固定 1% 容差，H 仍可变。每个最小值的 outer 是下界、inner 是上界，最大值的方向相反。至少 1°C 的结论要求保守下界也达到门槛。

## 如需重新搜索证书

交付包已包含通过检查的结果。要独立搜索，另建空目录，只复制本项根目录的 Python 文件和整个 source 目录，不要把 final 或 proofs 当作起始结果。运行环境为 Windows x64，Python 3.12.14、NumPy 2.5.4、SciPy 1.18.1。并行搜索默认使用 6 个本地进程。

```text
python prepare.py
python grid.py
python cover.py full fixed sel nine
python refine.py
python tighten.py
python export.py
python portable_check.py
python certify.py
python negative_test.py
python summarize.py
```

prepare.py 从第 36 项的匿名数值和原选点重建十进制输入并比较。model.py 为公共计算函数。grid.py 计算 17 个尺度的起始内解。cover.py 生成首轮分段证书，refine.py 收紧各端点并排查没有初始可行解的固定 1% 记录，tighten.py 复查临界测次。处于当前目录的已有证书会被复用。不同求解器或版本可能选出其他有效的读数和权重，需重新验证。若没有核对齐全的 376 项，请保留失败状态，勿直接套用本报告统计。上次固定尺度的来源重建见合辑第 36 项。所有图表、报告和 PDF 均为交付快照。

## 记录结构

final 每份文件的 sides 依次为低端和高端。可行时 inner 包含中点 m、相对指数尺度 k 和八个纯态端点值 coef，按 330 nm 两态、350 nm 两态排列，每态为左右两端。parts 每项保存排除温度界、h 左右界、原限制行号及端点非负权重。行号从零起，按每 n 项一块的顺序为 330 下限、330 上限、350 下限、350 上限、比值下限、比值上限。空集用两段温度排除范围相接或重叠证明。

精简包按 0、1、2 标识 330、350、350/330。每条保留温度与点内索引。保留的比值写成两个整数的商，精确对应存档十进制强度之商。条数不包括元数据和证明权重。快速核验可读[逼近误差说明](approximation.md)。根目录 SHA256SUMS.txt 核对其余全部交付文件。
