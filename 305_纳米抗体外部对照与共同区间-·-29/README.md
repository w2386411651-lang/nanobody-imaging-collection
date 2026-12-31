# 纳米抗体外部对照与共同区间 · 29

打开 [index.html](index.html) 可离线查看两个交互图。第 1 页调节共用的三个末点，第 3 页检查零点空间对功能曲线的影响。另有[四页简报](output/pdf/nanobody_overlap_zh.pdf)、[研究报告](研究结果.md)、[完整推导](theorem.md)及[来源与图号](sources.md)。

## 核算范围

进入本目录后使用 Python 3.12，保留断言。快速模式只需标准库，重新生成精确分析的四个主要文件。完整复算还需 openpyxl、NumPy 与 SciPy，使用独立读取和线性规划核对主组。已核对的版本为 Python 3.12.14，openpyxl 3.1.5、NumPy 2.5.4、SciPy 1.18.1。

```text
python -B rerun.py --quick
python -B rerun.py
```

程序将四个原始工作簿和脚本复制到单独的临时目录，重新生成分析结果，逐字节比较。完整复算检查 12 份文件并写入 [run_check.json](run_check.json)。数值优化器版本不同可能产生等价的不同解，主要的有理数判定不依赖该优化器。合辑或单项压缩包内的 SHA256SUMS.txt 是交付时的散列清单。

## 原始列和结果表

- [locations.csv](locations.csv) 把标识映射回原表列。U4 对应 μOR，U1、U2、U3 分别对应 δOR、κOR、NOPR，U0 是未转染细胞。MA 至 MH 对应补图 5 各面板，T 和 V 对应受体与空载体。P0 至 P5 对应另文图 1d 的六个水平。各曲线精确值及行号保存在 [panels.json](panels.json)。恢复带星读数的任务名带 x。
- [counts.csv](counts.csv) 中 none、same、both、left、right 为自由基线下的互斥分类。same 表示允许不移，无论还有哪些方向可行。both 表示两向都可行但不能不移。valid 为构造规则下有解的个数。flat 表示至少有一个平坦解。forced 要求构造可行且自由基线唯一方向。hit 还要求可平坦。
- [ranges.csv](ranges.csv) 含每项任务和两种设置的极值。fit_category 与 flat_category 按相同方式分类。fold_at_min 和 fold_at_max 均为给出该极值的一套代表解所含的共同浓度跨度。W 显示为百分数。其余 d、e 等列按列名区分小数比例或百分数。
- [boundary.csv](boundary.csv) 给出直接比较的最小放宽比例 d。free_not_right 是第一次容许不移或向左移的下界，flat_right 是达到向右极限时完全平坦的下界。未按显示精度判定。
- [locked.csv](locked.csv) 同时列出两套解的实际单位拟合值、扣除零点后的缩放值、尺度、允许范围与是否不同。[locked.json](locked.json) 保存精确分数。
- [anchors.csv](anchors.csv) 与 [anchor.json](anchor.json) 按两端相同的配对记录平坦性及需要的零点放宽量。缺零点时没有零行敏感性，正浓度单独就不能满足要求时也没有有限值。标准误倍数只针对正对照。
- [results.json](results.json) 存所有倍率的精确分段。rs 偶数索引为端点，奇数索引为开区间代表。mask 的 0 表示自由基线无解，1 表示自由有解但固定零点无解，2 表示构造可行且共同区间必须上升，3 表示有平坦解。range 只针对 2 和 3，按次序存每段上下端。
- [independent.json](independent.json) 保存主表另一路线性规划的比较。其 Fig 1b 列按表中顺序，某些配对与主程序相反，倍率互为倒数，掩码需逆序比较。[audit.json](audit.json) 汇总核对结果。

## 研究记录

[初始安排](plan.md)、[补充来源](addendum.md)、[纳入配对](panels.md)、[事后问题](anchor_plan.md) 按实际顺序分开保存。全部量均为模型可行性分析。完整程序顺序是 extract、analyze、anchor、locked，另行执行 independent，最后 verify。原始文件仅用于本地复核，未对外发送或投稿。
