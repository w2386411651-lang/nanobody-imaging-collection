# 结构信号与表观亲和力的联合解释

[离线交互图](index.html) · [中文报告](研究结果.md) · [证明与核查](证明与核查.md)

**结论适用范围**　对已发表的三条成对记录作有条件的数学分析。没有测量每个分子的状态。各条记录来自同一篇论文，不按三项独立研究计数。交互图中“原有水平”指未处理样品的共同参考值，光谱信号与结合贡献分开归一化。未将每个分子在处理之前的历史当作已知。

完整解压后直接打开 index.html，选择样品并切换“信号从哪里来”。橙色圆点表示信号占比的最低允许值。右侧另一数字按分子计。三个情景仅检查假设敏感性。

## 离线核查

本次使用 Python 3.12.14。在本目录内运行。下列命令只用标准库，不需联网。第一条核对交付文件，后三条在副本中从三行读数重新计算并刷新图表。

```text
python -B check.py
python -B bounds.py
python -B refresh.py
python -B check.py
```

## 可选的原表与最优化复核

```text
python -m pip install -r requirements.txt
python -B source_check.py --fetch
python -B verify_lp.py
```

如已有[论文原件](https://orbi.uliege.be/bitstream/2268/22269/1/Dumoulin_2002.pdf)，可放在 inputs/dumoulin.pdf 并省略 --fetch。source_check.py 检查版本摘要、原文表头和三条选定记录。公开原件未随包分发。verify_lp.py 运行独立的数值最优化，可能因平台和依赖版本呈现小量数值差异。各程序依赖断言，不要以优化模式运行。

| 文件 | 内容 |
|---|---|
| [plan.md](plan.md)、[additional.md](additional.md) | 探索顺序、已知信息、研究范围 |
| [sources.json](sources.json)、[observed.csv](observed.csv) | 来源、论文摘要校验值、三条原表记录。CD 列为百分数，亲和力比保留原始印刷精度 |
| [results.json](results.json) | 每条记录的反例、上下端点、三种情景和连续公式在整数百分比门槛上的值 |
| [curve.csv](curve.csv) | 300 行结果表，所有下限与门槛均按 0 至 1 的比例记录 |
| [bounds.py](bounds.py)、[refresh.py](refresh.py) | 计算和更新离线图 |
| [check.py](check.py)、[source_check.py](source_check.py)、[verify_lp.py](verify_lp.py) | 标准库核查、论文原件核查、独立线性规划 |

curve.csv 的 low_signal 是由低于门槛者贡献的 CD 信号占比下限，low_fraction 为其分子占比下限，high_cd_low_q 再要求相对结构信号超过一半。后缀 rounded 表示只计舍入，stressed 表示还放宽两项标定。symmetric_limit_rounded 是允许舍入后，使信号下限首次为零的对称偏差。results.json 中的 conditional 指低于门槛者的平均相对结构信号下限，若这类分子可完全不存在，值为空。

由用户确定前期科研方向。资料筛选、代码、数学分析及文字没有外部复现或本稿真人审阅记录。只交付本地，未投稿或公开。
