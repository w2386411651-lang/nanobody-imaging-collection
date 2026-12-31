# 第 43 项　训练侧同论文行数和预测成绩的配对复核

[四页简报](output/pdf/nanobody_within_zh.pdf)　[离线图表](index.html)　[研究报告](研究结果.md)　[数学说明](proof.md)　[数据来源](sources.md)

## 查看

在本地解压后打开 index.html。首页可以检查 28 篇有配对排序成绩的论文。第三页可切换 58 篇论文，核对实际计数与两套异来源替代计数。全套资料仅供本地审阅。

- 先看[统计汇总](summary.csv)。pair 是同折排序，单位为百分数及百分点。row 是逐行绝对误差，单位为 °C。raw 为未调整改善量，adj 是扣掉其他论文共同变化后的改善量。两者的 low、high 都是原始成绩。正改善量代表训练侧同论文行数更多时结果较好。paper_mean 与 item_mean 分别按论文、按样本对或行平均。表中空白表示该项未计算。
- [配对清单](items.csv)的 i、j 是原 640 行表的行号，从 1 开始，逐行比较的 j 为空。[轮次表](steps.csv)中的 round 为 1–3，fold 为 0–2。paper 是唯一映射表按 DOI 首次出现编号，source 是跨论文关联组的最小行号。两者没有相同的编号体系。
- [三轮补充表](strong3.csv)需与旧折号一起用，[四轮表](design4.csv)可独立使用。s1 等列给出该轮测试折号。新分组没有新预测。
- [主计划](plan.md)固定已有成绩的比较方法。两项事后分析分别保留[识别问题](alias_plan.md)和[分组问题](separate_plan.md)。

## 只读复核

在解压目录内使用 Python 3.12，保留断言。每条命令独立运行。下列核验仅用标准库，主核验不依赖整数规划器输出状态。

```
python -B verify_stats.py
python -B verify_alias.py
python -B aggregate.py
python -B verify_design.py
python -B fourcode.py
```

verify_stats.py 用独立实现的定点整数和分数核对各设置及两种权重的主结果、701 条逐项对照和 70 行论文汇总。independent.py --csv 文件名 可另存完整未调整核验汇总，其中排序按比例表达，转为报告百分点须乘 100。

verify_alias.py 核对九个旧折及额外一轮的 696 个训练侧人数。aggregate.py 复算逐篇解并检验全局对应。verify_design.py 从各表独立统计配额改动和可替代集合。fourcode.py 以有限枚举核验四轮下界与已知组方案，时间较长。SHA256SUMS.txt 记录包内其他文件的摘要。

## 原计算与构造

运行环境为 Python 3.12.14、NumPy 2.5.4、SciPy 1.18.1，搜索使用 Java 8。contrast.py 使用 NumPy 重新生成配对统计并与文件比较。加 --generate 会重写表格。只在副本中重新搜索。可行解不唯一，重新搜索不保证产生原字节。

- assign.py --generate 寻找逐行置换，aggregate.py --search-global --generate 寻找逐篇边际置换。两者需要 SciPy。不同的置换表应连同相关明细重新核查。
- 三轮候选以 graph.py 生成约束，Improve.java 用整数种子搜索。建好空 tmp 目录后执行 javac -d tmp Improve.java 和 java -cp tmp Improve 3 245 45 1800000，随后执行 python fill.py 3 op --generate。upgrade.py 构造更严格的三轮来源编码，python fill.py 3 strong --generate 补入未映射行。只按逐行约束搜索的初版保留为 design3.csv。另试过逐列优化，未改善原结果。
- 四轮使用 four_seek.py 与 four_decode.py 搜索并填表，得到 four_plan.csv。再将该来源编码作为 tmp/share4.txt 输入 fill.py，运行 python fill.py 4 share --generate。若只想复用现成的来源编码，运行 python seeds.py 从表中提取三个搜索起点，无须 Java 和重新搜索。输出的空余行取法可能不唯一。
- 演示网页和 PDF 固定为本版，不会随改表自动重绘。该项目没有产生任何新模型预测。
