# 纳米抗体前期研究 69　·　光谱恢复与结合活性

建议先看[中文简报](output/pdf/nanobody_bridge_zh.pdf)及[交互图](index.html)，需要核对分析时打开[研究全文](研究结果.md)。本地研究资料，不代表论文发表或新实验成果。

## 复核方式

[原文与测读说明](sources.md)　[计算附录](methods.md)　[原始分析计划](plan.md)　[读图扩展](extension.md)　[组成分析计划](composition_plan.md)　[数学反例补记](addendum.md)

解压到独立文件夹，使用 Python 3.11 或更新版本在该文件夹运行 `python reproduce.py`。只用标准库，不联网。程序会重写当前目录的结果 CSV，保留 source 下的输入和计划。需要保留手改的结果时请先复制整个目录。

1. analysis.py 枚举读图范围，给出基线差的临界值及见证位置。
2. composition.py 生成归一化例子及 4 份三时点联合表。paths.csv 的 mass 是精确分数。shared_pairs.csv 是一组反例两端共用的两张相邻表。
3. sensitivity.py 复核两组各 32,768 个角点和连续区间的保守余量。
4. calibration.py 计算 13 行的最佳保证误差、斜率、删行结果与荧光门槛的对照。
5. verify.py 逐项枚举光谱整数热端，复核 125 类路径的不等式、精确分数边际和转移表。用相交区间传播复核最坏误差。最后与 [29 个原始校验值](source/frozen.md) 比较。

复算以转录和测读数据为起点，不自动重连网页、不重新测量原图。交互图和简报为生成时快照。完整包与精简包各有独立 SHA256SUMS.txt，精简包不含全文、交互页面或 PDF。没有新增实验，没有经过外部审稿。研究材料先交付用户本人。
