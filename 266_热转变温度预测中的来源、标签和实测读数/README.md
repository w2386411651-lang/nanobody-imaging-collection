# 热转变温度预测中的来源、标签和实测读数

[四页简报](output/pdf/nanobody_labels_zh.pdf) · [交互图](index.html) · [研究全文](研究结果.md) · [对前一项的解释更正](correction.md)

## 复核方式

在新的文件夹解压。保留 source 文件夹。以 Python 3.11 或以上版本运行 `python -B reproduce.py`，使用标准库即可，全程离线。请勿使用 -O。程序会重建目录中的结果表并逐项校验，耗时取决于硬件。要先核实最重要的上限，只运行 `python -B certificate.py` 即可，无需先做最优分组搜索。

[立项记录](plan.md) · [任意分组的追加问题](extension.md) · [独立上界与删篇](certificate_plan.md) · [两图混用](mixture_plan.md) · [数学说明](methods.md) · [资料来源](sources.md) · [23 份冻结校验值](source/frozen.md)

## 复算有哪些步骤

1. analysis.py 核对 16 种状态和 24 条替换顺序。M 优先时二进制位从左到右为 V、M、P、R，P 优先时为 V、P、M、R。汇总时一律按字母取值。[全部状态](states.csv) · [层级与标签情境](hierarchy.csv) · [零贡献核对](zero.csv)
2. partitions.py 整篇重分组并穷举混合论文内部等人数的标签组合。[分布](partition.csv) · [行频数](frequency.csv) · [篇内重标](within.csv)
3. panels.py 与 mixture.py 复核图上读数、两列共同评分、混用与临界半径。[两图一致性](agreement.csv) · [八项对照](contrasts.csv) · [共享偏移](shared.csv) · [逐行组合](mixture.csv) · [共同权重曲线](curve.csv)
4. bounds.py 用集合划分递推复算各篇和总体可达上下限。[每篇整数结果](by_paper.csv)里的 factor 为 24 条或指定路径的平均分母乘并列种数，除以 factor 后仍为百分之一摄氏度的篇内总值。[总体界限](global_bounds.csv)均为 °C。VPR 依次代表更换测法组名次时，全表数值、论文名次和组内次序是否已换成正式表。
5. certificate.py 不调用主优化程序，只使用匿名评分和[整数证明资料](source/proofs.csv)，核查任意分组、最小组规模与逐篇删除的[上限](ceilings.csv)。verify.py 复查第 67 项基准、替代分组、零项原因及读图界限。离线复算不包含字体排版及从第三方原件重新摘录数据。
6. SHA256SUMS.txt 记录各交付文件校验值。浮点数末位因运行环境不同，文件校验偶有差异时请先对比结果。核心界限和读图判别使用整数或有理数。

可选的 construct.py 只用于寻找候选证明，需要 NumPy 和 SciPy，输出 candidate_proofs.csv。标准复算不依赖它。不同求解器可能给出不同的同值证明，若要核验新的证明可在独立副本内替换 source/proofs.csv 后只运行 certificate.py。交付时的 23 项校验针对原始证明资料。

所有成果先在本地提供。未向第三方发送资料，未代为发布。
