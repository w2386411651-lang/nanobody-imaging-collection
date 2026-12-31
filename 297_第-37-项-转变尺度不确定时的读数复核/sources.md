# 文献与数据来源

[本项完整报告](研究结果.md)　[复核步骤](README.md)

## 数据溯源

[NanoMelt 论文](https://doi.org/10.1080/19420862.2024.2442750) · [作者固定版本](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/tree/dc6a141f767aa1d913eb439b49f4df3563feca25/notebooks/data) · [公开拟合档案](https://gitlab.doc.ic.ac.uk/api/v4/projects/sormanni-lab%2Fnanomelt/repository/files/notebooks%2Fdata%2Fnanomelt_fitted_results.pkl/raw?ref=dc6a141f767aa1d913eb439b49f4df3563feca25)。本项使用第 36 项的匿名数值提取，原文件 SHA-256 为 c129be7c24ffe46188835d45e569bb01cfc3edc3c1390dddc86f9990a3150bb6。合辑位置 36_anchor 的 extract.py 只对该版本检查数据标记。源自原始信号的数值以 source/numeric.npz 分发供本地复核。第 35、36、37 项反复使用同一档案，不累加独立样本量。

source 中 reference.csv 提供 H₀、δ 和参照边界标志，sparse.json 提供上次选择的标量位置，compression.csv、widths.csv 和 strict.csv 提供上次的数值对照，均从第 36 项校验清单逐项核对。observations.json 是本项核验使用的归一化十进制输入。归档号为首次读取顺序，组号为每一标识首次出现时分配的编号。比例的计算统一为归一化后 350 nm 除以 330 nm。未使用去趋势后强度相除。本地包不包括序列，资料来源权利归原作者和发布方。

## 已有工作与本项区别

- [Žoldák 等，2017](https://doi.org/10.1002/pro.3170)讨论直接使用荧光比值的解释问题。[Augustijn 等，2019](https://doi.org/10.1016/j.ejpb.2019.06.001)已联合拟合强度、比值及其导数。此处考察允许偏差时所有相容参数对上下限的约束。
- [Jaulin 与 Walter，1993](https://www.sciencedirect.com/science/article/abs/pii/0005109893901064)提出有界误差下的非线性集合反演，递归细分参数空间并给出内外逼近。[Rumschinski 等，2010](https://doi.org/10.1186/1752-0509-4-69)在生化动力系统中利用凸松弛和模型排除方法处理有界噪声。这里采用了指数曲线割线、切线与非负组合处理同一尺度的全段排除。
- [Campi、Garatti 与 Ramponi，2015](https://federico-ramponi.unibs.it/publications/proceedings_2015_cdc_ncscenario.pdf#page=2)指出一般非凸优化的支持限制可能无法预先给出固定数量界。一般非凸先例不直接推出本文的受限双通道模型也能构造任意多条必要的观测。具体构造见[不可删读数](lower.md)。
- [Agarwal、Har-Peled 与 Varadarajan，2004](https://graphics.stanford.edu/courses/cs468-06-winter/Papers/har-peled-JACM2004%20fitting.pdf#page=1)研究几何量的子集逼近。这是[允许信号超限时的证明](approximation.md)所涉及的既有几何背景。
- [Python Decimal 文档](https://docs.python.org/3/library/decimal.html#decimal.Decimal.exp)说明 exp 按最接近值正确舍入的性质。核验器保留比外扩精度更多的中间位数。

未把上述论文中的一般方法列为本项原创。定向检索不能排除已有相同或更强结论的论文。
