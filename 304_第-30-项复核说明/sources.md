# 资料来源与方法边界

2026 年 12 月 28 日。原始论文、出版方附件和方法检索分别列出。此项目为同一批已知资料上的新数学问题。没有独立盲测样本，也未据本次定向检索断言优先权。

## 工作簿与坐标

- [Sigoillot 等，2019](https://www.nature.com/articles/s41467-019-10714-y)　[原始下载](https://pmc-oa-opendata.s3.amazonaws.com/PMC6572788.1/41467_2019_10714_MOESM4_ESM.xlsx) · [本地原件](source/41467_2019_10714_MOESM4_ESM.xlsx)。第一张表 Figure1 a,b,c,d,e。D12、T2a、T27、T4、T8、G3a 的表头行依次为 4、17、30、43、56、70。Data1 至 Data3 各块浓度为 A、F、K 列，其后两列记 B 状态，再两列记 C 状态。这两个字母是本次内部索引。T27 主例三块 [T27] M 均取 Biot-2PT-NBD1 读数，列为 B:C、G:H、L:M。第一与第三块用行 31 至 40，第二块到 39 为止，第 40 行空白。没有插补。C 状态表头为 Biot-F508del-2PT-NBD1。只使用第一张表的这些数据，不把其他图的重用值当成独立数据。一个数据块一条曲线，不推断块内读数或块间生物学独立性。
- [Yu 等，2024](https://www.nature.com/articles/s41467-024-52947-6)　[全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11464722/) · [原始下载](https://pmc-oa-opendata.s3.amazonaws.com/PMC11464722.1/41467_2024_52947_MOESM6_ESM.xlsx) · [本地原件](source/41467_2024_52947_MOESM6_ESM.xlsx)。Fig 1b 行 4 至 9，浓度 A，U0 至 U4 依次为 B:D 未转染、E:G δOR、H:J κOR、K:M NOPR、N:P μOR。三种非目标受体的读数，原文未见高于对照细胞的结合。这里关注共用形状假设所容许的数学解释，不能据此声称非目标受体有特异结合。将同条件三列拆开还得到每组三对列间比较。
- [Harvey 等，2026](https://www.nature.com/articles/s41467-026-72093-5)　[原始下载](https://pmc-oa-opendata.s3.amazonaws.com/PMC13315262.1/41467_2026_72093_MOESM10_ESM.xlsx) · [本地原件](source/41467_2026_72093_MOESM10_ESM.xlsx)。Sup Figure 5A 至 5H，其中 e 小写。A 列为横轴，B:C 对 D:E 分别为 MRGPRX2 与空载体。A、B 从行 2 起取 6 行，C、D 从行 3 起取 6 行，e 至 H 从行 2 起取 12 行。D 与 H 属阴性标识。5H 的 D4 是标明异常的带星文本，按既有规则略去这一格，保留同一位置的另一格。每表实际仅各两列。未补齐推测的第三列。加入每组两列拆开后的 16 对列间比较。
- [Schlimgen 等，2024](https://www.nature.com/articles/s41467-024-49000-x)　[原始下载](https://pmc-oa-opendata.s3.amazonaws.com/PMC11139983.1/41467_2024_49000_MOESM11_ESM.xlsx) · [本地原件](source/41467_2024_49000_MOESM11_ESM.xlsx)。Figure1d 行 5 至 12。P0 至 P5 对应 C、F、I、L、O、R 列均值。B 列首个零按零水平处理，负数按十进对数浓度转换。邻近的 SEM 列没有作为新读数。六条功能曲线组成 15 对，与直接结合数据的解释分开。

文件哈希由 [extract.py](extract.py) 和 [read_cftr.py](read_cftr.py) 检验。逐行工作表坐标、净信号处理前的有理数和分组见 [cohort.json](cohort.json) 与 [cohort.py](cohort.py)。每个条目为横轴、行号、原值列表。原工作簿及其内容归相应原作者，外发前需另核授权、署名及引文条件。

## 既有工作与本研究的区别

- [生物测定中曲线平行性检验，2019](https://pubmed.ncbi.nlm.nih.gov/30712462/) 直接检验样品曲线能否看成参考曲线的横移，已有频率学派和贝叶斯路线。此处给定误差带而不设概率分布，容许有界纵向换算，问多个配对是否可以同时满足。
- [Dinse 与 Umbach，2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC3491959/) 研究相对效价函数及响应尺度的区别。此处的半高点是拟合净曲线达到自己净平台一半的位置，不能直接作为实测亲和常数。
- [Jaulin 与 Walter，1993](https://www.sciencedirect.com/science/article/pii/037847549390008I) 已系统研究有界误差下非线性参数集合的区间估计。[Aletti 等的 Emax 研究](https://link.springer.com/article/10.1007/s00362-025-01673-2) 研究极大似然解的存在性。本项主要问题是所有满足逐点允许带的参数组合及其几何约束。
- [有限族 Helly 定理](https://encyclopediaofmath.org/wiki/Helly_theorem) 是经典凸几何结论。此处具体推导的是把固定指数、幅度比和最低横轴重叠约束归为两个公共变量，再给出数据反例、临界指数和最低跨度公式。

检索围绕 Hill、dose response、parallelism、bounded error、set membership、Helly theorem 和 Emax。已有方法足以解释哪些步骤属于经典工具。尚未排除同样的特例或推导以其他术语发表。将其视为可复核候选结果，优先做跨资料验证。
