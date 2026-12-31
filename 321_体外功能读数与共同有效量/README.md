# 体外功能读数与共同有效量

[两页中文简报](output/pdf/nanobody_potency_zh.pdf)　[交互读图](index.html)　[研究结果](研究结果.md)　[推导与对照](证据与计算.md)　[结构和结合的同图核验](ike/README.md)

AI 根据公开材料完成的本地研究记录，未新增实验，未对外发布。专利实施例的公开数表未经过本项目可核验的独立同行评议。没有据此评价临床效果或给出使用建议。

## 如何复核

从解压目录执行，不加 -O。Python 3.12 实测通过，下列三条仅需标准库，无网络请求。

    python -B analyse.py
    python -B check.py
    python -B ike/verify.py

[主计算](analyse.py) 读取 [cap.csv](cap.csv) 和 [dual.csv](dual.csv)，经 [区间计算](bounds.py) 复算 [results.json](results.json) 中的范围和反例。文件中 V、L、E 分别为表 27–29、表 25–26、表 17/18/23。E1 至 E4 采用原表每个时间块自上而下的四行，E0 是唯一初始值。0、1、2 依次表示中心、原上下限加含量和主峰舍入、上下限另加半末位。其余键 us、ep、drop 对应双终点版本检查。same 为全体共用常数，fixed 为每组常数，month 为同月常数，both 为两种倍数的乘积。区间端点若出现下界大于上界，表示交集为空。Dual 部分 ratio 是 H/R，M 用百分数，cap 部分 M 用小数且 PM 代表 P/M。

[独立检查](check.py) 用分数验证顺序阈值和乘数换算，并从另一套不等式重算相容边界。图像核验详见 [ike 说明](ike/README.md)。图像结果与专利分别计算。文件清单 SHA256SUMS.txt 不含自身。所有 --save 选项只在需要重建本地派生数据的单独副本中使用。

## 原件与交叉核对

- [US9884117B2 原件第 89–91 页](https://patentimages.storage.googleapis.com/56/94/90/57de53018a696b/US9884117.pdf#page=89) · [双功能表格](https://patents.google.com/patent/US9884117B2/en) · [WO2011026945A1](https://patents.google.com/patent/WO2011026945A1/en) · [EP2473527B1 第 50 页](https://patentimages.storage.googleapis.com/9d/a8/56/feffcf35c92673/EP2473527B1.pdf#page=50)。同批号 NBJ0607-04，表 21、22 各六个非初始时点。同族版本同一项不一致，主分析用美国原表。没有把同族当作独立观察。
- [US10035862B2 表 17、18](https://patentimages.storage.googleapis.com/26/e8/2a/e1d096c43b5046/US10035862.pdf#page=51) · [表 23 至 29](https://patentimages.storage.googleapis.com/26/e8/2a/e1d096c43b5046/US10035862.pdf#page=53) · [机器可读表格](https://patents.google.com/patent/US10035862B2/en)。表 26 有两处表头显示为 9141 和 8，根据正文随访时间和[同族 US12662550B2 表 26](https://patents.google.com/patent/US12662550B2/en)核为第 9、18 月。表 24 只有横向比较，不纳入纵向表。表 17 和表 23 的第 9 月保留，表 18 对应位置缺失。共有 40 条非初始记录。表 25–26 与表 27–29 的初始读数分别重复，初始列不进入区间模型。
- [2021 年图 2 来源和复读](ike/README.md) 是已见过的两组单域图表。与两件专利的样品、测量和不确定性不同，不能累计为同一效应的重复。

如需重读来源，可将美国专利的两份 Google Patents 英文页面分别保存为 inputs/dual.html（US9884117B2）和 inputs/us.html（US10035862B2），从本目录执行以下第一条。只在复核 2021 年图的原件时需 Pillow 和对应的 PNG，已包含在第十三项离线资料的 inputs 子目录。原件不在本单项包中。

    python -B sources.py inputs
    python -B ike/source.py inputs/figure2.png

[sources.py](sources.py) 比较表格值，不依赖网页其他部分保持不变。页面结构变化时优先回查上面的授权版 PDF。原始 PDF SHA-256 分别如下。

| 版本 | 摘要 |
|---|---|
| US9884117B2 | 86b0780536e972797ff9d9c9da62aca3b89f67c73d37896076eb8a5537294feb |
| EP2473527B1 | 2fb195a6d75f6289b582183b9925c5789e6ace04e71871e969b2c786447322fa |
| US10035862B2 | aa3527ef131774dc266857fe16f3d8baf0d6513129aa84a5c7fd088913c6d7b3 |

[初步计划](plan.md)　[加入双终点的说明](dual_plan.md)　[事后扩展](extra.md)。研究问题在看到部分数据后形成，不算盲法验证。
