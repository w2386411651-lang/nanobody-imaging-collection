# 数据出处、指标和适用范围

2026 年 12 月 30 日。限于匿名论文统计、公开非临床理化测量和缺失敏感性。原始图片、全文、分子信息与样品清单不收入交付包。

## 主数据库

[Valdés-Tresanco 等，Database，2023](https://academic.oup.com/database/article/doi/10.1093/database/baad021/7115729)已报告温度与复性率的正相关，并指出记录有限。原文总体为 564 条，文中报告的总体相关为 0.63 和 0.64。这些并非本次骆驼科子集的计算值。

[作者源码快照](https://github.com/Valdes-Tresanco-MS/NbThermo/blob/f035d6266e247fa2dec8d7fc5135ba9519206604/src/app/dashboard/data/database.json) · [固定版本原文件](https://raw.githubusercontent.com/Valdes-Tresanco-MS/NbThermo/f035d6266e247fa2dec8d7fc5135ba9519206604/src/app/dashboard/data/database.json)

- 本次可核对快照 548 条。只读来源 DOI、物种标签以及 Tm 中的 Circular dichroism、Refolding (%)。按 Camel、Llama、Alpaca 和有 CD 温度筛至 279 条。配对集为 88 条、15 个 DOI。17 篇有缺失，其中 P10 部分有值，其余 16 篇整篇未报。缺失仅指数据库字段为空，未判定作者是否做过这项测量。原文较大的母集和本快照未逐项对齐。
- [按篇统计矩](source/moments.csv)计算前将每项原值乘 100 变为整数。X、Y 是整数和，XX、XY、YY 是平方和、交叉乘积和及另一列平方和。用 n 和缩放因子分别还原。按配对数降序、缺项数降序、规范 DOI 排序给来源编码 P01 至 P31。[未报部分的温度统计](source/missing.csv)和[配对部分的均值](means.csv)单列。主集恢复率有 76 项为整数表示，12 项保留一位小数。数字外观不能确定显示规则。
- 书目沿用此前交叉核查的 [OpenAlex](https://openalex.org/)、[Europe PMC](https://europepmc.org/) 和 [Crossref](https://www.crossref.org/) 记录。对 15 篇的 105 对，分别以作者编号交集、标准化姓氏加名字首字母交集计数。[匿名重合数](source/overlap.csv)按至少一位相同作者连接，形成 13、1、1 三组。主判定使用作者编号，两种口径和“至少两位”得到相同的三个连通分量。作者同名、标识拆分与历史书目变化都可能影响这一分组。共享作者不证明同一实验，也没有测得独立实验室效应。

## 回到原表

1. **D，P27**　[Dumoulin 等，2002，表 5，第 11 页](https://orbi.uliege.be/bitstream/2268/22269/1/Dumoulin_2002.pdf#page=11)报告六行表观熔解温度和光谱信号恢复百分数。数据库该篇六项恢复率均空。本次按原文同一行取两列。温度的多重集合与库中相同，已有复核发现按名字对应时有四项不一致，因此不用数据库顺序与原表逐格拼接。用原文六对整体替换。此篇和 P02 有两位作者重合。既有资料已见，非盲测。
2. **P02 补查**　[Vincke 等，2009，表 2B、3B，第 5 页](https://bib-pubdb1.desy.de/record/92374/files/J.%20Biol.%20Chem.-2009-Vincke-3273-84.pdf#page=5)。只取表观温度和热可逆性，不取活性列。表 2B 的 10 行中一行温度未测，余 9 对全部见于库内。表 3B 有 7 对，其中 1 对与前表重复出现。两表按数对去重共 15 对，库内 13 对是其子集。相差的是表 3B 第 1 行及第 7 行。口径可能有纳入标准差别，不判定错误。补齐到 15 对和连重复一起取 16 对仅作敏感性分析。
3. **P**　[Pejenaute 等，2025，表 1](https://academic.oup.com/peds/article/doi/10.1093/protein/gzaf010/8262225#TB1) · [XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC12510460.1/PMC12510460.1.xml)。8 行中有 1 行两项均无读数。其余 7 行取温度和热可逆性中心，末行有恢复率中心、无可用误差。按资料所列 CD 信号比较。组内存在相关，第四组仅一项。没有发现和 15 篇重合的作者，先前已查阅本表，不能作为前瞻独立验证。
4. **L**　[Liu 等，2017，表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC5772350/) · [XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC5772350.1/PMC5772350.1.xml)。新检索补充三行。恢复率以冷却与加热过程 CD 信号变化量之比报告，三行是同一个对象的不同形式，包括融合形式。按姓名口径与较大的 13 篇连通组有作者重合，单列探索性读数。后两篇合计列于[外部统计矩](source/external.csv)。
5. [Kunz 等，2018，图 2](https://www.nature.com/articles/s41598-018-26338-z#Fig2)中的 68 项荧光读数不能直接当冷却 CD 恢复百分数，该文另述两例 CD 幅度，不足三条。另一篇[热力学研究](https://doi.org/10.1002/1873-3468.15064)用量热复扫，不合并。检索还覆盖论文中的引用线索和热可逆性、CD、结构恢复等术语。这是定向检索，未声称穷尽所有文献。

各文归一化、测量误差、温度定义及重复依赖没有完全统一。每篇均值反映论文报告的对象集合。组内同名、重复测量或复用的样品可能存在。所有外部比较都是回顾性压力测试。均值误差不是恢复率测量误差，也不能用于推断临床或功能恢复。

## 文件校验

本次核查使用的本地快照 SHA-256 如下。源码文件须保留原换行。网页动态书目更新不保证重现同一字节。

    database.json       034ca70c553680690310b03fafc891dea3ed547483f200460a443d264bafdae8
    Dumoulin.pdf        c915b739485c50f516d67176cfb43d9f55a16f2468eaaaa4f08526db67666ad0
    PMC12510460.1.xml   4674c83c721ab4d33965f61b07682f5b00b0351d3ef0fa775fbe038ce150c71f
    PMC5772350.1.xml    dba199beb5bfd134db7ccedc15496bed00f450e39c7da6def239b1076e293dac
    oa.json             9e2d8573ae352799f79efd13f63f5dab0c4022990209c0dff7bd563bdb4383ed
    epm.json            e39427bc7b317f90cc7a537244d64da92dae23da3deb291d7ad90f2355e96593
    xref.json           380eceb32ad3c57c59b7742362aa21ecb495602b6aa09d0521e9b01e28980d05
