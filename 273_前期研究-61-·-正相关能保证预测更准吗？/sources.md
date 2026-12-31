# 缺失清单与原始资料

2026 年 12 月 31 日　·　第 61 项　·　公开文献复核

## 读数如何进入分析

[NbThermo 论文](https://academic.oup.com/database/article/doi/10.1093/database/baad021/7115729)报告了正相关。原文涵盖 564 条。[固定版本](https://github.com/Valdes-Tresanco-MS/NbThermo/blob/f035d6266e247fa2dec8d7fc5135ba9519206604/src/app/dashboard/data/database.json)可核 548 条，两个总体未逐条对齐。本研究仅取有圆二色谱（CD）熔解温度、物种标签为 Camel、Llama、Alpaca 的 279 条。以 DOI 合并为 31 篇。数据库 Refolding (%) 字段已有 88 项。它被用作结构信号恢复率的代理，跨文献的分母、读数定义及可比性没有全部建立。

[匿名统计](source/inputs.csv)的 seen 和 missing 为该论文中有、无恢复率的条数。observed_T100 与 missing_T100 是两组各自的温度合计乘 100，observed_Y100 是已知恢复率之和乘 100。supplement_Y100 只在 P27 录原表合计，不与已知项重计。按有配对行数降序、无配对行数降序、规范 DOI 字典序生成 P01 至 P31。数据库来源标识与合计已用 [独立检查](check_source.py)核对。原表补充另查原文。

使用上一个专题的 moments.csv 和 missing.csv 生成上述合计，再从快照独立核对。两份前期输入文件 SHA-256 依次为 `f49e105dc75fa563e48ce8d267c8d4ac33069ee70aa4d65bdf7820124eacfa9b` 和 `0c06274dd15313dfbc41c985f6b00b33869a96122c514da51f3e0fbec809d7fe`。数据库 JSON SHA-256 为 `034ca70c553680690310b03fafc891dea3ed547483f200460a443d264bafdae8`。

## 逐篇核查

下列七篇涵盖 78 个空白。范围限于报告形式、字段归属和汇总数。查证条件为同批、相同口径的冷却后 CD 信号恢复百分数。没有从图片读数，没有把定性结果改写成 0% 或 100%，没有因未找到数字认定作者未测。正文和补件的查阅范围各自列出。

|来源与缺项数|核对到的资料|如何使用|
|---|---|---|
|P16 · 27|[正文表 1 至 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC3283254/#T1)、[图 6](https://pmc.ncbi.nlm.nih.gov/articles/PMC3283254/#F6)及[补图 S1](https://ars.els-cdn.com/content/image/1-s2.0-S0021925820532912-mmc1.pdf)有温度或展开分数。|未见目标百分数。保留未知。|
|P18 · 22|[出版方摘要和附录目录](https://faseb.onlinelibrary.wiley.com/doi/full/10.1096/fj.201903231R)可核。补件名 fsb220544-sup-0001-Supinfo.pdf。|正文和补件内容未获得足够证据。不能排除有报告。|
|P20 · 18|[原文表 1a 至 1c 和图 3](https://doi.org/10.1016/j.jmb.2008.01.022)及[附件图 A 至 H 图注和表](https://ars.els-cdn.com/content/image/1-s2.0-S0022283608000405-mmc1.doc)。附件嵌图只核图注。|所述完全可逆涉及化学展开。未见同口径热后 CD 恢复百分数。|
|P27 · 6|[Dumoulin 等，2002 年，表 5，PDF 第 11 页](https://orbi.uliege.be/bitstream/2268/22269/1/Dumoulin_2002.pdf#page=11)同时有两列。|按原文整篇纳入六个数。数据库原有六个温度之和与原表同为 406 °C。恢复百分数合计 388，均值 64.6667%。|
|P28 · 3|[原文第 1102 页表 1](https://jnm.snmjournals.org/content/jnumed/51/7/1099.full.pdf#page=4)及[三页补图的文字层](https://jnm.snmjournals.org/highwire/filestream/94172/field_highwire_adjunct_files/0/69823_Supplemental_figures.pdf)。|表中为其他指标和温度。未见目标百分数。|
|P29 · 1|[论文标识](https://doi.org/10.1016/j.jim.2011.06.017)和[可见的正文转录](https://www.academia.edu/6504372/Isolation_of_functional_single_domain_antibody_by_whole_cell_immunization_Implications_for_cancer_treatment)第 74 至 75 页图 2b、c，有光谱与熔解曲线。|未见目标百分数。没有独立核实出版商附件。|
|P30 · 1|[正文图 2C、D 和表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC8523659/#Fig2)及[七页附件文字层和表 S1、S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC8523659.1/41598_2021_98977_MOESM1_ESM.pdf)。|有定性说明。正文量热温度 64.8 °C 与数据库 CD 类的 65 °C 接近，无法证明一定误录。另做去掉该篇的检验。|

此前已核的 P27 温度在按名称对照时六行中有四行不符，温度的全体取值与合计仍相同。整篇均值不依赖行序。只采用名称及温度都一致的两行时，恢复率之和 170，另四行仍为未知。这里两种口径都没有改写数据库。原文其他读数、其他批次与其他方法不直接合并。

依预定范围另外十篇只保留匿名汇总。P10、P17、P19、P21、P22、P23、P24、P25、P26、P31 分别缺 5、23、18、18、12、12、9、8、7、1 项，共 113 项。前述七篇和这十篇合计 191。七篇中，沿用已知六项，可见部分未找到可采数字的五篇共 50 项，资料不足的 P18 有 22 项。本轮未核原文的 113 项也保留未知。由此得到 185 项假设空间，不能把它们称为已测未发表的数据。

## 记录说明

早期计划按工作顺序提到第 11 项。为便于检索，现有总导览把这份原表核查列在第 10 项的“原表复核”下。应以研究目录 nanobody_cd_sources_20261227 为准。本次结果沿用同批数据和较早的六项复核，只是扩大来源查证和统计求界的范围。
