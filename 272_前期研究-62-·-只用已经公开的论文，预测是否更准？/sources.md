# 原始数据与边界

第 62 项　·　按公开时间检验论文间预测　·　2026 年 12 月 31 日

## 主资料的两个版本

[NbThermo 原文](https://academic.oup.com/database/article/doi/10.1093/database/baad021/7115729)已报告热稳定性与复性率的正相关。原文涵盖 564 条。另取作者公开代码的两个固定版本核对。

|来源|可核记录|非空 DOI 字段的不同取值数|入选的 CD 温度|有配对的恢复率|
|---|---:|---:|---:|---:|
|[原始数据文件](https://raw.githubusercontent.com/Valdes-Tresanco-MS/NbThermo/f035d6266e247fa2dec8d7fc5135ba9519206604/src/app/dashboard/data/database.json)|548|62|279|88|
|[更新后的网页静态数据](https://raw.githubusercontent.com/Valdes-Tresanco-MS/NbThermo/d21fd99eb23e31c23ee8f9b911a81ad3c5ec525a/main.6bbd12e93ce9efcce685.js)|552|62|279|88|

更新文件仅提取其中的 JSON 字面量核对，未执行网页代码。[比较程序](versions.py)按 Camel、Llama、Alpaca 且有圆二色谱熔解温度筛选。在这 31 篇中逐篇比较已有配对数、缺项数、两组各自的温度合计及已有恢复率合计。全部相同。未逐一解释为何这两个版本与论文总数不同。62 指非空字段去重，若把空值也作为不同字段值会得到 63。未以字段数代替论文总数。

[论文统计](source/articles.csv)与前两个专题相同，按配对数降序、缺失数降序、规范 DOI 字典序生成编号。P01 至 P15 是有配对的全部 15 篇。n 为两列都有数值的行数，X100 和 Y100 是这两列各自合计乘 100。原文补查 P27、L、P、W 单列。每篇只使用均值，没有对子项目、样品或候选物作预测。未取得原始测量误差或批次对应的全部资料。

## 发表时间和作者重合

15 篇主集的时间均为 [Europe PMC](https://europepmc.org/RestfulWebService) 的 firstPublicationDate，已核实与 electronicPublicationDate 一致。另用 firstIndexDate、firstPublicationDate 年份及 pubYear。最后一项按题录年份处理，无法保证每篇都有纸质版本。按年份切分时不使用同年其他论文。主集一篇首次公开为 2017-02-02，索引在 2019-09-25，说明索引时间不能直接替代发表时间。

[作者交叉核对](source/cross.csv)中含 105 对主集来源及 W 对 15 篇的 15 对。按 [OpenAlex](https://openalex.org/) 作者 ID 交集和 Europe PMC 的姓氏加名首字母两种口径分别计算。后者去掉非字母并规范化音标、大小写。两种编号方式可能有合并或拆分错误。没有共同署名也不能保证独立团队、样品或实验批次。这里排除的是直接重合，不沿合作网络递推。W 的两种交集在 15 次比较中均为空。

[书目复核](metadata.py)所用的本地 Europe PMC 与 OpenAlex 快照分别为 epm.json 和 oa.json，路径为同一项目的 nanobody_reversibility_replication_20261227/inputs。两者校验值在脚本中。题录可能更新，复算包只携带必要的匿名日期与重合数。

## 直接查证的资料

- **W**　[Wang 等，2024，图 2B 及正文](https://www.frontiersin.org/journals/bioengineering-and-biotechnology/articles/10.3389/fbioe.2024.1440150/full#F2) · [原图](https://pmc-oa-opendata.s3.amazonaws.com/PMC11300276.1/fbioe-12-1440150-g002.jpg) · [正文 XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC11300276.1/PMC11300276.1.xml)。正文直接报告的一组两项数字纳入主对照。另一组只借助文中温差和“12.4%”的两种解释估算，单列敏感性检查，不从图上量像素。该论文在早期项目中曾用于存放数据，未参与第 60、61 项的温度预测训练或比较。本次是对另一终点的回顾性复核。不能视为新实验。
- **P**　[Pejenaute 等，表 1](https://academic.oup.com/peds/article/doi/10.1093/protein/gzaf010/8262225#TB1)。八行中七行两列均有数字，采用中心值。题录 firstPublicationDate 作 2025-01-01，期刊页面明确写 2025-09-23，采用期刊日，两者相对于其他论文的顺序一致。第 60 项已报告过固定训练集的结果。
- **L**　[Liu 等，2017-12-28，表 1](https://doi.org/10.1016/j.heliyon.2017.e00478)。三种形式来自同一对象。按一篇计入增补检验，未计入 15 篇时间主集。未在本地书目文件中冻结索引日，索引对照只用主集。
- **P27**　[Dumoulin 等，2002，表 5，第 11 页](https://orbi.uliege.be/bitstream/2268/22269/1/Dumoulin_2002.pdf#page=11)。源库缺该篇恢复率。按原文六行整篇汇总，温度之和 406 °C、恢复率之和 388。按名称核对有四项温度差异，原表温度合计不变。P27 和 L 用固定 15 篇作比较时都存在较晚文献，表中标明时间倒置。
- **P15**　[White 等，2019，图 1 及结果](https://link.springer.com/article/10.1186/s13104-019-4197-0#Fig1) · [XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC6425610.1/PMC6425610.1.xml)。CD 恢复为 85% 至 90%，数据库为 85%。另报的 82% 属另一测法，不混用。85% 至 90% 按连续范围处理，未按置信区间解释。
- **P02**　[Vincke 等，2009，表 2B 和 3B，第 5 页](https://bib-pubdb1.desy.de/record/92374/files/J.%20Biol.%20Chem.-2009-Vincke-3273-84.pdf#page=5)。数据库有 13 对，按原表去重有 15 对，不去重有 16 对。替代统计的温度和恢复率合计依次为 1,158.70 与 985.10、1,238.40 与 1,078.40。只比较汇总口径，不判定数据库错误。
- **P10**　库内已有两项合计温度 145 °C、恢复率之和 70。另五个温度之和 302 °C。新增的恢复率均值 u 始终为假设，未知原因也可能是相关测量不适用。不能当作原文实测。

## 新资料检索范围

定向检索 CD 熔解、热后结构恢复比例及其可逆性等词。Europe PMC 的下列组合返回 39 条题录。只核对普通参照资料和汇总字段，未把题录命中数当作可用论文数。另追查了此前的书目、引用和期刊图表。W 来自此前的书目线索。方法无法保证覆盖全部同义词、付费全文或学位论文。

    (TITLE_ABS:nanobodi* OR TITLE_ABS:nanobody OR TITLE_ABS:VHH OR TITLE_ABS:"single domain antibody" OR TITLE_ABS:sdAb) AND "circular dichroism" AND (refold* OR reversib*) AND ("melting temperature" OR "thermal unfolding" OR "thermal denaturation" OR "thermal stability" OR "thermal reversibility") NOT (TITLE_ABS:toxin* OR TITLE_ABS:virus OR TITLE_ABS:bacteri* OR TITLE_ABS:viral OR TITLE_ABS:pathogen* OR TITLE_ABS:infect* OR TITLE_ABS:vaccin* OR TITLE_ABS:serotype OR TITLE_ABS:covid* OR TITLE_ABS:neutraliz* OR TITLE_ABS:venom OR TITLE_ABS:immunization OR TITLE_ABS:virulence OR TITLE_ABS:lethal OR TITLE_ABS:malaria)

初筛中另查阅 [蛋白结构论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11057775/)、[体外表征论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11393108/)、[影像相关论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC8561907/)及[综述](https://pmc.ncbi.nlm.nih.gov/articles/PMC10661080/)的可读部分。没有确认新的同口径数字，不能据此认定原文从未做过测量。还有全文接口不可读的记录。其他测法、定性叙述和未标数值的曲线没有直接并入。检索非系统综述。

## 文件指纹

    database.json      034ca70c553680690310b03fafc891dea3ed547483f200460a443d264bafdae8
    published.txt      e05384a48ed64a2d08f8a4b03b23660f291b64105b8d81c7b3367c687f77df56
    PMC11300276.xml    9aab05a840a076d2c58f45a2fac1440413757160bc90cd90339eddf22ffccf9e
    W 图 2             965d29b4adccef8709b086359636acb3067b9bfab8626568499cb98daca9bd4e
    PMC6425610.xml     e3102de730ce98bd866acd3b57ee87c899b48b3d31b5e24ad1fc49cb68bfaa97
