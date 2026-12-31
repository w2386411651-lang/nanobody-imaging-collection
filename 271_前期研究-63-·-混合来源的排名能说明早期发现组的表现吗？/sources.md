# 来源与证据边界

第 63 项　·　2026 年 12 月 31 日整理（北京时间）

## 外部资料

|来源|可核实的内容|本次使用方式|
|---|---|---|
|[GDPa5 数据卡](https://huggingface.co/datasets/ginkgo-datapoints/GDPa5)的 Data processing 与 Antibodies 两节|160 项 VHH-Fc 中发现库 124 项、临床阶段来源 36 项。in_model_cohort 标记 100 项符合建模条件。卡片列出主表 GDPa5_20261102.csv。|将四个计数记入[汇总输入](source/counts.csv)。100 作为条件分析情景。|
|[Ginkgo Datapoints 作者团队说明](https://datapoints.ginkgo.bio/updates/vhh-fc-developability-gdpa5)，2026-08-21|给出三项跨形式预测结果，HAC 0.82、HIC 0.63、AC-SINS 0.62。|记录为 82、63、62，表示相关系数乘 100 的显示值。|
|Moller 等，[Predicting VHH-Fc Developability from Large-Scale IgG Data](https://www.biorxiv.org/content/10.64898/2026.08.18.745296v1)，[版本记录](https://api.biorxiv.org/details/biorxiv/10.64898/2026.08.18.745296/na/json)，[Europe PMC](https://europepmc.org/article/PPR/PPR1302879)|公开摘要标为 Spearman，三个值与作者说明一致。记录为预印本。|只引用可核查摘要及版本信息。本次未取得可逐页核查的原文 PDF 和完整评测附表。|

数据卡要求登录并同意共享账户信息才能访问文件。本次没有代为同意、登录或下载受限数据。数据卡列出模型汇总和来源字段。无法据此确认预印本评估使用了数据卡当前版本、每项指标的确切分母、来源组成、分数合并方式、质量过滤后的有效行、实际并列数或缺失机制。作者称有全体的测量数据，不等于 160 项都有可直接比较的预测配对。使用摘要作假设检验的输入，只能回答信息是否足够。

## 方法来源

[Sack 与 Úlfarsson 的置换研究](https://staff.ru.is/henningu/papers/refinvs/refinvs.pdf)第 2 节讨论了非逆序对距离之和与置换内积的关系。[Spearman 相关及中秩定义](https://support.sas.com/publishing/bbu/companion_site/update/57255.pdf)第 7.1.2 节说明对秩求 Pearson 相关及并列时使用平均名次。本文给出完整推导以便逐项核验。[中秩删点证明、并列上限和跨组同序对数界](methods.md)为本轮分析推导，不主张已有文献从未出现相同或更强结果。

## 文献均值复算

[NbThermo 论文](https://academic.oup.com/database/article/doi/10.1093/database/baad021/7115729)已讨论温度与复性率的相关性。这里继承第 62 项的[15 篇论文合计](source/articles.csv)，仅用编号、配对数和两列合计。原始公开数据见[固定版本](https://raw.githubusercontent.com/Valdes-Tresanco-MS/NbThermo/f035d6266e247fa2dec8d7fc5135ba9519206604/src/app/dashboard/data/database.json)。第 62 项曾对比另一个[网页版本](https://raw.githubusercontent.com/Valdes-Tresanco-MS/NbThermo/d21fd99eb23e31c23ee8f9b911a81ad3c5ec525a/main.6bbd12e93ce9efcce685.js)，所用合计相同。

沿用骆驼、羊驼和美洲驼来源、有圆二色谱熔解温度与恢复率配对的行，按已规范的论文来源汇总。X100、Y100 为配对行的温度和恢复率分别合计后乘 100，均值各除以 100n。P01 至 P15 是按配对数等排序的匿名编号。日期字段为上期附留的公开日期、索引日期与题录年份，均未参与本期分析。文献总数固定且存在选择与缺失，所有枚举比例均按组合计数。不能将组合视为独立新实验或将其频数解释为新队列成功率。

[分析计划](plan.md)先于本次数值分析保存，已有代数思路和先前的文献结果。看到初算后另记[扩展问题](extension.md)，包括更强并列结论和跨组同序对界。两项均属探索性方法研究。
