# 第 40 项的数据来源与相近工作

[结论](研究结果.md)　[数学说明](proof.md)　[复算步骤](README.md)

## 原论文与记录

- [Ramon 等发表于 mAbs 的 NanoMelt 论文](https://doi.org/10.1080/19420862.2024.2442750)及[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11730357/)。原文以外层测试组评价个体模型，重复三次。主比较采用表 1 的 Spearman 口径。[补充材料](https://pmc-oa-opendata.s3.amazonaws.com/PMC11730357.1/KMAB_A_2442750_SM6728.docx)中 S3 为 56 种组合，S4 为堆叠，分别取第三和第四张表。只提取这两张数值表。原文的四输入集成是独立的比较对象，不将基础模型第一名等同于成品 NanoMelt。
- [NanoMelt 作者归档的固定版本](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/tree/dc6a141f767aa1d913eb439b49f4df3563feca25/notebooks/data)。[预测表](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/tree/dc6a141f767aa1d913eb439b49f4df3563feca25/notebooks/data/predictions_exp_blosum_640_mae_no_mean)与[分数表](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/tree/dc6a141f767aa1d913eb439b49f4df3563feca25/notebooks/data/performances_exp_blosum_640_mae_no_mean)均固定在该版本。逐文件链接和 SHA-256 在[来源清单](source/manifest.json)。
- [分组代码](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/nanomelt/model/modules/strat_nest.py)的类别按首次出现次序编码，各类内重设打乱状态。三个种子 0、42、100 取自[归档设置](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/nanomelt/model/indiv_reg_train.py)。[指标计算](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/nanomelt/model/modules/utils.py)先保留三位有效数字。
- [Kunz 等 2018](https://doi.org/10.1038/s41598-018-26338-z)与[NbThermo](https://doi.org/10.1093/database/baad021)是第 38 项的文献背景。[NbThermo 开发者快照](https://github.com/Valdes-Tresanco-MS/NbThermo/blob/f035d6266e247fa2dec8d7fc5135ba9519206604/src/app/dashboard/data/database.json)中相关 67 个编号的资料和温度字段与 NanoMelt 内嵌版一致。来源重合不证明测次、读出和实验条件逐行相同。没有将另一档案称为纠错版。

## 与相近研究的关系

[Oyarhoseini、Lin 与 Karimi 的预印本](https://arxiv.org/abs/2605.15761)讨论在 Bradley–Terry 排行榜中增删或翻转偏好记录，观察前列成员与 Kendall 相关的变化，采用影响近似。[Fernández-Barrios 等的预印本](https://arxiv.org/abs/2611.01712)对两个固定模型共用待补标签的 F1 排序推导精确界。测试标签影响模型相对表现也是已有问题，可参见 [Northcutt 等，NeurIPS 2021](https://datasets-benchmarks-proceedings.neurips.cc/paper_files/paper/2021/hash/f2217062e9a397a1dca429e7d70bc6ca-Abstract-round1.html)。

本项的具体增加是把近似误差控制、九组固定评测、所有模型间共用温度、逐个替换上限和共同可达的严格逆序对数结合到一个可复核的纳米抗体档案实例中。名单检查另要求对两种指标都成立。已有相关性指标、消元、分支定界和集合判定，未宣称这些方法或整个问题首次提出。上述相近工作并未用来证明本档案的具体数字。

## 归档和解释

本包中 [numbers.json.gz](source/numbers.json.gz) 和 [manifest.json](source/manifest.json) 沿用第 39 项的匿名数值与源文件定位表。原始温度映射及预测提取见合辑第 38、39 项。候选行索引、两个来源的读数、三次分组、预测列和列名包含在数值包内。该包还保留了前项使用的集成预测，本项只读取前 56 列。原始输入文件的授权条款各自适用。资料只作本地核查，没有对外发布。

本项为 分析设计、程序、计算、初稿及内部复核用户提出研究目标和交付方式。这里没有代替真人承诺署名、独立核验或研究责任。
