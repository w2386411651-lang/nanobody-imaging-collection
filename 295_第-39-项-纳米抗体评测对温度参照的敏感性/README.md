# 第 39 项　纳米抗体评测对温度参照的敏感性

[中文简报](output/pdf/nanobody_scoring_zh.pdf)　[交互图](index.html)　[完整研究报告](研究结果.md)　[数学核验](proof.md)　[资料与来源](sources.md)

2026 年 12 月 29 日。本地审阅，合辑内目录为 39_scoring。优先看交互图第二页。每个组合以同一套参考温度比较两个模型。两个来源可能采用不同测量条件。这里只核查已有评测，不能据此认定另一种读数更接近真实物性。

## 单独核验方向

在解压副本目录使用正常启用断言的 Python 3.12 运行以下命令。只用标准库，约几十秒，取决于电脑。

~~~text
python -B independent.py
~~~

程序从去标识的数值资料独立计算，不读主算法模块，不需要网络或原文。验证 47 与 53 行两种范围下全部模型对、两个指标，共 6,160 个方向分类。再运行 robust.py 和 budget.py，可重新生成各项整数界和最低替换数。预算下限由原算法产生，单独核验器验证方向，未用第二套算法重算每一个预算下限。

## 完整重算

用 NumPy 2.5.4、SciPy 1.18.1，依次运行下列步骤。相关表格会重写，请在独立副本操作。

~~~text
python -B audit.py
python -B supplement.py
python -B robust.py
python -B budget.py
python -B independent.py
python -B direct.py
python -B summary.py
~~~

离线网页内嵌核验过的快照，不随重新生成的表自动变化。SHA256SUMS.txt 为本包文件摘要。source/numbers.json.gz 内为去标识的原评测数值，按 102 个列组、3 个重复、640 条记录组织。F 为测试折号，Y 为原温度，ix 为可替换行下标，T 为对应档案的另一份数值，ref 为已存汇总。前 47 行候选为主分析，最后 6 行为补充。第一位从 0 计，整数选择码从最低位开始。未包含序列、模型权重、分子生成或训练工具。

## 从源文件提取

如需核查提取，在空副本准备独立输入目录，按 [来源清单](source/manifest.json) 的键名放置原始 CSV 和第 38 项 source 目录的 other.json、raw.json。清单内 .py.txt 仅作来源定位，不参与运行。前缀 pred_ 用于区分同名的预测与分数表。运行 python -B extract.py 输入目录。再将[公开补充文档](https://pmc-oa-opendata.s3.amazonaws.com/PMC11730357.1/KMAB_A_2442750_SM6728.docx)作为 supp_extract.py 的唯一参数提取两张数值表。所有代码读取固定 SHA-256。若 gzip 的平台头或数值环境不同导致压缩字节不一致，应先比对解压后的内容，使用本包内已核对文件复核，不应仅替换预期摘要。

## 结果文件

- 分差界限.csv 以中文给出全部比较。表中甲减乙，Spearman 为正表示甲更高，MAE 为负表示甲误差更低。极值外界供阅读。严格检验以 limits47.csv 和 limits53.csv 中的整数、统一分母与误差界为准。cost47.csv 和 cost53.csv 为能反转的比较及最少行数。examples.csv 为逐例直接核查。只需翻一行的情形另外逐行穷举核查。
- standings.csv 记录各口径的均值、总体标准差及逐组量。fold 是九组等权，pool 是每次合并后评分，only47 和 only53 是相应子集。effects.csv、representatives.csv、flips.csv、omit.csv 分别给出汇总、每种表示的首位、整批换表反转和逐一替换或保留。flips 为便于统一方向，把 MAE 的正号定义为甲更好，其他分差表直接给甲减乙。
- reproduction.csv 中的 calculated 按不同档案的实际汇总方式算得，含末次 MAE 的特例。supp3.csv、supp4.csv、supp_order.csv 为补表核对。spread.csv 是方差分解。ensembles.csv 为三种系列在统一九组、统一整表与原档案的比较。各表默认用未舍入分数，标出 archive 或 3g 的列等沿用原表精度。
