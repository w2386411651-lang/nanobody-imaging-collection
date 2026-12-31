# 纳米抗体评测 • 第 45 项本地核验包

先看[简报](output/pdf/nanobody_order_zh.pdf)、[离线查询](index.html)或[研究报告](研究结果.md)。[统计定义与证明](proof.md)、[档案来源](sources.md)与[计划及后续选择](plan.md)分别说明计算、输入和解释范围。

## 从现成包核验

全部解压，在本目录运行。Python 3.12 标准库即可，无须联网。断言应开启。程序默认复核已有输出，不会覆盖数据。

```text
python -B verify.py
python -B verify_counts.py
```

前者检查摘要、主样本和逐篇得分、端点实例、144 份反向名单并独立复核首次同时反向的删除数。后者独立核验三份符号计数表共 34 行。要复现原算法并逐字节核对全部结果表，可在同一目录分别运行以下命令。

```text
python -B compare.py
python -B exact.py
python -B joint.py
python -B retain.py
python -B witness.py
```

若自己改动输入，原始摘要和核验断言会失效。请保留原件。只有给生成程序附加 `--generate` 才会写入结果。本包按归档数据和行号专门编写，不适用于直接替换为任意无关表格。

## 从哪里开始复算

[稠密名次](source/ranks.csv)内的 y 为实测名次，position 为原比较列，keyed 为按导出表标识取回的名次，bayes 为预测均值的名次。数字越大，原值越大。每列各自排名，可比较两行的高低，不可直接相减计算温度误差。另列的[总体 MAE](source/mae.csv)从原始数值提取，不能仅凭名次复算。

可选地，若已有[三份原始 CSV](sources.md)及第 44 项的 map.csv，可运行 `python -B extract.py 原始CSV目录 第44项目录` 复核哈希与名次提取。原文件不包含在包内。行对应沿用[首次核表保留的行号](source/ordinals.csv)，每一行号码都以比较表数据行从 1 开始，非 Excel 物理行号。严格组使用重建标记、名称标记、输入一致标记全为 1 的行。

## 如何读结果

- [汇总](summary.csv)中的 same_same 表示明确同 DOI 且同方法，doi 仅要求同 DOI，label 还允许非 DOI 的相同来源标签但须同方法。shared、unlisted 是与 640 行参考表共有或未列 DOI 的同论文同方法对。papers 为先在论文内汇总，pairs 为直接按对。
- [逐层表](strata.csv)中第一个词表示明确同论文、不同论文或有缺失 DOI，第二个词是方法相同或不同。all、bothdoi、doi、label 另为包含关系的合计，不可重复相加。[逐对表](comparisons.csv)和[逐篇表](papers.csv)的 pos2、key2、bay2 均采用双倍得分。robust.csv 的 flip_ref 是双侧符号翻转参考分数。
- [符号表](signs.csv)的两个方向依次为原位置列减对照、按标识列减对照。[全部组](joint.csv)和[严格组](strict_joint.csv)的联合表均使用按标识列减对照，顺序为论文等权、按对等权。neg、tie、pos 依次为负、零、正。
- minimax、frontier 和 mixture 系列表，无前缀为全部 83 行，strict 为严格 64 行，retain64 与 retain83 要求起初参与的论文各留一对。dropped 为原表行号。exact 与分数列为比例，pp 为百分点。权重区间内部可用，端点 0 和 1 是否可用看 zero_ok 与 one_ok，空区间以空白标记。
- [反例库](reversals.csv)为严格名单删除恰好 7 行且两种差值均为负的全部名单。case 仅为回查编号。[出现次数](omission.csv)不可作为选择性剔除数据的标准。

本地研究资料两种独立实现对同一输入的核验不等于第三方复现。没有认定原作者使用了特定步骤，没有提供临床建议，未投稿或公开发布。
