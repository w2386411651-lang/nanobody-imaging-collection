# 资料与相关研究

[研究报告](研究结果.md)　[核验说明](README.md)　[计划与变更](plan.md)

## 外部档案和已发表的比较

[Ramon 等的 NanoMelt](https://doi.org/10.1080/19420862.2024.2442750)提供公开外部测试资料。[图 6c 图注](https://api.repository.cam.ac.uk/server/api/core/bitstreams/452cdbad-c18d-48ce-b2fe-db7326602884/content#page=8)说明 80 条追加资料与另一图中的 3 条合为 83 条。[外部资料段落](https://api.repository.cam.ac.uk/server/api/core/bitstreams/452cdbad-c18d-48ce-b2fe-db7326602884/content#page=13)给出收集路径。收集途径与原始测量论文的 DOI 并非同一概念。使用[外部表 Source](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/datasets/NanoMelt_83_external_dataset.csv)，不用作图分组。将 DOI 去掉链接前缀并转成小写，未把不同 DOI 合并。主结果中的“论文”指原表明确列出的 DOI 来源，可能包括预印本。

[Shishir 等，2026，第 4.2 节和表 5](https://www.frontiersin.org/journals/bioinformatics/articles/10.3389/fbinf.2026.1832968/full)比较 NbBayesLM 与 NanoMelt 的总体误差和相关指标。文中外部样本量写为 77，公开归档有 83 行。前期复核用归档的两列预测、实测值、常规等权统计定义与印刷精度，得到重现表中十个数字及相关性 p 值的 76 行唯一相容集合。该结论是本次采用的历史输入，本包不重复原先的行集合反推。此次没有得到原始计分清单的独立确认，不能据此推断作者实际计算步骤或作责任判断。

同文描述以 640 行资料为起点，最终数据中含 630 条有标签记录。缺少完整逐行训练清单。与[内部 640 行参考档案](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/notebooks/data/dataset_640.csv)的 DOI 重合只描述可见的书目证据。第 44 项整理的 60 个明确 DOI 见[目录](source/reference.csv)，未把不明来源指定给任意论文。

## 固定归档

三份文件均取自[同一公开提交](https://github.com/FairuzShadmaniShishir/NbBayesLM/tree/23486688eb93b87f100cf2933b8d0c4b688f07f2/data)，哈希写在[提取核验](extract.py)中。原文及源数据均属原作者。本包不含原始分子输入、样本名称、逐行温度或逐行预测数值。

| 文件 | 本地核验用名 | 使用的统计字段 |
|---|---|---|
| [NanoMelt_Results_83.csv](https://github.com/FairuzShadmaniShishir/NbBayesLM/blob/23486688eb93b87f100cf2933b8d0c4b688f07f2/data/NanoMelt_Results_83.csv) | third_comparison.csv | 位置列、实测、方法、来源 |
| [Nanomelt_83_results.csv](https://github.com/FairuzShadmaniShishir/NbBayesLM/blob/23486688eb93b87f100cf2933b8d0c4b688f07f2/data/Nanomelt_83_results.csv) | third_export.csv | 按既定标识对应取值 |
| [bayesian_test_results.csv](https://github.com/FairuzShadmaniShishir/NbBayesLM/blob/23486688eb93b87f100cf2933b8d0c4b688f07f2/data/bayesian_test_results.csv) | third_bayesian.csv | 预测均值、实测、方法、来源 |

沿用最初核表时固化的[行序和筛选标记](source/ordinals.csv)。第 1 至 41 行的导出位置不变，第 42 至 82 行的导出位置为原行号加一，第 83 行对应导出位置 42。第 45 行曾使用名称缩写。第 70 到 80 行输入文本不完全一致。严格样本去掉上述 12 行。字段严格一致只能降低对应歧义，不能确认测量条件、实验独立性或所有记录的身份。本文所用“按标识”指这组固定映射。

## 最接近的方法

[Newson，2006](https://doi.org/10.1177/1536867X0600600302)讨论分层秩统计。[van Klaveren 等，2014](https://link.springer.com/article/10.1186/1471-2288-14-5)区分总体和组内一致性，以及组等权、按可用对数加权等汇总方法，说明小组波动与大组主导的问题。[Bernau 等，2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC4058929/)讨论跨研究验证。它们提供现有统计背景，在临床或其他数据中的结果没有外推到纳米抗体。

本文将这些区分应用到同一份纳米抗体外评档案，联合追踪标识对应、计分权重和重复选样。增量是两种汇总在同一名单上的精确符号计数、同时反向的最少删除数、及保留论文参与资格的敏感性。未证明方法首创。
