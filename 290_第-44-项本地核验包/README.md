# 第 44 项本地核验包

先看[四页简报](output/pdf/nanobody_provenance_zh.pdf)或[离线网页](index.html)。[研究报告](研究结果.md)解释为什么 13,169 对里最多只有 983 对能在原配额下获得两种对照条件。[数学核验](proof.md)给出最少轮数和完整留出代价。[来源说明](sources.md)区分直接书目与按组推定。

## 复核

解压后进入本目录。在 Python 3.12 下依次运行下列命令，保留断言。全程无须网络。默认核验已有文件，不会修改它们。

```text
python -B verify.py
python -B bound.py
python -B audit.py
python -B prior.py
```

以上四项检查只需标准库。第一项会校验包内文件摘要，再用独立实现从分层表、文献表和归档行号枚举配对，核对所有新旧安排。第二项独立计算整数下界，第三和第四项分别核对成对计数及上期安排。即使不安装求解软件，也能检查每个可行表和下界。若主动改动文件，请先保存原件，新文件与原 SHA256SUMS.txt 不一致会触发断言。

## 按用途选表

- [只留出研究](fixed.csv)保留各层原配额，覆盖 988 对。与[重建旧轮次](source/strata.csv)、[再补两轮](positive2.csv)合用，或与[独立三轮](positive3.csv)合用，都能给 983 对提供零与正两种记录数。各自一列为一轮，行号从 1 开始，测试折号为 0、1、2。
- [无拆分主表](split_study.csv)保留三折总人数。component 是不可拆分组内最小行号，fold 是测试折号。[可交换折容量版](alternate.csv)只放宽哪一折多一条记录。四张其他 split 表是敏感性检验。[汇总](optimum.csv)和[整数下界](bounds.csv)对应原先固定折容量顺序。
- [逐行映射](map.csv)中的 measured 是测量出处，historical 仅在非原目录行上列明示的历史目录 DOI。多重对应以竖线分开。最后五列为各口径的最小组内行号。[原始等值组](source/records.csv)中的 equal_key 取相同数值首次出现的行号，仅用于判断相等，不表达大小。源目录 accession 含前导零，读表时按文本保留。
- [历史支持数](support.csv)和[逐来源表](by_source.csv)的 joint、repeat 分别要求共同测试至少一次、至少两次。any_zero 要求曾经没有同来源训练记录，direct 还要求另一次出现正数。direct.csv 中空白为没有共同测试。单行分析的 j 为空。[容量表](ceiling.csv)中的 outside0 至 outside2 是每折最少会留在训练侧的同来源行数，possible 与 direct_possible 是两种目标下可覆盖的对数。
- 两组旧安排原样保留于 source 供对照。没有将历史成绩移到任何新表。

## 另行生成

在副本目录操作。原始归档不随包分发。若已有[资料来源](sources.md)列出的内部 CSV、外部 CSV 与 JSON 三份文件，可用 `python -B extract.py 归档所在目录` 校验其摘要并比对来源提取。此前复核的三轮折号与原论文关联作为本包输入。重新构造可行表需要 NumPy、SciPy 及其整数规划接口。依次运行 `python -B solve.py --generate`、`python -B alternate.py --generate`、`python -B ceiling.py --generate` 与 `python -B schedule.py --generate`。求解器可以返回不同的并列最优解。对新表重新核验时请另建目录，保留原包与原摘要不动，并将同一套输入和核验程序随新表放入新目录。页面展示的是归档版结果。

## 范围

本包为辅助研究与审阅资料。资料整理、计算、复核和文字同一工作区内的独立算法检查不等于外部团队复现。尚需原始运行日志与新分组对应的真实成绩。未投稿、未上传、未向第三方发送。
