# 第 41 项　纳米抗体评测中的共同测试覆盖

[离线图与计算器](index.html)　[中文四页简报](output/pdf/nanobody_foldcover_zh.pdf)　[全文](研究结果.md)　[定理证明](proof.md)　[数据与先例](sources.md)

## 查看与复用

先解压到本地目录。用浏览器打开 index.html。第二节可输入各层大小，导出三次三折的编码配额。工具把各层顺序串联，依 0、1、2 循环分配额外名额，轮间配额固定。若已有固定配额，请使用 cover.py 中的 profiles(caps)，每个元素是按 0、1、2 顺序列出的三折人数。返回每层 (d0,d1,d2,A,B)，三个对角编码分别出现 d0、d1、d2 次，012、120、201 各 A 次，021、102、210 各 B 次。输入满足前提但无法同时达界时返回 None。

交互网页中的历史模型成绩只对应归档原折号。新分组用于展示评测设计。论文组不代表亲缘关系或独立测试集。需要留出整篇论文或避免相关记录跨折时须另设约束。

## 只检查结论

在本项目录用启用断言的 Python 3.12 运行，以下只需标准库。前两条也可在独立的分组核验包中运行。

~~~text
python -B verify_design.py
python -B check_plans.py
python -B check_history.py
python -B overlap.py
~~~

四条分别核验三轮覆盖与小规模配额枚举、两项后续分组、历史排序成绩、样本对进出和温度平局。直接核验程序不调用主搜索或构造。

## 全量复算

在具备 NumPy 的 Python 3.12 中运行下列命令。要求所在目录能创建临时子目录。已随附主要输入，无需联网。完整复算先建立临时副本，按顺序运行 cover、protect、relax、simulate、history、post，执行独立核查，然后逐份比较 16 张 CSV。分组与计数应相同，浮点数允许微小差别。不同 NumPy 随机数实现可能改变模拟部分。

~~~text
python -B verify_all.py
~~~

模型历史数据为 source/numbers.json.gz（第 39 项数值文件，完整 SHA-256 在清单），仅取前 56 个基础列。source/manifest.json 是上游文件定位。source/model_settings.csv 为早期项目留存的 224 行基准表。source/strata.csv 为按首次出现编号的分层及三轮原折号。source/papers.csv 为 403 行出处。如需从原始归档再作一次链接，请在另一个解压副本中用 python -B extract.py 原资料目录，资料目录需包含 dataset_640.csv 和 NbThermo_database.json。程序检查两个原文件哈希并重建两张元数据表。上游原表不随本项重新分发。

## 结果文件

- [主方案与归档折号](folds.csv)、[分层配额](quota.csv)、[保护方案](protected.csv)、[余量调整方案](relaxed.csv)、[交换明细](swaps.csv)。行号从 1 开始，层与折从 0 开始。
- [方案比较](schemes.csv)、[各论文组](paper_summary.csv)、[保护目标](coverage.csv)、[去除温度平局](different.csv)、[随机化对照](randomisation.csv)。group_mean 先算各组覆盖率再等权平均。possible 是逐对必要条件，未主张同时可达。
- [历史评分](history.csv)、[对数](observed.csv)、[组内明细](within.csv)、[两两反转](reversals.csv)、[逐篇去除](omissions.csv)、[重抽样](resampling.csv)。common_block 和 common_pair 是同折、组等权或对等权。covered_avg_block 是先平均预测再判方向，covered_all_block 是三次分别判方向后等权。prior5 标记上项的五个基础模型。
- 先后保存的[主计划](plan.md)、[来源保护](paper_plan.md)、[调整余量](relax_plan.md)、[事后检查](post_plan.md)均为本地决策记录，未对外预注册或发布。
