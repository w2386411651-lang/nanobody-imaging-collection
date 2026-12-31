# 第 42 项　同折比较与完整留出

[离线查询页](index.html)　[五页简报](output/pdf/nanobody_supplement_zh.pdf)　[研究报告](研究结果.md)　[证明](proof.md)　[资料与先例](sources.md)

## 先看哪份表

- 想检验跨文献表现，先看[全新一轮的论文分组](paper_linked.csv)。它对 405 条有明确论文对应的行执行整组约束。其余 235 行仍被分折，不能认定已排除一切来源重叠。
- 想查原有的同折比较，打开[训练侧计数](exposure.csv)。每行是一对不同温度记录。train405 为取最有利共测轮次后，训练侧仍有多少条已知同论文的行。floor405 为原配额下单独这对至少要留下的行数。
- 想保留旧三轮再补比较，先看[原配额三轮](fixed.csv)和[改六处三轮](complete.csv)。[八对缺口及其余明细](pairs.csv)中的轮次数字连写，如 13 指追加第一、第三轮，短横表示无同折。每个方案各自独立，不拼接不同方案的轮次。
- row 从 1 开始，按原 640 行表顺序。折号 0、1、2。原分层从 0 开始。s1、s2、s3 是追加轮次或新一轮的测试折号。选择某列中的一个折作测试时，另两个折组成该次的训练侧。
- group 从 1 到 47，仅计至少两行的同论文同测量方法组。paper 从 1 到 58，按 DOI 第一次出现编码，含单行论文。二者编号不能混用。[来源汇总](doi_summary.csv)中带 alone 的列只看该方案，其他列合并原有三轮。[逐篇表](doi_detail.csv)的轮次列按 403 行的唯一归属计数。离线页首页使用 405 行口径。
- 所有安排均未重新拟合模型。仅在新分组下重新生成并核验预测，才能对该安排打分。

## 只读复核

解压后在目录内使用 Python 3.12，以下命令仅依赖标准库。每行独立运行，保留断言。最先两条能快速检查首页主要结果及 75、77 的下界。

```
python -B independent.py
python -B bundle_lower.py
python -B verify_doi.py
python -B certificate.py
python -B verify_posthoc.py
python -B audit.py
python -B compare.py
```

独立核验以提供的原折号、文献映射和温度相等关系为输入。verify_doi.py 追加逐篇留出与两个动态规划。certificate.py 包含 verify_plan.py 的独立核验。audit.py 逐行重算明细、模拟分位点与精确期望。compare.py 核对上一项的两份对照。SHA256SUMS.txt 记录包内其余文件摘要。没有在独立实验室进行复现。

## 构造与补充材料

若要重新搜索，先复制工作目录。下列构造程序会写表，多个等价最优解可能不同。生成用 Python 3.12.14、NumPy 2.5.4 和 SciPy 1.18.1。混合整数优化仅为寻找可行安排，最优性另有不依赖求解器状态的有限整数证明。

- one.py 生成一轮安排，two.py 生成两轮安排，solve.py 生成两份三轮安排及六处差异。search.py 单独生成一个早期零改动实例 strict.csv，不作为主表。尝试过程见 [attempts.csv](attempts.csv)和[锁定后说明](post_plan.md)。
- whole.py 生成按 403 行作整篇留出的四份表，linked.py 生成 405 行的关联分组表。links.py 仅在提供指定归档两份输入所在目录时提取多来源关系。原始归档未打入本包。
- sensitivity.py 与 posthoc.py 仅用于事后分析。random_control.py 用 NumPy 生成模拟对照。audit.py 和 verify_doi.py 仅在添加 --generate 时重写派生表。网页和 PDF 固定为本版结果，不随手工改表动态变化。
- 计划与查证顺序见[主问题](plan.md)、[追加轮次](budget_plan.md)、[同温敏感性](sensitivity_plan.md)、[全局对照](comparison_plan.md)、[文献留出](doi_plan.md)、[全新三折](blind_doi_plan.md)、[跨论文合并](linked_plan.md)、[训练侧行数](exposure_plan.md)。

本地研究材料。使用公开归档时需核对相应条款。无对外上传或投稿。
