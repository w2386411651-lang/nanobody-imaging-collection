# 前期研究 66　·　结构恢复与热后结合读数

[四页中文简报](output/pdf/nanobody_increment_zh.pdf)　[交互图](index.html)　[中文全文](研究结果.md)　[原文证据](sources.md)　[计算证明](methods.md)

一篇体外研究的两张表中，加入光谱恢复率后，平均绝对误差下降 15.36 个百分点，但四个中点预测完全相同。反向检验、换拟合目标和变动输出上限会改变部分结论。仅供本地审阅。

## 复核方式

把压缩包完整解压到可写目录，在该目录使用 Python 3.11 或更新版本运行下列命令。使用标准库，无需网络、原文或其他专题。不要启用优化模式。复算会覆盖同目录的 18 个结果表。

    python reproduce.py

[原计划](plan.md)　[读表后补充](extension.md)　[首轮计算后扩展](posthoc.md)　[联合舍入](joint_plan.md)　[平方误差对照](loss_plan.md)　[输入和结果校验值](source/frozen.md)

### 记录

- [表 2B](source/a.csv)与[表 3B](source/b.csv)分别记为 A 和 B。逐行与 [原始来源](sources.md)对应。保留 ND。T 为热转变温度，S 为光谱恢复率，Y 为热后结合百分数。编号仅供原文核查。[完整证明](methods.md)列出关键公式。
- AB 在 A 表训练、B 表检验，BA 反向。no_ref 表示 AB 去掉共享行，BA_no_ref 是反向去掉共享行，BA_ref 是共享行只给 B 训练。K 为使最大偏差最小的常数。T、S、TS 为只用温度、只用光谱、联合两者的非降规则。copy 将光谱百分数直接作结合百分数。project 将 copy 值限制在双指标的容许预测区间内。linear 开头为普通线性拟合。
- cap 是规则允许的最高输出值。inf 表示无上限。若去掉上限后实际容许范围无界，中点规则无法定义，相应平均误差留空或不列。mae 为平均绝对误差，worst 为最大绝对误差，rmse 为均方根误差，bias 为平均预测减平均实测。agree、disagree、ties 是顺序相同、相反和并列的行对数。

### 结果与复核

1. [主对照](test.csv)　[允许范围](envelopes.csv)　[最优解的误差范围](optimal.csv)　[边界构造](witness.csv)　[严格次序](orders.csv)　[预测错配](permutations.csv)
2. [全部数据分割](partitions.csv)　[逐行删除](deletions.csv)　[缺失结局](missing.csv)　[共同低值替换](flat_input.csv)　[位置折点](lambda.csv)　[比例扫描](slider.csv)
3. [温度次序](uncertainty.csv)　[汇总范围](uncertainty_summary.csv)　[联合界](boundary.csv)　[逐分支](branches.csv)　[可复验的构造](examples.csv)　[最小二乘非降对照](squared.csv)

[基础函数](public.py)供[主分析](analysis.py)、[敏感性](stress.py)、[温度余量](uncertainty.py)、[联合边界](joint.py)与[最小二乘](squared.py)使用。[独立复核](verify.py)直接从原表、结果表与校验值开始，另用端点网格、可行性二分、等级枚举及实例代入验证。PASS 表示计算检查和声明的逐字节校验通过。浮点运算跨环境有末位差异时，需先核对变动表格。
