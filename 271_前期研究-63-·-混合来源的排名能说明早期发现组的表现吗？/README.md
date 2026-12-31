# 前期研究 63　·　混合来源的排名能说明早期发现组的表现吗？

[四页简报](output/pdf/nanobody_cohort_zh.pdf)　·　[离线交互图](index.html)　·　[中文全文](研究结果.md)　·　[证明](methods.md)　·　[来源](sources.md)

GDPa5 的 100 项标记只用来设定情景。若 HAC 0.82 取自 100 项配对的单张无并列总表，已评分发现组下界约为 +0.2942。两列各自不超过 44 项同值时仍可保证正号。向整个 124 项发现库推广需要更多证据。未取得逐项评分，无新增实验。仅供用户本地审阅。

## 复核方式

在可写目录解压。用 Python 3.11 或更新版本，运行以下命令。仅用标准库，无需网络。会重建目录中的 10 张结果表，保留 source 里的固定输入。请勿使用 -O。

    python reproduce.py

[计划](plan.md)、[事后扩展](extension.md)、[证据来源](sources.md)、[数学证明](methods.md)与[固定文件校验值](source/frozen.md)。复算完成需显示 PASS 且字节校验通过。若不同解释器的小数舍入产生差异，可先按列比较再核对原因。

- [公开分数与项数](source/counts.csv)及[文献合计](source/articles.csv)是全部输入。hundredths 为以百分之一计的显示值，n 为一篇论文的配对数，X100、Y100 为配对值各自合计乘 100。其他列定义见来源。
- [评分数表](thresholds.csv)覆盖 38 至 160 项。m 为总评分项数，d 是其中的发现库项数，D 为严格秩距离，min_d_for_all_positive 为空表示用这一界无法保证整个发现库为正。[分组构成表](bounds.csv)包含所有可行的 m 与 d 组合，bound_scored 对应已评发现组，bound_all 对应全体 124 项。
- [严格秩例证](witness.csv)中 synthetic_y_by_x 按第一列秩从小到大列出第二列秩，前 d 项标记为发现组。base 为主边界，redistribute 保留总分并重新分配误差，pure 假设全为早期来源，center 靠近显示中点，composition 和 bound 开头的行检验阈值。all_same、all_opposite 保留补入组内部同序，all_reverse 另将补入组内部反序。
- [有效相关法](ties.csv)和[中秩距离法](tie_cap.csv)使用不同信息。前者只有正的 effective_lower 才可直接当作中秩相关下界。后者的 ratio_cap 对应组内相关非正时的总体上界，sign_margin 是 0.815 减去该上界。[二元并列反例](tied_examples.csv)和[最大并列 45 的例证](limit_example.csv)中，前 64 项为合成发现组。[弱序枚举](triple_audit.csv)核对中秩展开。
- [跨组比较](cross.csv)中 added 的 free、nonnegative、perfect 分别指补入组相关未知、非负、+1。sufficient 是足以排除反转的同序对数，share 为其占跨组总对数比例。[文献枚举](papers.csv)中 min_set 为达到最低相关的一组来源，undefined 表示至少一列常数。
- 复算入口为 [reproduce.py](reproduce.py)，依次运行[分母扫描](grid.py)、[合成反例](construct.py)、[并列证明核对](tiecap.py)、[跨组界](crosspairs.py)、[文献复算](papers.py)与[第二实现](verify.py)，共用[秩计算](rankmath.py)。

完整包及精简包均为私阅材料，所有合成排名均为数学例证，不能据以识别任何真实记录。
