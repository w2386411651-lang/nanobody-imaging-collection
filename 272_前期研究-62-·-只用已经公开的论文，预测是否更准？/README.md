# 前期研究 62　·　只用已经公开的论文，预测是否更准？

[交互图](index.html)　·　[四页中文简报](output/pdf/nanobody_holdout_zh.pdf)　·　[研究全文](研究结果.md)　·　[逐项证据](sources.md)　·　[数学证明](methods.md)

固定最早五篇及现有 88 项配对，后十篇的 10! 种顺序中，直线的均方误差均比历史均值更高。换起步论文或纳入早期的五个缺项，方向可能改变。回顾性分析，不代表所有纳米抗体，未对外发布。

## 复核方式

解压到可写目录。在解压目录内用普通 Python 3.11 或更新版本运行以下命令。只需标准库，无需网络。请勿启用 -O。会重建当前目录的同名结果表，保留 source 内的输入与校验值。

    python reproduce.py

[计划](plan.md)按顺序记录选择、预先确定的检验与事后扩展。原计划初稿 SHA-256 为 `f40981d8c15caea6bcfc3a0742d944666920c0edf15e890c09f9a2ad90c7bfa9`。最终版和 21 张输出表的指纹见[核对清单](source/frozen.md)。脚本自行复算后核对文件字节。若用不同版本的解释器而有小数舍入差异，须先逐项比较原始结果。

### 文件导读

- [论文输入](source/articles.csv)、[作者重合](source/cross.csv)、[来源](sources.md)、[公式](methods.md)与[共同计算](common.py)。P01 等是来源代号。路径字段里的 1 到 15 是按首次刊出排序的位置，与来源代号不同。
- [逐次误差](chronology.csv)、[预定对照](controls.csv)、[57 组评分](scores.csv)、[作者排除后的可用数](unlinked.csv)。error0 和 error1 是读数减预测，Δ 是后者的平方减前者的平方。所有数据单位为 °C、百分数、百分点及平方百分点。
- [同规模对照](matched.csv)、[全部排列](orders.csv)、[按年重排](calendar.csv)、[起步组](founders.csv)、[交换评分](swaps.csv)。orders 的 strict_better 仅在固定五篇时计数。founders 的 replaced 为 −1 表示合计。gate 指温度在历史范围外时改用历史平均值。inside 等于 1 表示落在历史范围内。gap9 是换起步组后在共同九篇上的 Δ 减去换前的 Δ。
- [分权重反例](mix.csv)、[系数连续范围](separate.csv)、[重读原文](range2019.csv)、[区间证书](robust.csv)、[收紧的下限](earliest.csv)、[分段](pieces.csv)。robust 的 missing 行中 lower 是未细分的下界，最终下限以 earliest 为准。
- [两变量系数](surface.csv)、[实际日期分界](crossings.csv)、[所有排列的四个分界](phase.csv)、[跨区间导数](derivatives.csv)。第一变量为 P10 五项缺失均值，第二变量为 P15 原文取值。
- [其他来源的检验](external.csv)、[2024 年口径对照](range2024.csv)。one 仅用直接数值，pp 和 relative 为文中增幅的两种读法。gain 为基线绝对误差减直线绝对误差，正号有利于直线，与 Δ 相反。

### 可选的原始来源校验

两包均不含期刊全文、站点网页或单个对象的资料。如另有[来源页](sources.md)中的两个原始文件和两份历史书目快照，可执行以下核对。当前项目已另行做过这些检查。所有主要结果只需匿名表即可重现。

    python versions.py database.json published.txt
    python metadata.py database.json epm.json oa.json

第一项核实 31 篇在两个站点版本的合计，以及主集 15 篇输入。第二项核实 17 篇的日期和 120 对共同作者计数。P、L 的时间另查期刊。所有成果仅供本地审阅，由用户自行决定发布。
