# 第 73 项　纳米抗体单细胞计量的配对复核

[四页中文简报](output/pdf/nanobody_counting_zh.pdf) · [离线交互图](index.html) · [研究全文](研究结果.md)

刺激组两路组均值靠近，逐细胞绝对差却上升。另两对读数的差距下降。此处复核公开数表与坐标，不含新实验或公开提交。请将全文和补充资料一起审阅。

## 复核方式

解压到空目录，用 Python 3.11 或更高版本执行 `python -B -S reproduce.py`。不要开优化模式。仅用标准库，离线从匿名数字摘录重算。会在当前项目目录重写派生 CSV，并校验 [32 份输入、计划和结果的摘要](source/frozen.md)。压缩包的 SHA256SUMS.txt 覆盖其余文件。Windows 如编辑器改换行，校验会提示差异。

- [数据出处和授权](sources.md) · [数学推导与假设](methods.md) · [最初计划](plan.md) · [第一次追加](extension.md) · [第二次追加](supplement.md) · [看过结果后追加](posthoc.md)
- [45 条记录](source/cells.csv) · [30 个均值](source/checks.csv) · [重叠行号](source/shared.csv) · [逐例总数](totals.csv) · [固定倍率](scaling.csv) · [总数容差](tolerance.csv)
- [三路极差](spans.csv) · [逐对差](pair_shifts.csv) · [两两汇总](channels.csv) · [删一与取整](pair_robust.csv) · [实验归属所有分法](partitions.csv) · [各组均值](means.csv) · [缺失敏感性](completion.csv) · [极差枚举](permutation.csv)
- [条件检出](conditional.csv) · [成对假设](bounds.csv) · [共同误差](pair_tolerance.csv) · [逐向距离检查](distances.csv) · [匹配上限](matching.csv) · [解与上限凭据](certificate.csv)

如要从原始工作簿或坐标重新摘录，另见来源文件。原始文件未放进压缩包。标准库复算从已提取的实数开始，无法证明输入与实验室原始图像一致。四页版和交互版在完整版内。未经授权不得据本文件推断作者资格或签署任何声明。
