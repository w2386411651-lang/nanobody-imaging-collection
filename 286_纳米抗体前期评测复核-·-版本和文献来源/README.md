# 纳米抗体前期评测复核 · 版本和文献来源

先打开 [交互简报](index.html)或[四页 PDF](output/pdf/nanobody_origin_zh.pdf)。[研究报告](研究结果.md)、[原文出处](sources.md)、[方法](proof.md)和[时间顺序](plan.md)给出完整解释。除主动点击外部引文外，图表不需要联网。

## 从数值文件重算

解压后在根目录使用 Python 3.12，以下三步只需要标准库。保留原包，另解压一份复核。重算会写入同名结果表。

1. `python -B analysis.py` 计算全部分数、论文权重、逐条删除和印刷精度边界。
2. `python -B counts.py` 精确计算 14 种行号限制下的 5 项统计量。
3. `python -B verify.py` 比较另一套权重和组合计数，检查输入，生成分格人数和平均降幅。普通整数频数的复核可能需要约一分钟。

[最终 118 条](source/scores.csv)、[早期 131 条](source/editions.csv)、[33 个原文数值](source/pairs.csv)和[历史对应](source/past.csv)是离线复算依据。匿名行号仅指相应版本的表内顺序。表中 NBsTem 即 NBsTem_Tm。完整包另附 A、B 两个原文表的仅数字转录和可选的版本核对。未重新生成任何模型预测。统计重算可以核对数字和逻辑，无法独立证明刊载数字本身无误。

## 可选的上游复核

使用 [来源页](sources.md)指定版本。在单独的本地输入目录内放置正式表 acs_61202867.xlsx、两份历史表 Tm_updating.csv 与 Tm131.csv，及 B、C、E 的 B.xml、C.xml、E.xml。保留下载文件的原始字节。A 的图上数字要对照所列 PDF 第 3 页单独核查，程序用工作表第 712–725 行核对[转录](source/panel.csv)。另有 B 的[转录](source/table.csv)。安装了 openpyxl 后可执行 `python -B extract.py 输入目录`。仅取标识、引文与数字列。网络更新后的 XML 若改变字节，须另行核实版本。完整包不捆绑上游文件。

SHA256SUMS.txt 覆盖包内其他文件。先校验原包，再在副本重算，比较数值时注意系统浮点舍入。以上为统计档案，未对外投稿。
