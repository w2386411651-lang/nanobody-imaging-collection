# 复算缺失预测的排名边界

打开 [四页简报](output/pdf/nanobody_missing_zh.pdf)或[离线交互图](index.html)，另有[中文报告](研究结果.md)、[原文版本](sources.md)、[证明](proof.md)和[分析先后](plan.md)。

## 独立复算

解压后先保存一份副本。Python 3.12 无需安装其他库，按下列顺序在解压根目录执行。程序直接写入同名的统计表。

1. `python -B audit.py` 重算版本变化、10 种评测范围、8,192 个子集。
2. `python -B radius.py` 生成两个相关半径的有理数证书。
3. `python -B scale.py` 统计可见误差的参照组合、分格人数及印刷精度敏感性。
4. `python -B references.py` 检验参考值差异能否改变 MAE 保证。
5. `python -B verify.py` 用另一套方法检查版本、分数与半径。
6. 可单独运行 `python -B check_scale.py` 和 `python -B check_bound.py` 查看精确计数及正交分解复核的汇总结果。

输入在 source 目录内，空白保持为未知。combined.csv 中 article 以 A、B、C、E 表示前项的四篇论文。patch.csv 的 both、minus、context 分别为差异中重列、仅移除、其余 102 个标识。orders.csv 以匿名标识号保留各版次序。version83.csv 给出早期和正式列以及既有行号。alternate.csv 只含前项存档数值和核心标识。namecheck.csv 记录按名称的对应数量。涉及未知预测的文件只给整体边界。没有运行模型。

bounds.csv 中 r_max 是最高相关，MAE_min 和 RMSE_min 为两种误差的各自下界，r_if_zero 为缺失部分零误差下的相关。can_win 栏的 1 表示 NanoMelt 能严格超过对照。free29 保持 131 行但放宽 16 条重列预测。without16 则直接排除那 16 条。only102 仅在 102 个原样保留位置计算。nonzero 按 NBsTem_Tm 误差删行会引入选择效应。sensitivity.csv 中正余量指即使未知预测完美，NBsTem_Tm 的绝对误差和仍较低。该表与 bounds.csv 中 AE_margin 的符号相反。

## 可选的上游复核

[来源页](sources.md)列出固定文件版本。完整包的 extract.py 另需 openpyxl。输入目录应提供工作簿 acs_61202867.xlsx、两份 640 表与两份 83 表（后者旧版命名 roster_2025.csv）、Tm_updating.csv、第 46 项 prior.csv 和第 47 项目录摘要 catalog_panel.csv。还需按来源表提取以下仅含表头、标识或数字的 UTF-8 记录。

- dec143.csv、dec142.csv、feb21.csv、mar5.csv、apr24.csv、apr24b.csv 各取相应版本的首列。
- feb19.csv 取 131 行表的第 1、3、4、6、8 列。feb83.csv 取第 1、3、4、5 列。
- patch.csv 为 4 月提交中仅含符号（+ 或 −）与首栏标识的两列 CSV，带一行表头，移除符号使用 ASCII 连字符。

`python -B extract.py 输入目录` 复核历史数字与标识并重建匿名摘要。可选步骤沿用第 48 项的目录和文献归属，在独立解压环境中以所附 combined.csv 为起点。未附加整部工作簿或分子资料。SHA256SUMS.txt 覆盖包内其他文件。
