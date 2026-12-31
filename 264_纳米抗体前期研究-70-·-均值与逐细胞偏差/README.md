# 纳米抗体前期研究 70　·　均值与逐细胞偏差

[四页简报](output/pdf/nanobody_return_zh.pdf)　[打开图表与离线计算器](index.html)　[研究报告](研究结果.md)

计算器在页面第二部分。每条记录都应按自身基线归一为 100，分别在中段、末段取每个单位的一个读数。填跨单位的均值、样本标准差和共同样本数。不要填标准误或逐帧标准差的平均值。计算器不上传数据，不保存自填值。重新打开即可还原示例。

## 复核方式

[原始论文和数据](sources.md)　[数学推导与检查](methods.md)　[计划](plan.md)　[读图细则](digitization.md)　[分类和混合比例补充](extension.md)　[新细胞数据计划](gil_plan.md)　[观察结果后追加的分析](posthoc.md)　[窗口压力测试](stress_plan.md)

在独立文件夹解压后，用 Python 3.11 或更新版本运行 `python reproduce.py`。只用标准库，不联网。会从 source 的数值摘录重建本目录的结果表。若修改过输出，请在副本中操作。完整包附交互页和 PDF 快照，精简包仅含复算、来源和数学附录。所有材料供本人审阅。

- cells.py、moments.py 和 stress.py 检查原始窗口、逐条读数、由汇总量推得的界、可达例子和选窗。
- categories.py 枚举与相邻表相符的所有整数联合表，核查实测分类和一般反例。
- analysis.py 从谱图位置上下界计算折返幅度和单一混合比例的可行性。verify.py 另行核对主要数字、实例和数学恒等式。计划、输入与计算输出合计 26 份校验值，详见 [清单](source/frozen.md)。
- 仅当需要重新取数时，按 [来源说明](sources.md) 另备论文与工作簿原件。source/read_cells.py 用 openpyxl。source/check_cells.py 只用标准库核对工作簿的 XML。source/read_graphs.py 使用 pypdf、Pillow、NumPy。常规离线复算不执行这三项。
- 论文原始工作由各自作者完成，本次测读和计算为 未经独立审稿。未代为发布。
