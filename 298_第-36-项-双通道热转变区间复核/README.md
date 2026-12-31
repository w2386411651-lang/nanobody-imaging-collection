# 第 36 项　双通道热转变区间复核

2026 年 12 月 29 日　·　本地审阅　·　公开体外数据的探索性分析

解压后先打开 [交互图](index.html) 或 [三页中文简报](output/pdf/nanobody_anchor_zh.pdf)。[完整报告](研究结果.md)、[数学说明](math.md)、[11 点构造](sharp.md)和[来源页](sources.md)分别给出证据和限制。合辑中的本项文件夹是 36_anchor。

## 先做三项核验

Python 3.12。在副本中操作，程序会更新 decoded.csv 和 summary.json。请保留断言。

```text
python sharp_check.py
python decode.py
python verify.py
```

- sharp_check.py 用整数算术核对 11 点构造的极限导数和行列式，用高精度小数检查矩阵分解与正性。存在性证明及其条件仍需阅读 sharp.md。
- decode.py 只需同目录的 [sparse.json](sparse.json) 和 Python 标准库。可将这两个文件单独复制到新目录。读取所选标量和非负权重，输出 [decoded.csv](decoded.csv) 的外界。权重编码说明见下。
- verify.py 另需 NumPy 和包内数据。它用原始两态强度公式，逐点代回 2,352 套可行端点参数，检查有界基线、误差、各组配对、所存读数对应及解码区间。重新生成 [summary.json](summary.json)。3 份任务都不需要外网。浮点数在 10⁻⁷ 地板处有舍入，核验时将低于地板的正值向上夹到地板再逐点计算。
- 以上不重新估计 H 或重新证明数值空集。需要从数字输入重跑时使用下一节。解码权重由完整求解获得，复核其有效性与重解选点问题是两个检查。

## 从头重算

在本项目录的可写副本运行。实测环境 Windows x64、Python 3.12.14、NumPy 2.5.4、SciPy 1.18.1。不同版本的线性规划基选择可能不同，同样有效的权重不一定完全相同。以端点和逐条代回为核对重点。

```text
python reference.py
python bounds.py
python strict.py
python compress.py
python window.py
python decode.py
python verify.py
python sharp_check.py
```

自带的 source/numeric.npz 已能完成全部计算。若需从归档原件开始，按[来源](sources.md)保存原件为 nanomelt_fitted_results.pkl，先执行 `python extract.py nanomelt_fitted_results.pkl`。程序只读取散列一致的固定归档的数据标记，不反序列化执行。输入数值包的 SHA-256 为 9aa7adcd79c52ceae7c4c1029de6a8039527998611cdb638db901ee268653cfc。图表、证明和文字是静态版本，数值重算不会改写它们。

## 文件和编号

- [reference.csv](reference.csv) 记录主窗口、拟合尺度 H、参照中点 t 和容差 tol。组号 group 与测次号 id 从 1 起，均区别于论文手选表的行号。
- [ranges.csv](ranges.csv) 与 [witness.csv](witness.csv) 是最初求解结果，可能贴近数值边界。主报告的可行解依据为随后向内收紧误差上限、逐点代回的 [widths.csv](widths.csv) 与 [strict.csv](strict.csv)。A、B、C、O、E、F 含义见报告表格。limits 的 main、wide、narrow 分别对应仅正下限、0.1–3、0.25–2。四点指最接近等间距索引的四个点，含首尾。a–d 代表 330 nm 第一态左右端点及第二态左右端点，e–h 为 350 nm 的相应端点。low、high 是温度方向。empty 表示求解器报告给定条件下不相容。
- [compression.csv](compression.csv) 为完整求解、选中标量重解、等距九温度对照。[stored.csv](stored.csv) 给出测次、类型、窗口内从零起的索引和数值。读数是归一化后的强度或归一化后两强度的商。
- [fullfit.csv](fullfit.csv)、[fullwindow.csv](fullwindow.csv)、[lines.csv](lines.csv) 为全段和无转变对照。全段 10、85 号另有 tol 不等于 0.01 的近似可行门槛记录。

sparse.json 内 points 逐项为类型、索引、温度和数值。0、1、2 依次为比值、330、350。每条曲线有 n 个温度。weights 按温度低端、高端分两组，键是从零起算的不等式行号，值是正权重。前 6n 行每 n 行依次为比值下限、比值上限、330 下限、330 上限、350 下限、350 上限。接着八行是纯态端点正下限。−1、−2 是 w 的下限和上限。只有高于 10⁻¹⁰ 的正对偶权被保留，舍弃项造成的偏差另用保留强度界补偿。无需权重的压缩重算也在 compression.csv 中对照。SHA256SUMS.txt 记录其余各文件交付时的摘要。
