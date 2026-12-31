# 前期研究 23　固定非负混合能否解释结合读数

先看[四页简报](output/pdf/nanobody_mixture_zh.pdf)和[离线交互页](index.html)。切换两组 mGlu2 数据并拖动滑块可看到扩大纵向范围后的判定，图上不对实验位置之间进行插值。详细推理见[中文报告](研究结果.md)。[主结果](main.csv)和[全部条件](all.csv)使用便于阅读的小数，严格证据保留为分数。[三份表的来源与局限](sources.md)和[首次纳入的表](mglu_notes.md)分别说明数据含义。

## 核验交付的数值

在本目录使用 Python 3.12，保留断言，不加 -O。只需标准库即可复查以下步骤。分数记录采用 n 或 n/d 字符串。[文件定义](schema.md)说明下界和上界分别如何检验。先使用副本，部分程序会重新写出同名结果。

```text
python -B verify.py --self-test
python -B verify.py --tamper-test --report audit.json
python -B exact.py
python -B horizontal.py
python -B controls.py
python -B boundary.py
python -B six.py
```

- [主验算说明](verify_notes.md)与[记录](audit.json)覆盖每组的最小纵向扩展界限，直接输入为 [data.json](data.json) 和 [results.json](results.json)。小数误差不是数学等式的依据。
- [精确相等证明数据](exact.json)给 11 组的代数根区间与 3 组零余量构造。[横轴与手算证据](horizontal.json)由 controls.py 使用另一套多项式验算方法重查。[控制记录](controls.json)含两组各 81 种取值组合、删行后可行解及单位变换核查。
- [BLI 6 的独立推导](boundary.md)和[代数数据](boundary.json)给出背景下限分界和极限。极限论证见文稿。six.py 生成[六点合成反例](six.json)。[理论与文献](prior.md)另有任意规模的证明。

## 从头重建

测试版本为 Python 3.12.14、NumPy 2.5.4、SciPy 1.18.1、openpyxl 3.1.5。保留源工作簿原件不修改。合辑已含三份表，识别路径为 20_shapecheck/source、21_transfer/source 和本项目的 source。单项包只另附新增原表。若使用单项包从工作簿重建，将 [2024 主文图 2 与补图 3 的源表](https://pmc-oa-opendata.s3.amazonaws.com/PMC10864358.1/41467_2024_45419_MOESM7_ESM.xlsx) 和 [2025 补图 S10 的源表](https://pmc-oa-opendata.s3.amazonaws.com/PMC12708788.1/42003_2025_9166_MOESM3_ESM.xlsx) 放到 source，仍用来源文件名。直接核验已导出的数据无须另取原表。

```text
python -B read_tables.py
python -B check_sources.py
python -B solve.py
python -B verify.py --self-test
python -B verify.py --tamper-test --report audit.json
python -B exact.py
python -B horizontal.py
python -B controls.py
python -B boundary.py
python -B six.py
python -B challenge.py
python -B build.py
```

主提取通过 XML 直接读值。对照提取独立读取原表的数字文本和数值。单一模型的清分母可行性检查和数值混合搜索都只产生候选，证据另行核验。challenge.py 将两组合成材料交给同一套求解器，检查能否辨别混合优势和凹性反例。[合成记录](challenge.json)用精确已知构造重新核实。

在只有原表、脚本和页面模板的临时副本中按依赖关系执行，重新生成的 13 个 JSON、CSV 和 HTML 文件逐字节一致。其他版本可能输出等价而不相同的构造。打印简报由交互页以 A4 打印，版式单独检查。SHA256SUMS.txt 可核对压缩包文件。只供本地研究与审阅，第三方来源材料保留其自身适用许可。
