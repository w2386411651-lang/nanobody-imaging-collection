# 59　同台参照能预测纳米抗体的读数吗？

[四页简报](output/pdf/nanobody_calibrant_zh.pdf) · [离线交互图](index.html) · [研究全文](研究结果.md)

主集 39 台。全量校正使两套软件的几何平均误差倍数上升 2.31% 和 2.86%。调低权重能得到微小的表面收益，无法在两列的全部单台删除检验中同时维持。原文已报告两体系相关性较弱，本项新增留出预测与误差分解。仅为公开体外资料的统计再分析，无新增实验、临床结论或独立验证。

## 复核方式

将整包解压到可写目录，从该目录运行下方命令。无需联网，分析只用 Python 3.11 及以上标准库。建议用 3.12.14。运行会重新生成分析表，并按 SHA256SUMS.txt 检查文件。不同运行库的末位浮点差异可能造成字节校验不一致，请在保留原包的副本内运行。

    python -B reproduce.py

1. [内部分析计划](plan.md)记录事先决定与追加检查。[来源记录](sources.md)列出图表、匹配假设、未定端点和归档文件摘要。[数学说明](methods.md)给出推导与判断范围。
2. [数据矩阵](data.csv)中 X 的单位为 μM、Y 为 nM，像素列单位随对应读数。main 为主重建，labels 为图 4 和图 10，ref4、resp10 只替换其中一项。restore 恢复 N14 到各列。all 为各列可见全部中心。fig12 只用图 12 可见路径，fig5 为图 5 中两算法的参照坐标配图 13。
3. [预测结果](results.csv)中 split=one 为逐台留出，group 为整种型号留出，subgroup=all 表示两种型号合并。base、transfer、half、LAD、OLS、within 依次为基线、全量、半量、训练内约束绝对偏差回归、自由最小二乘和同型号基线。delta 为平均绝对对数误差之差，ratio 为其指数。wins、tied、losses 相对同分法基线。
4. [另删一台重算](delete.csv) · [逐台预测](predictions.csv) · [连续强度断点](curves.csv) · [全体与删台最优点](best.csv) · [同时改善范围](better.csv) · [距离与相关](spread.csv) · [区间界](bounds.csv) · [各反例所得误差](constructed.csv) · [跨文两对象](other.csv)。主集另逐对做[删台分析](pair_delete.csv)。输出数字保留计算精度，不暗示原文有同等测量精度。
5. verify.py 用直接删除逐项求中位数的办法检查分解、所有完整集曲线的断点和若干删除情景。还穷举主集各训练折的斜率候选，测试区间包含性并独立回代反例。抽检不能代替数学证明。SHA256SUMS.txt 记录包内其他文件的精确字节。

### 可选的原图重读

分析包内附已核查的数字。原图复读需另备[归档 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC8519905.1/PMC8519905.1.pdf)和以下依赖。测试版本为 pdfplumber 0.11.9、pypdf 6.21.4、Pillow 13.0.0、NumPy 2.5.4、SciPy 1.18.1。请在包的副本中运行，将 PDF 完整路径作为第一个参数给出。会重写 source 中四张表。图 4 的蓝色列保留手工判读的整像素位置，重跑脚本不能独立确认人工选择。

    python extract4.py PMC8519905.1.pdf
    python extract_vectors.py PMC8519905.1.pdf
    python extract10.py PMC8519905.1.pdf
    python extract13.py PMC8519905.1.pdf

另两篇的两行对照按[原始表图定位](sources.md)核对。没有将同名对象视作同批材料。本项目
