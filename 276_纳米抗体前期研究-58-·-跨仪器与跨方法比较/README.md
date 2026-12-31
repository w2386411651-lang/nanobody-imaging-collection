# 纳米抗体前期研究 58　·　跨仪器与跨方法比较

建议先看[四页简报](output/pdf/nanobody_agreement_zh.pdf)，或在浏览器打开[交互图](index.html)。首页切换误差和倍数，按仪器编号查看数据。第 2 页可改动 N31 的 D 值。图中没有联网调用。[中文全文](研究结果.md)包括覆盖上限、留一行、其他论文和原表差异。

## 复核方式

解压到新目录，在该目录执行 `python -B verify.py`。只需标准库 Python 3.11 或以上，无须联网，不用运行最优化程序。检查图 10 和图 13 的点值、上下一个和两个像素共六种情景。对每种情景分别核对不相交的冲突组，以及能达到上限的乘数和可行行。另核对一像素时的点匹配、三台仪器反例和拟合条内的 33 台例子。

执行 `python -B reproduce.py` 可由 source 中的摘录重算全部 16 个结果 CSV 并执行前述检查。请勿用优化模式关闭断言。完整性检查使用交付版文件 SHA-256。若系统间浮点末位不同，请保留原包另作逐表比对。研究文字和简报不会由此重写。

### 查找结果

- [计划及事后记录](plan.md)　[数学与算法](methods.md)　[取数依据](sources.md)
- [联合覆盖上限及可用乘数](consensus.csv)　[冲突组](obstructions.csv)　[独立检查](independent.csv)　[三列反例](triple.csv)　[全覆盖条件](full.csv)
- [跨图匹配](matching.csv)　[相关性复核](overlap.csv)　[图表摘要](summary_check.csv)　[用户列六行子集](subsets.csv)　[误差条情景](within_bars.csv)
- [成对估计](pairs.csv)　[两倍覆盖](pair_fit.csv)　[留一行与基线](baselines.csv)　[逐次删减](deletions.csv)　[对照及误差](sensitivity.csv)　[三组逐条取数](tso_trials.csv)

vector 为图 13，raster 为图 10。width 在这两图下用像素计，等效尺度见来源。possible 表示在允许范围内自由选择读数，guaranteed 表示固定行和乘数后允许任意偏移。complete 只用四列齐全的 39 台。partial 加回 N14 的三列，restore 还原正文提到的第四值。N、P 为仪器编号前缀。

基准 A、B、C、D、U、V 定义见来源。其他论文的研究代号 B、E、G、T 分别表示 Birchenough、El Turk、Guardiola、Tso。方法 S、I、K、E 分别指 SPR、ITC、SPR 动力学拟合、SPR 平衡拟合。两字符按第一列换到第二列来计算，倍数比取第二列除以第一列。F 是最小可达的最大比值偏差，始终不小于 1。sensitivity 中 round 为半显示末位，1、2 为一个或两个表列误差。loo 为逐行留出，ties 指两列中至少一列读数相等的行对，受绘图量化影响。CSV 采用 UTF-8。分数用于保留精确性，宜用文本方式打开。

### 从原始文件重新取数

此步骤可选，另需要 pdfplumber、pypdf、NumPy、SciPy、Pillow 与 lxml。打包的数字足以完成上述标准库复算。在副本的 tmp 目录放置来源页所列的 8519905.pdf、8519905.xml、8189969.xml、7344977.xml、el.html、tso.pdf。前两份同一研究，后四份分别用于数字表核验。提取时依次运行 extract_vector.py、extract_raster.py、extract_inner.py、extract_tables.py，再运行 reproduce.py。脚本读取原始附件，不改写原件。交付时 PDF 读取版本为 pdfplumber 0.11.9、pypdf 6.21.4。网页重新排版、PDF 更新或软件渲染差异可能引起定位和散列不同，须以来源中明确的图表和数值作对照。

全部资料仅供用户本地审阅。未经独立同行评议。
