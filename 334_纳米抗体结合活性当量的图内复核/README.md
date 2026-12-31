# 纳米抗体结合活性当量的图内复核

直接打开 [index.html](index.html) 可离线查看。建议先读[研究结果](研究结果.md)，再看[核查方法](核查方法.md)和[两套解的逐点表](two_solutions.csv)。

这是本地审阅材料。计算基于同一篇论文的已发表图像。构造的数值例子只供检验读图和数学假设。这里没有新实验、原始重复数据或投稿记录。研究材料未指定作者，未作人员贡献或独立专业审阅声明。

## 复算步骤

测试环境为 Python 3.12.14，依赖版本见 [requirements.txt](requirements.txt)。工作区有 inputs/og14.pdf 时可跳过 fetch.py。审阅压缩包不包含原论文。需要重新下载时，fetch.py 只读取 [sources.json](sources.json) 中的大阪大学机构库版本并核对 SHA-256，遇到版本不同会停止。

~~~text
python -m pip install -r requirements.txt
python -B fetch.py
python -B run.py --inputs inputs --out repeat.json
python -B tests.py --inputs inputs --data repeat.json
~~~

可以把 inputs 换成任何含有同版 og14.pdf 的目录。若要重建交付的图和逐点表，在副本里运行下列命令。

~~~text
python -B run.py --inputs inputs --out results.json
python -B refresh.py
~~~

第一条命令只读本地 PDF。第二条命令从结果数据重建 index.html 中的数据及 two_solutions.csv。审阅包中的 SHA256SUMS.txt 列出各交付文件的原始摘要。不同数值库和平台可能在最后小数位上出现差异。不要把换版资料的结果自动套入本例的说明文字。

## 怎样核对

- [方案](plan.md)、[首次读图后选择](additional.md)、[形状分析记录](shape_note.md)按生成阶段保留。追加分析均为事后探索。
- optical.py 定位原图、刻度和墨线。F 的两个标记是人工读图，其余面板也依赖人工选区。compare.py 检查图示方程、共同乘数、位置、印刷取整及留一对照。
- order.py 枚举标准和样品的交错顺序。convex.py 以不等式检查曲线形状和未知水平的可行边界。certificate.py 给出一组组能直接代回的信号构造。tests.py 另用相邻斜率合并法验证 7,680 个数值问题，并检查 135 组候选信号和原图核查量。
- [results.json](results.json) 的 comparison 分支包含信号和公式复算。rank_rows 保存五处线带。rankings 保存排列。shape 中的数字是额外像素半宽，held 固定其他七项，仅在 10% 至 100% 约束曲率，extended 把约束延伸至最低样品。xy_sixth 是另一个横纵坐标均放宽的局部检查。
- certificates 中的 printed 指图 E 第六项中心读数。其他数字键表示假设这一项取该百分数。weak 不固定对照锚点，anchored 使对照与最高标准重合，extended 在此基础上延伸曲率约束。per_time 的 low、high 是未加额外容差的读图边界，signal 是一组符合相应容差的数学构造。
- [逐点表](two_solutions.csv)选取 extended 中 14 和 18.9 两套严格构造。每一候选有五个图示位置，每个位置有六个标准和八个样品。该表中的数值不能当作作者公开的原始读数。
