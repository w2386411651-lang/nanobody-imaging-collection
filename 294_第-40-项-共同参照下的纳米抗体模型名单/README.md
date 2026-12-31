# 第 40 项　共同参照下的纳米抗体模型名单

[三页中文简报](output/pdf/nanobody_jointscore_zh.pdf)　[交互图](index.html)　[研究报告](研究结果.md)　[数学核验](proof.md)　[文献及数据](sources.md)

在本地完整解压，保留子目录。在浏览器打开 index.html 可以离线查看所有 55 个名单大小、全部替换预算和每项的具体例子。原表顺序以压缩数值文件的 Y 数组为准。只供研究核查，未授权对外代发。

## 最短核验

在本项根目录用 Python 3.12 运行。标准库即可。不需要网络、Java 或已算好的结果表。

~~~text
python -B certify5.py
~~~

程序对两种范围、两种指标各检查 255 个内外比较，给出简化下界，验证前五名单以及两步三位有效数字舍入下的保证。简化下界有意比完整极值算法宽。另可用以下命令直接重算反转例和早期搜索的两个边界案例。第一条会重新写出 witness_pairs.csv，建议用解压副本运行。

~~~text
python -B check_witness.py
python -B borderline.py
~~~

## 完整核查

使用 Python 3.12、NumPy 和能从命令行调用 java、javac 的 JDK 8 或更高版本。在本目录运行，不要关闭 Python 断言。所有数值随包提供，执行过程无需联网。

~~~text
python -B verify_all.py
~~~

该命令在临时目录重算第 39 项的逐对极值，用独立方法核对方向，编译两个上界程序，直接核验打包的实例，分别重算放宽与收紧条件下的最大数，覆盖每个行数上限，再复算名单变化。预期末尾为 Verification complete.。主搜索并行运行，若有多个达成组合，两次选定的例子可能不同。核验要求所报数字一致，同时逐个重新计算已打包的实例。单独运行上面的 certify5.py 复核两步舍入。程序只需资料包内文件，未执行上游训练代码。

## 表格读法

- [frontier.csv](frontier.csv) 以 K 区分 47 或 53 行。rho 是秩相关，mae 是平均绝对误差，gap 是分差在两端均严格超过 0.001 的秩相关反转。budget 为行数上限，all 为整批替换这一种情形，此时 maximum 记录整批实际数。used 是本例实际使用数。row_numbers_1_based 可以直接查行。
- [witness_pairs.csv](witness_pairs.csv) 为这些实例的所有反转，before 与 after 均为 A 减 B。模型列 i、j 从零起算。mask 用十进制整数保存，最低位对应 ix[0]，数值文件中的 ix 是零起行号。电子表格软件可能对长整数舍入，应按文本读取 mask。
- [cuts.csv](cuts.csv) 逐个检查所有保留数量。fixed 为 1 表示该项指标下成员固定，shared_list 为 1 还要求两个指标选同一批。min_low 与 min_high 是最差跨线优势的数值包围，正值有利于原名单内模型。判定用整数，表内十进制供查看。
- [shortlist.csv](shortlist.csv) 报告四种保留数量、各行数限制下最多换出的成员数、最小所需行数和一个实际名单。[crossings.csv](crossings.csv) 保存原名单内外子组全部比较同时过线的首次可行行数与实例。子组列名只指成对越线的成员，实际换出的成员以完整重排为准。
- [逐对 47 行](source/limits47.csv) 和 [逐对 53 行](source/limits53.csv) 是第 39 项输出。输入、程序和结果的完整性清单存于根目录 SHA256SUMS.txt。
