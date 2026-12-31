# 第 75 项　纳米抗体标记的双点识别与未知占位

[五页简报](output/pdf/nanobody_lattice_zh.pdf) · [离线交互](index.html) · [研究全文](研究结果.md)

简报第 1 页是 942 对核孔的门槛，第 2 至 4 页为同篇论文的标尺辅助复核，第 5 页为一组不能只靠删选对象解释的数值差异。离线交互图可查看全部 1,777 个标尺，支持切换判断标准。与第 74 项共用单细胞核孔数据。

## 复核方式

将包解压到空目录，在该目录用 Python 3.11 或以上运行 `python -B -S reproduce.py`。不要用 -O。只需标准库，不联网。会重写同名派生 CSV，并核查 [37 份方案及数表](source/frozen.md)。包的 SHA256SUMS.txt 另核对所有分发文件。不要先在表格软件中另存原 CSV。

- [初始方案](plan.md) · [分母与对齐补记](alignment.md) · [追加检验](supplement.md) · [核孔追加问题](return_plan.md)。时间顺序为本地记录，未作外部预注册。
- [来源与许可](sources.md) · [计算方法](methods.md) · [整数矩核查](moments.md)
- [原始分段](source/pores.csv) · [最容易反转时](tipping.csv) · [具体反例](witness.csv) · [最难反转时](ceiling.csv) · [每环配对及顺序](alignment_witness.csv)
- [标尺逐点](aligned.csv) · [逐对象](cases.csv) · [相同点数子集](equal.csv) · [按组](scores.csv) · [缺失界](missing.csv) · [分母](denominator.csv)

字母 A、B 在 n_A、n_B 等并排列中分别为 GA、G5M。sample 列 A 至 F 则是六组标尺。equalized 为等量保留的期望，equal_points 为两路本来就等点数的对象。距离为纳米。loss_gain 的正值有利于 G5M。first_zero_or_below 包含平局，first_below 只算严格反转。可用筛选条件 equalized、cyclic、sector、compatible 在 witness.csv 查到 351 项反例。

## 从公开原件复查

标准复算从包内导出的数值和参照参数开始，不重新下载原件。若需从头复查图 2，按[成员清单](source/members.csv)准备解压后的文件，保留相对路径或改成索引号加原扩展名。将源工作簿命名 m7.xlsx 放到同一原件目录。另需 NumPy、h5py 和 openpyxl。依次运行下列命令，将 `原件目录` 替换为相应路径。

    python source/extract.py 原件目录
    python source/validation_extract.py 原件目录
    python source/alternates.py 原件目录
    python source/moment_check.py 原件目录
    python -B -S reproduce.py

不同数值环境下若浮点末位或换行改变，字节校验可能失败，应先比较数值。图 3 的重建输入为第 74 项的 segments.csv，按原字节收入本包。包内不含原始显微文件、外部脚本、邮件或个人账户信息。
