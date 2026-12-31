# 三列重复的曲线摘要工具

[结果](研究结果.md) · [离线交互图](index.html) · [四页简报](output/pdf/nanobody_variable_zh.pdf) · [证明一](profile.md) · [证明二](bounds.md) · [数据来源](sources.md)

打开 index.html 即可离线查看，所有计算结果均已保存在本目录。查看文件无需安装依赖。若要复算，先复制一份解压目录。在该副本中运行以下命令。此包供本地审阅，原论文及附件的许可单独适用。

## 只看三列摘要

[X8_input.json](X8_input.json) 为按横轴递增排序的六个位置，每行依次是 x 与三列读数。横轴在本例为 nM，正向已统一。允许十进制数和有理数字符串。三列在每个位置应有相同的身份和顺序，不能有缺格。不要自行把不同的重复视为同一列。Python 3.12 下从本目录运行，保持断言开启。

```text
python restore.py build X8_input.json 1 > my_exact.json
python restore.py restore example_X8.json
```

[restore.py](restore.py) 与 [compact.py](compact.py) 只用标准库。第一条输出旧格式及足以恢复 G 的附加内积，需要一个正整数固定指数，示例选 1。第二条从随包示例恢复 G 并写到标准输出。若重定向自制文件，请确保文本为 UTF-8。此工具假定各项精确，不能拿四舍五入后的旧报告直接使用。未返回列身份。

## 用有限位数代替精确内积

下列为实测环境，Python 3.12.14，python-flint 0.9.0，NumPy 2.5.4，SciPy 1.18.1。用现有环境或单独的虚拟环境安装这些包。源码也识别原工作区已有的依赖目录。报告和网页本身不联网。

```text
python -m pip install python-flint==0.9.0 numpy==2.5.4 scipy==1.18.1
python angle.py encode X8_input.json 12 my_angle.json
python angle.py query X8_12.json 24000 1.6
python angle.py solve X8_12.json
```

[angle.py](angle.py) 的 encode 只新建目标文件，不覆盖已有文件。位数支持 2 到 24，记录横轴、均值、样本方差和相对角度编号。至少三行，横轴严格递增且为正。共线分支直接判别，其余需能认证最近格。原始测量如需改变方向请在编码前统一。保留方向的摘要不可替代原始数据存档。

query 以 K 和 h 为参数，输出中心残差平方和、统一上界及带舍入误差的球区间。方括号内的 ± 部分是数值包含半径。solve 固定 h∈[1,2]，仅从 [X8_12.json](X8_12.json) 求最优 K 的外包。无需原始工作簿或其余 JSON。K 下端为 0 或上端为 null 表示仍含该极限。positive 为真假标志，真表示可保证三个幅度都沿正方向，假表示未给出该保证。cap 为真表示达到节点预算，未检查的框仍保留。示例单独解码结果约 [24212.489,24221.758] nM。批量运行 X8 用更细的终止尺度，因此范围稍窄。若所有读数全相等，所有 K 与 h 都同样好。

## 全部重算

```text
python rerun.py
```

[rerun.py](rerun.py) 在 tmp 内创建独立临时目录，从七份原表和源程序重新生成 22 个输出，逐文件比对，成功后写入 [run_check.json](run_check.json)。使用本机多进程，最多 8 个批量工作进程，另有并行复核工作。在不同计算库或平台上，数值优化的末位差异可能使字节比对失败。需检查差异来源，不能直接忽略失败。请勿启用 Python 的 -O 优化。严谨性来自证明和球区间验证，数值优化不承担全局求解保证。

- [计划](plan.md)、[放宽指数范围](extra_plan.md)及[追加诊断](followup.md)区分主问题与追加问题。[外部表清单](external_plan.md)是第 33 项时的记录。
- [reader.py](reader.py) 和 [external.py](external.py) 核对文件哈希并提取数值，输出 [panels.json](panels.json) 与 [external.json](external.json)。还保留前次的列核查。三列筛选见 restore.py 的 data。
- [recovery.csv](recovery.csv) 为旧摘要的分支计数与精确重建。[branches.py](branches.py) 和 [branch_bounds.py](branch_bounds.py) 计算 X8 的 16 个分支。浏览 CSV 请将 branch 列作为文本导入，保留前导零。
- [seeds.py](seeds.py) 搜索数值见证。[globalfit.py](globalfit.py) 完成区间求界，[campaign.py](campaign.py) 产生 [certificates.csv](certificates.csv) 与 [certificates.json](certificates.json)。raw 为原列，common 为共同幅度，数字为每个方向的位数。量化批次采用原列数值点加速。见证只需在可行域中，结果包含所有相容表，单独解码不使用原列。one_percent 为首次是否达到 1% 目标，pos 为正向充分条件，cap 为是否触及节点预算。X 组 K 为 nM，其他组沿用提取后的单位。
- [wide.py](wide.py) 与 [wide.json](wide.json) 涵盖放宽指数的六个检验。[diagnosis.py](diagnosis.py) 和 [diagnosis.json](diagnosis.json) 包含 Kc3、Kb3 的符号判别和 X7、U3 的 8 位追加核查。追加不修改主运行表。
- [validate.py](validate.py) 用完整设计矩阵核验两种模型，另检验三档量化、去重、零行及独立摘要。见 [precision.csv](precision.csv) 与 [validation.json](validation.json)。SHA256SUMS.txt 记录包内其余文件的校验值。
