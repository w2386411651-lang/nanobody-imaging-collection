# 第 38 项　纳米抗体热转变温度的跨表排序

[离线交互图](index.html)　[中文简报](output/pdf/nanobody_transfer_zh.pdf)　[报告](研究结果.md)　[数学复核](proof.md)　[文献和数据出处](sources.md)

本地审阅版，2026 年 12 月 29 日。合辑内目录为 38_transfer。所有计算都是档案分析。编号用于核查，不能作为样品选用建议。源数据遵循原发布方的许可。

## 首选复核流程

使用正常启用断言的 Python 3.12，在本目录执行。下列步骤仅需标准库。信号的全量区间复核需要一到数分钟。结果表会在本目录再生成，建议解压到单独目录。

~~~text
python -B check_rank.py
python -B rank.py
python -B negative.py
python -B verify.py
python -B summary.py
~~~

- check_rank.py 读取 source/other.json 和 rank_proofs.json，用实际调整后的两列数以及冲突链核实 64 处精确界限，另查 3 份改坏的证明和共同排名最坏至少错 45 对的构造。rank.py 重建全部界限与逐一剔除结果，也做 400 个小规模随机测试。轻量压缩包只需运行这两个程序。
- verify.py 只依赖已固定的 source/observations.json、source/raw.json 和 proofs 内的 306 份证明。逐一复核可行参数与连续尺度的排除区间。negative.py 用一份真实证明作正对照，再要求 5 种破坏全部被拦截。核验器检查摘要与证明逻辑，不运行优化。复核通过仅针对固定十进制输入。
- summary.py 读取 checked.csv 以及两份十进制输入，重新穷举全部重排。原配对为 123456，指定交换为 523416。第一列代号 S2 表示绘图参照，NM 表示基准表，NB 表示数据库快照。paper 为表列复测温度，local 是自动窗，all 是完整温区，reported 以表列复测温度为窗口中心再联合拟合。
- temp_all.csv 为 12 项温度比较。temp_swap.csv 记录指定交换。rows.csv 为 54 个对角组合。signals.csv 汇总三种参照、三种窗口、最大与均值两种指标，另列只限窗内的结果。only_inside 为 1 且 original_in 为 0 时，原配对在该子分析中不可用，列出的偏差是供核查的外推基线。permutations.csv 为 12,960 行完整信号重排比较。lt、eq、gt、na 分别表示小于、等于、大于原配对和未判定。one_def 和 one_pos 为 1% 测试可确定与可能的分配数。信号表以百分数和百分点展示，checked.csv 是无量纲小数。
- 所有小数表为展示用途，精确计算依赖相应原始十进制及证明文件。rank_proofs.json 的行号从 source/other.json 中状态为 ok 的第一项起按零编号。半径和调整后的数用 0.005°C 为单位。source/other.json 各字段为 640 表数据行号、快照 ID、基准温度、快照温度及状态。excluded 行不参与统计，状态标作 no_ID 或 missing。

## 从来源重新提取及重新求解

在副本中操作。提取需要 NumPy 和 openpyxl。求解需要 NumPy 和 SciPy。Windows 本机环境为 NumPy 2.5.4、SciPy 1.18.1、openpyxl 3.1.5。原始档案不随包分发。将[出处](sources.md)所列 Prom_2deg_Patricks.xlsx、patrick_ratio_fitting.csv、dataset_640.csv、NbThermo_database.json 和用于版本检查的 database.json 放在输入目录，另从合辑第 36 项 source 中取 numeric.npz 做重叠核对。运行 python -B extract.py 输入目录。源文件摘要不符时停止。第 36 项仅用于查重。

在新的计算副本中执行 reference.py 会重建归一化输入和 H₀。只用于核查时不要覆盖随附数据。浮点环境会影响参考拟合及摘要。cost.py 默认跳过已有证明，重算时从空 proofs 目录开始。第一轮的容许界宽为 0.00008。运行 verify.py、summary.py 后，refine.py 根据第一轮 19 个未判定的比较，选择 95 个组合加密。94 个可将宽度降至 0.000003，第 5 行自动窗的 55.1°C 目标一次加密失败，保留第一轮后改试 0.00001 成功。在交互解释器执行 from cost import make 后调用 make((13,55.1,1e-5)) 即可重复这一补算。最后再运行 verify.py 和 summary.py。所有原配对与竞争配对间的方向或严格并列均已判清。首轮数值搜索中出现过求解器警告，单点搜索失败不当作不可行证明。所有采用结果均重新通过不使用求解器的连续区间检查。不同环境生成的可行系数、区间细分及界宽可能略有差别。

SHA256SUMS.txt 记录除清单自身外的包内文件。交互图内嵌结果快照，重新生成数据后不会自动改图。没有外部脚本、联网提交或序列信息。
