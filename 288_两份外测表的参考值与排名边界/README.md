# 两份外测表的参考值与排名边界

先看[离线交互图](index.html)或[四页中文简报](output/pdf/nanobody_trace_zh.pdf)。完整材料包括[研究结果](研究结果.md)、[数学核验](proof.md)、[出处与相关工作](sources.md)以及[分析计划和事后扩展记录](plan.md)。

## 离线复算

在解压目录工作，用 Python 3.12 执行以下命令。只需标准库，无网络请求。保留断言，勿加 -O。第一条依据匿名统计量重新计算，不调用主分析。其余命令按原算法重新计算并比对结果文件，不写入。methods.py 包含第二种核验方法，另外运行 check_methods.py 可直接在屏幕打印 8 种情境及证据行号。

```
python -B verify.py
python -B audit.py
python -B bounds.py
python -B radius.py
python -B joint.py
python -B methods.py
```

- [distances.csv](distances.csv)是与汇编的距离，最右两列单位为 °C。阈值 t005、t01、t05、t1 分别为 0.05、0.1、0.5、1。delta83 在 catalog59 层只有 51 个共同编号可比较，其余缺失。
- [scores.csv](scores.csv)给出全部预定评分。baseline 是原表，core45、same51 和 catalog59 各保留 118 行，仅替换指定参考值。rest 是剔除所有 59 个可追溯编号后保留的 59 行。
- [thresholds.csv](thresholds.csv)给出严格反向的最少行数、一个见证、同来源整组切换的结果。无解时最小数量留空。[switches.csv](switches.csv)的 1、0、−1 分别表示 NBsTem_Tm 占优、相等、对方占优。[necessary.csv](necessary.csv)只在反向组合存在时标记必要来源。[leave_one.csv](leave_one.csv)每次令一个来源保留原值，未删行。
- [bounds.csv](bounds.csv)给出可达下界、两列得分、变动数和 Tm-118 数据行号，末列为检验式的零斜率个数。[radius.csv](radius.csv)给出区间每端最小外延量的数值包围。整数格单位 10⁻¹³ °C，最后两列是便于复算的一正一负情境。
- [joint.csv](joint.csv)核验同一组参考值上的三项差值。upper_rows 中按 Tm-118 行号取扩展后的上端，其余允许变动的行取下端。lo 和 hi 是相关临界半径两侧的相邻整数格，example 是两种演示半径。差值的精确符号单列保存。
- [methods.csv](methods.csv)是另一个 64 行排序问题的分组检查。末两列是原 83 行文件中的数据行号。旧 144 份名单仅用于本题，也保存在 source 内。除第一行外皆为假设分组。
- [trace.csv](source/trace.csv)以汇编编号的行序为主键，保留两份测试资料和前期对应的行号。delta83、delta118 是各表值减汇编值。delta_raw 是原始录入表减处理表。tier 为 core、id、different、only118、only83，依次表示核心、仅共同编号、旧对应来源冲突、只有 118 和只有 83。空白不作零。所有数据行从 1 起计。
- [moments.json](source/moments.json)含整表及互补组的计数、参考和与平方和。每个预测列依次给出和、平方和、与参考的乘积和、绝对误差和、平方误差和。温度按 10¹³ 放大，二次项按 10²⁶ 放大。[changes.csv](source/changes.csv)给出替换单行带来的各统计量增量。部分数值可从增量逆算，未提供任何分子输入。使用整数或高精度小数，普通电子表格另存可能丢失精度。

## 从上游文件复查

完整包包含原始提取程序。原始文件不随包分发，出处和链接见 [sources.md](sources.md)。另需 openpyxl。把 paper_results.zip、4118376.xml 和 5466252.xml 放入 raw 目录，把补充工作簿和 83 行外测表以 acs_61202867.xlsx 和 NanoMelt_83_external_dataset.csv 的名称放入 archive/inputs。文件内容须与提取程序内的散列匹配。可执行以下检查。

```
python -B check_raw.py raw archive
```

若另有前期固化的 archive/provenance/table_check.json，将同时校验其散列和 46 个行号对应。无该文件时读取随附 source/prior.csv，并仍从工作簿重查相等组。旧行号是本次给定条件，程序没有重新比对分子。第 45 项的 83 行名次、来源和选择标志沿用旧包，重新核对了测法字段和参考值顺序。本地完整核验使用了固化文件。

本地审阅。未经新的人工审阅或独立实验验证，未对外发布。
