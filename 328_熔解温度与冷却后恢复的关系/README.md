# 熔解温度与冷却后恢复的关系

[交互图](index.html)　[报告](研究结果.md)　[依据与证明](方法与复算.md)

本地解压后直接打开 index.html。默认显示骆驼科。缺失组的相关系数是试算假设，可拖动滑块观察全体 Pearson 相关的变化。用“让整体相关为零”查看临界点。数据只在本地计算，交互图离线可用。主问题与追加分析见 [plan.md](plan.md)、[additional.md](additional.md)、[coverage_plan.md](coverage_plan.md)、[group_plan.md](group_plan.md)。

## 三种核查

1. 只检查交付文件的内部一致性，在解压目录运行下列命令。Python 标准库即可。此步不能验证原始录入。

```text
python -B check.py
```

2. 从公开来源重建。首次获取需联网读取 GitHub 公开文件对象和 NIH 开放资料。程序不使用令牌，不执行网页代码。已有经校验的 inputs 目录时可省略 --fetch。重算会写入本目录同名结果，建议在副本执行。

```text
python -B read_public.py --fetch
python -B database.py
python -B papers.py
python -B refresh.py
python -B check.py
```

3. 独立算法验证。采用 Python 3.12.14，依赖版本见 [requirements.txt](requirements.txt)。已有对应库时可省略安装步骤。所有程序保留断言，勿加 -O。

```text
python -m pip install -r requirements.txt
python -B independent.py
```

## 附件说明

- [sources.json](sources.json) 列出来源、版本、校验值。[versions.json](versions.json) 为各版本汇总。原文图 1 和图 2 的数字经人工目视转录，脚本检查图像哈希，不做文字识别。
- [sensitivity.json](sensitivity.json) 为三种统计口径下的完整结果。source_table 依次列全有、部分有、全缺三组，每行依次为来源数、CD 温度数、复性率数。相关结果保留全精度。
- [bounds.csv](bounds.csv) 包含 12 种组合。fractional 代表分数权重下完全相同的复性分布，integer 代表有限行近似。lower 和 upper 是整体相关范围。missing_r_at_zero 表示使整体相关为零所需的缺失部分相关，秩口径的定义见推导。
- [controls.json](controls.json) 为两篇独立论文的相关读数和误差分析。cd、dsc 行内各有两对数，依次为温度与可逆性，各自记录中心数和 ± 幅度。缺少幅度用 null。CD 表中两项均未测的一行没有加入计算。
- [read_public.py](read_public.py)、[database.py](database.py)、[papers.py](papers.py)、[refresh.py](refresh.py) 用于溯源、统计、原表分析和交互图重建。[independent.py](independent.py) 与 [check.py](check.py) 用于验证。

原始网页资产、文献全文、数据库逐行记录均未随包分发。材料为 RuoyuLiu进行的研究复核，未经过外部实验验证或本稿真人审阅。保留本地，未公开。
