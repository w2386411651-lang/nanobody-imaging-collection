# 纳米抗体体外读数的逐行核查

解压后打开 [交互图](index.html)，用两个按钮切换原表配对和模拟补录。图、[报告](研究结果.md)、[证据](证据与复算.md)、[匿名表](trace.csv)及[统计汇总](summary.json)都可离线阅读。无须运行程序即可查看。

## 内部核查

在本文件所在的目录运行下列命令，使用 Python 3.10 或更新版。

    python -B check.py

只需标准库。它核对交付文件的散列值、六行对应、两列联合分布、删一行结果和平均绝对误差界限。它不能单独验证外部来源。不要用 -O 关闭断言。

## 从原始资料重新核对

源资料未装入压缩包。完整工作目录的 inputs 里已经缓存 19 个文件。主程序需要 pypdf，交叉核查另需 pdfplumber、numpy 和 pandas。完整核查使用 Python 3.12.14，依赖版本见 [requirements.txt](requirements.txt)。

    python -B audit.py
    python -B crosscheck.py

没有本地缓存时，可在有网络的环境先安装依赖，再请求公开资料。下载只读取 [sources.json](sources.json) 指明的论文与固定版本文件，历史网页资源另可从对应的 GitHub 文件对象取回。程序在每个文件通过 SHA-256 校验后才写入 inputs。若镜像暂时不可用，可从本地原工作目录复制同名缓存。不要用未核实的最新版覆盖固定输入。公开网页可用性可能变化。

    python -m pip install -r requirements.txt
    python -B audit.py --fetch
    python -B crosscheck.py

默认命令只核对结果，不覆盖交付文件。若需要在另存的副本中生成汇总，可用 python -B audit.py --write。重新生成后建议另存新版本校验清单。程序不执行下载的网页或笔记本代码。分析只利用公开标识、统计读数和出处，未提取或输出序列，未训练模型。

## 如何读汇总

- trace.csv 按数据库行序排列。source_row_by_name 为按名称对应的原文行号。db_tm 与 paper_tm 均为 °C，db_kd 与 paper_kd 均为 nM。最后两列是 640 条表的公开温度及保留等权平均的试算温度。
- summary.json 的 cohort 给出原始、补两行、补三行、整组六行和只按名补值五种情景。without_519 另排除一条疑似方法不一致的记录。loo 依次给出删一来源的最小值、中位数与最大值。full_range 为指定缺失分布下的全体相关范围。required_missing 为让全体相关为零的缺失组相关。
- scores 的 common 与 all 分别统计 56 和 64 列。delta 为每列试算减原始评分后的最小值、中位数与最大值。单位 °C。same_denominator_bound 只适用于相同分母下的标签替换。drop519 场景与原 640 条的变化还包含删行影响。
- [初始问题](plan.md)、[发现异常后的补充问题](linkage.md)与[情景方案](scenarios.md)保留分析顺序。报告中的 191 条缺失来源分流包含人工核查，程序能复算计数，无法自动确认每篇原文是否完整可得。

本地审阅材料。内容
