# 复核包说明

2026 年 12 月 28 日。前期研究第 32 项。所有成果仅供本地审阅，由用户自行决定是否发布。源工作簿及补图的作者、许可和再分发条件见[原始出处](sources.md)。个人审阅包包含原件，未为第三方材料另行授予任何权利。

从 [index.html](index.html) 打开离线交互图，或阅读[四页 PDF](output/pdf/nanobody_exponent_zh.pdf)。详见[完整报告](研究结果.md)、[证明](theorem.md)、[数值方法](method.md)、[初始计划](plan.md)、[追加问题](extra_plan.md)。

## 运行

解压后进入本文件所在目录。标准库复核在 Python 3.12.14 测试通过，不需要联网。保留断言，不使用优化模式。以下命令在新临时目录复算，并与随包结果比较字节。请确保本目录可写。

```text
python -B rerun.py --quick
```

该命令基于六份带 SHA-256 的原表重算 13 份输出。零点分析和合成反例也在内。完整检查另用 NumPy 2.5.4、SciPy 1.18.1，执行下列命令重算 15 份。完整成功后更新 [run_check.json](run_check.json)。不同平台或版本的浮点优化末位可能不同，字节检查会报告差异。

```text
python -B rerun.py
```

## 查一项结果

- [audit.csv](audit.csv) 各行一套条件。h1、h2 和 continuous 三列的三位码从左到右代表至少一种排列、原列、所有排列。1 为有解，0 为无解。000 表示没有任何排列能通过，导入时需按文本保留前导零。disjoint_rows 是误差带无交集的原表行号。最后三列的 1 表明端点中至少一个给出 K 无有限上界的见证，0 只说明未从端点检出。
- [reader.py](reader.py) 校验原表并读取单元格的十进制文本。[panels.json](panels.json) 的每行依次为横轴、原工作表行号、已按 sign 统一方向的读数。三份附属 CSV 及 [relations.json](relations.json) 留作上项数据完整性对照。
- [cert.py](cert.py) 对全部设置进行连续存在性判断。[tally.py](tally.py) 核查四套部分可行设置的精确计数和一组四行矛盾。[focus.py](focus.py) 核查重点数据的半高点外界和指数边界。[grid.py](grid.py) 复算网页中的图形数据。[margin.py](margin.py) 放宽容差。[zero.py](zero.py) 单独检验基线。[examples.py](examples.py) 使用独立的合成数值。
- [alt_profile.py](alt_profile.py) 为第二套浮点数值实现。[verify.py](verify.py) 对照 [previous.json](previous.json) 存档的前项 234 个固定指数设置，不从旧结果推导新分类。[checks.json](checks.json) 给出一致性指标。此包没有新增作者说明、仪器记录或独立实验验证。
- 文件 SHA256SUMS.txt 包含除清单自身之外的全部包内文件摘要。网页读数内嵌在本地页面中，无远程脚本或上传操作。
