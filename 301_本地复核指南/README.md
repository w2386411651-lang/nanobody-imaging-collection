# 本地复核指南

[网页](index.html)含可选择细节的离线图，选择行序可核查单行交换。另有[四页 PDF](output/pdf/nanobody_summaries_zh.pdf)、[完整中文报告](研究结果.md)、[摘要定理](profile.md)、[连续界与计数方法](method.md)、[原始资料](sources.md)。未经外部评审。原件按各自来源条款保存，个人复核包没有为第三方材料另行授权。

## 最小复核

在副本中解压，进入本文件所在目录。以下检查只用 Python 标准库，在 3.12.14 验证。运行时保留断言，勿用优化模式。它从新表重读 X8，重建导数和各行的约束，核查两个指数、所有标号排列与全部相容实数表的边界、正幅度和连续最优点。另检查两候选判定的已存整数矩阵和证书。完整重建这些矩阵需运行全部复算。

```text
python -B recheck.py
```

## 单文件摘要工具

[compact.py](compact.py) 仅依赖 Python 标准库。输入见 [example.json](example.json)，每行依次是正横轴和按真实重复身份对齐的读数。每行长度相同，至少两行两列重复，横轴互异。接受十进制或分数字符串。精确实现支持正整数指数，公式本身不限制为整数。生成文件必须与原表、脚本使用不同名称。下面用 R4D1 的 h=1 生成一份新摘要，与附带的 [compressed.json](compressed.json) 对照，并在原轴 20 pM 处查询。

```text
python -B compact.py build example.json 1 ../my_summary.json
python -B compact.py query ../my_summary.json 20
```

输出的 common_rss 是所有列使用同一曲线的逐项平方残差，individual_rss 是共享半高点、基线与指数且各列独立实数幅度的平方残差。baseline 与 average_amplitude 是对应共同基线和平均幅度。K 为查询值，工具不自动寻找最优点。不能从已丢失配对的普通摘要补出额外内积，也不提供隐私保障。便于审查的分数字符串不一定比原始表更短。

## 全量复算

复算环境为 Python 3.12.14、NumPy 2.5.4、SciPy 1.18.1。先保留一份干净副本。下列命令在新临时目录从七份原表开始运行，检查 27 份输出逐字节一致。成功后更新 [run_check.json](run_check.json)。不同优化库、平台或处理器的数值候选可能出现末位差异。请在原始解压目录中执行，勿在该目录新增其他 JSON 或 CSV 后再跑。另建示例的 my_summary.json 时请用其他目录保存。

```text
python -B rerun.py
```

- [reader.py](reader.py) 是沿用的原表提取，保留前项的重复矩阵与原始计算列核查。第 33 项的开发材料是其中 63 个块，另 3 个 T27 块不用于本项拟合。[external.py](external.py) 提取第七份表。
- [verify.py](verify.py) 展开多项式并以全表正规方程对照摘要工具。[survey.py](survey.py) 为单行交换浮点初筛，eligible 是原列与交换后都达到筛选条件的次数。空白表示筛选未入选，不代表数学不可行。
- [pair.py](pair.py) 给出有向界形成的整数矩阵。[decide.py](decide.py) 计算证书。[comparisons.csv](comparisons.csv) 中 left、right 是平方和较小的候选，both 是可翻转。positive_guaranteed 是覆盖两种候选与全部完成表的充分条件。0 表示未能作该保证。两列 delta 是右减左除以正横轴读数全距的平方。X 组的 K 列按 nM，其他保持原表数值。
- [optimum.py](optimum.py) 给出指定原列、单行交换和共同曲线的全局最优性证书。[oracle.py](oracle.py) 与 [limits.py](limits.py) 计算 X8 连续界。[independent.py](independent.py) 从完整矩阵直接拟合复查。bounds、examples 文件中 X8、X9 等 K 以 nM 表示，报告换算为 µM。
- [robust.py](robust.py) 与 [cert.py](cert.py) 处理沿用的逐格误差带，见[上项证明](theorem.md)。[初始计划](plan.md)、[筛选](selection.md)、[附加问题](extra.md)、[独立数据登记](external_plan.md)与[范围分析](extension.md)说明事前与事后的区别。
- 压缩包 SHA256SUMS.txt 列出其他全部文件的校验值。网页不需远程脚本。未向他人发送或公开上传。
