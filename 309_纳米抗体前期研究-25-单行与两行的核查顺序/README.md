# 纳米抗体前期研究 25　单行与两行的核查顺序

完整解压后打开 [index.html](index.html)。默认曲线为主表 T27 第 1 实验块 B。第二页可以切换数据处理、模型、实验块和曲线，展开每行计算值。对整条记录不作任何删除。网页不依赖网络或远程程序。

[四页简报](output/pdf/nanobody_joint_zh.pdf)　[完整结果](研究结果.md)　[逐组数字](overview.csv)　[数学证明](prior.md)

## 文件对应

- [主表原件](source/41467_2019_10714_MOESM4_ESM.xlsx)与[单元格](source/cells.json)对应[原始读数](source/cftr.json)。见[主表规则](cftr_plan.md)。源表 © Sigoillot 等 2019，文章标明 CC BY 4.0。原始资料另见[期刊检索与授权标注](journal_screen.md)、[热泳数据与授权标注](repo_screen.md)。4 份原件按原始字节保存，分析另列。合辑是供用户复核的本地副本，未授权或执行对外分发。
- [旧资料的冻结输入](source/earlier.json)与 23_mixture/raw.json 一致，只取其中非 G 的 13 组。合辑含此前原表。在单项包内使用冻结数据复核旧组，原表读取历史见合辑第 23 项。
- [主计划](plan.md) · [两步代价](paths_plan.md) · [事后取整检验](resolution_plan.md)。主表 B 与 C 是两个检测对象，不是固定的 Excel 列字母。表内序号均从 1 开始。程序和证书索引使用各系列按浓度升序排列后的零基行号。
- [统计总览](summary.json)与[证明界限](estimates.json)。main 为主表，extra 为同文其余非重复曲线，journal、shen 是两篇期刊的流式资料，repo 为 B09，old 为已见表。raw、mean、base 分别表示原始区间、双孔均值、限制截距非负。mix 为任意固定非负混合，single 为纯单条。
- proof 目录下每个系列用空字符串、单个序号或逗号分隔的一对序号表示暂不约束的行。lo 和 hi 为下界和上界。upper 形式为 base 加各项响应，terms 每项依次为 K 和振幅，inf 表示线性项。weights 是与保留行对应的下界权重，零下界无需权重。下界核查不需要数值拟合库。
- [总校验](audit.json) · [来源复读](source_audit.json) · [取整核验](resolution.json) · [破坏测试](stress.json) · [新旧副本比对](run_check.json)。显示值为便于阅读的小数，状态按有理数界判定。表中列出可能最优的候选，界相交不等于已经证明精确并列。

## 本地复核

在解压目录运行。使用 Python 3.12.14，保留断言。仅使用标准库便可验证已有数值证书、分类、取整保证和十个故意破坏证书的测试。运行时会重写同名检查输出。

```text
python -B audit.py
python -B resolution.py
python -B stress.py
```

要从 4 份新增原始工作簿重新提取，并对照本地已保存的 13 组旧资料，需 openpyxl 3.1.5。以下命令在临时副本中工作。第一条只进行来源复读和已有上下界核验。第二条额外使用 NumPy 2.5.4 和 SciPy 1.18.1，重新搜索全部参数并比对。无需联网，要求目录可写。

```text
python -B rebuild.py
python -B rebuild.py --full
```

完整数值重算还自动执行分数线性方程修正、全正轴检查和边界细化。初始搜索有 100 个下界方向需要修复。详见[修正记录](repairs.json)及[进一步收紧数](refined.json)。不同平台的浮点搜索可能生成不同但同样有效的构造。对复算中发现的任何差异应重新运行精确核验，不应盲目接受。

本机已经从临时副本完整重建。23 个核心 JSON 输出与打包文件逐一比较，见 run_check.json。下列三条命令另外重建辅助核验、汇总与网页。打印简报使用网页默认状态、A4、打开背景图形、关闭浏览器页眉页脚。PDF 不属于数值重算结果。

```text
python -B stress.py
python -B summarize.py
python -B build.py
```

[交互用逐条数据](display.json)对应 214 种显示组合。这包括同一批数据的多种处理方式，不能用作实验样本量。模型、极差和核查顺序的分析只针对这批公开体外数值。程序复核使用相同原表，尚无外部复现和新测量。没有代为确认作者、投稿或外发。
