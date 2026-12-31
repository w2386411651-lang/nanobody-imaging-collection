# 第 50 项　历史版本与跨文献排名

请从[交互图](index.html)或[四页 PDF](output/pdf/nanobody_studyshift_zh.pdf)开始。[中文报告](研究结果.md)解释旧简报的适用范围、数据来源和所有主要结论。[分析记录](plan.md)区分先提出的问题与看过结果后追加的检查。

## 不联网复算

在单项完整包或精简包的根目录使用 Python 3.12。全部统计和验证只依赖标准库，保持断言开启。以下命令按顺序运行，已在 Windows 下复核。

```
python -B study.py
python -B partitions.py
python -B method.py
python -B summary.py
python -B overlap.py
python -B verify.py
```

最后一步会重新计算三类分组及独立检验，并按 SHA256SUMS.txt 验证各文件。重新计算覆盖同名汇总表，建议在解压副本中执行。交互页面已内嵌固定数据，支持离线查看。修改输入不会自动重制页面或简报。

## 读表约定

- 83 行匿名表 first、final、printed、jan、july 依次表示 NBsTem_Tm 早期表、正式表、原表 NanoMelt 对照、2025 年 1 月日志及 2026 年 7 月日志。来源编码见 [sources.csv](source/sources.csv)。6 行的 TEMPRO_original 与正式 S11 的对照一致。
- scores.csv 中 all 包括全部 83 条，doi 是有 DOI 的 70 条，multi 为多行组，morepairs 排除只有 1 对的组，singles 是单行组。other12 去掉 10.1101 两个引用，extra 为缺 DOI 的 13 条，joined 将 13 条放在一个新组，distinct 将其分为 13 个新组。row 为逐行等权，group 为逐组等权。center 与 within 加总为 MSE。
- 比较表和范围表一律使用左列减右列。误差差值为正说明右列更好，排序差为正说明左列更好。单位依次为 °C、°C² 或比例。
- partitions.csv 含分数形式的精确边界。attachment.csv 与 method.csv 同时按新增组数和并入条数列出结果。ranges.csv 汇总场景，by_attachment.csv 只按并入条数汇总。low_round 和 high_round 是允许各预测独立浮动 ±0.005 °C 后的外界，参考值不变。
- lab 只拆分 7 条组。separate 允许同标签内部任意拆分。new 将 13 条任意分为全新来源。attach 还允许并到 14 篇。method 只接受方法相同的合并。method_label 另要求同一组内不能出现两类不同的缺 DOI 标签。全部情形只作统计敏感性检查。
- overlap.csv 中 linked 和 unlinked 按第 49 项保留的行号对应状态分层，clean_groups 整组排除任何出现过对应记录的来源。没有给未知来源指认身份。

## 核对原始档案

完整包中的 [extract.py](extract.py) 为单独的可选检查，需要 openpyxl 与[版本清单](sources.md)所列第三方档案，参数为档案目录。该步骤重建 scores83、scores6 和 sources，不重建上项继承的 links83。精简包直接提供全部四个匿名输入。历史数值可复算，模型输入等同性、生成原因、外部独立性与未来效果未获确认。仅供私人审阅。
