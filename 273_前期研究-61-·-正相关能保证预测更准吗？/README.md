# 前期研究 61　·　正相关能保证预测更准吗？

[交互图](index.html)　·　[四页中文简报](output/pdf/nanobody_reporting_zh.pdf)　·　[研究全文](研究结果.md)　·　[来源](sources.md)　·　[数学证明](methods.md)

结论限定在论文均值与整篇留出均方误差。主分析中，即便所有允许补法都正相关，预测也可以更差。允许自由选择共同区间的位置时，能保证预测不变差的区间最宽约 8.6594 个百分点。这是数学敏感性结果。没有新增实测读数、临床主张或公开发布。

## 复核方式

解压到可写目录。使用普通 Python 3.11 或更新版本，在解压目录运行下行命令。只需标准库，不要启用优化选项。程序会重建五张结果表，覆盖解压目录内原有的同名表。

    python reproduce.py

所有主计算离线进行。[计划和后续补充](plan.md)区分了原计划和看到结果后增加的分析。原始计划初版的 SHA-256 为 `835ce4a56af29035ec04b7df6fb649b1f1d34d8d0836b7f05d5566877c4f433c`。最终版本包含两项探索性补充和求界前记录的判据。校验程序读取最终计划。使用未改动的解压文件复算，避免编辑器改写换行。

- [匿名输入](source/inputs.csv)为全部必需数字。分母和来源见[逐篇记录](sources.md)。
- [计算核心](bounds.py)、[区间求界](study.py)、[任意中心](width.py)、[已观察的覆盖](coverage.py)对应[方法推导](methods.md)。[直接逐折重拟合](direct.py)与[验算](verify.py)不调用外部程序或数据库。
- [99 组界限](limits.csv)中 slope 是论文间斜率，delta 是均方误差变化，rmse0 和 rmse1 分别是基线和直线的均方根误差。at_min、at_max 指 Δ 的极值点。它们并非两个 RMSE 分别的极值。interior 为达到最小 Δ 所用的内部坐标数，gap 为精确证书差。vertices 仅为该次的端点组合数。
- [半径分界](thresholds.csv)中 d_low 和 d_high 夹住最大 Δ 首次为零的半径，d_slope 是最小斜率为零的半径。[自由中心](width.csv)给出可行宽度和不可行宽度。两端验证应使用 center_exact 和 width_ok。[45 段对照](coverage.csv)按完整篇数从多到少列出，start 从 1 开始。[参照全距](observed_range.csv)给出完整观测范围下 Δ 的精确求界结果，表内显示十位小数。
- paired 仅用 88 个现有配对。partial 在这 15 篇中补齐 P10。primary 按整篇纳入 P27。raw 把原先 191 个空白全部留作未知。two 只补 P27 核对一致的两行。drop30 按 primary 去掉温度分类存疑的一篇。
- 如需从头重核输入，可另取[固定 JSON](https://raw.githubusercontent.com/Valdes-Tresanco-MS/NbThermo/f035d6266e247fa2dec8d7fc5135ba9519206604/src/app/dashboard/data/database.json)，运行下行命令。此步另行校验数据库合计和七篇来源标识，原文表 5 的合计须另查[原表](https://orbi.uliege.be/bitstream/2268/22269/1/Dumoulin_2002.pdf#page=11)。

    python check_source.py database.json

资料仅供本地审阅。研究辅助系统完成公开文献核对、计算、制图与起草。没有设定作者贡献或替用户发布。
