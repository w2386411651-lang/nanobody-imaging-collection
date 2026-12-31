# 纳米抗体前期研究 54　·　信号与表观亲和力

[离线交互图](index.html)　[四页 PDF](output/pdf/nanobody_concordance_zh.pdf)　[中文报告](研究结果.md)　[原始来源](sources.md)　[分析顺序](plan.md)

只查看报告时无需安装软件。交互图在浏览器本地运行，可切换第一篇的误差范围、第二篇的测量口径，或查看缺失记录对总分的影响。外部论文链接需要联网。未公开发布。

## 复核方式

解压到新目录，用 Python 3.11 或更新版本，执行 `python reproduce.py`。使用标准库，不联网，不使用关闭断言的优化模式。程序在当前研究目录中重新生成结果 CSV，最后与 SHA256SUMS.txt 的原始指纹逐一比较。若仅想检查现有结果，执行 `python verify.py`。不要在复算前用电子表格软件覆盖原 CSV，避免改变小数或编码。

[原始资料](sources.md)列有工作簿和开放文章的链接与校验值。为避免另行分发原论文，包内只含所需数字和匿名索引，不含原件。可在本目录执行下列可选复核，重新生成 source 下两份数据。

- 将图 1A、1C 两个工作簿按原文件名存于同一目录，运行 `python extract.py 目录路径`。工作簿归档标记保留原样，正式图 F9 的差异另在 detection.csv 中按 text_NBD 检查。
- 使用 PMC4272012.1.xml 原文件，运行 `python extract_external.py XML文件路径`。脚注单独处理，未测值保留 nd。程序按哈希核对原件，只读表 1 的匿名数值列。

## 结果表与字段

- [observations.csv](source/observations.csv) 通过 plate_row 和 table_cell 对应两份工作簿。status 为 value（同条件定量）、other（仅在更换处理后有值）、approx（约数）、NBD 或 NM。kd、kd_sd、kd_round、sd_round 均为 nM，后两者表示半个末位。计算时分数字符串按有理数读取。I 和 II 不合并。
- [observed.csv](observed.csv) 为点值，subtract=1 时用本行信号减对照。adjacent=1 时仅比较按该信号排序的相邻编号。II_approx 包含第二条件近似值，[leave.csv](leave.csv) 是逐一移去后的频数，[detection.csv](detection.csv) 中 higher 表示可量化组信号更高，bottom_score 假定其他组处于较弱端并列。[missing.csv](missing.csv) 允许缺失项自由排序，另见[证明](missing.md)。
- [majority.csv](majority.csv) 的 mean_direction 为 −1 时均值反向。both_majority、both_paired 和 both_unanimous 对应两项读数各自至少五胜、任意三次配对至少两胜、九次全部胜。[逐对证明](triplicate_proof.md)与 [triplicate.py](triplicate.py) 沿用第 53 项。
- [intervals.csv](intervals.csv)、[histogram.csv](histogram.csv) 和 [breakpoint.csv](breakpoint.csv) 使用同一组共用取值。sample、population 表示三次值中任意一个的最大可能偏离。remove 是消除冲突最少需移去的组数，sets 是最大可保留子集的个数。strict 要求两轴均无并列，weak 允许各轴并列。
- [signal.csv](source/signal.csv) 中标准测法和脚注测法分列。signal1、signal2 代表两种不同背景的信噪比。[signal_summary.csv](signal_summary.csv) 列出所有点值口径，remove 仅表示消除方向相反的关系。对应的 [conditional.csv](conditional.csv) 是按总逆序数分层的数学参照。按信号排序的相邻比较出现平局时，以 adjacent_inv_min、adjacent_inv_max 报告拆开后的两个极端。
- [context.csv](context.csv) 分离测量方法和跨背景匹配行。[transition.csv](transition.csv) 的 −1、0、1 表示反向、平局、同向。[subsets.csv](subsets.csv) 为全部子集的得分频数，[jackknife.csv](jackknife.csv) 为逐一移除后的得分差。need_to_match 是假设没有新增平局时，未定比较为追平或超过第一背景所需的最少同向对数。若允许平局，合并测法时需要 248.5 分，不能将 249 解释为任何情况下都要有 249 对严格同向。
- [rounding.csv](rounding.csv) 给出允许末位舍入后的得分，delta 是第一背景减第二背景。[rounded_support.csv](rounded_support.csv) 是其可达集合。[sharing.csv](sharing.csv) 的 second_minus_first 以第二背景全表减第一背景，符号与前述 delta 相反。attain_both 确认第一背景最低子集和第二背景已记录组最高分可用同一套亲和力数值实现。[footrule.csv](footrule.csv) 比较间接估计与直接极值。
 
[数学方法](methods.md)包含区间次序、缺测、相邻与舍入的算法说明。程序里独立实现了两套主表排序计数、两种缺测极值算法、两套子集分布计算。组合数量不能看作概率。独立程序检查不等同于独立实验复现。
