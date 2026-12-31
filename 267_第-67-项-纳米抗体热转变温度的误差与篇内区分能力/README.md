# 第 67 项　纳米抗体热转变温度的误差与篇内区分能力

[中文全文](研究结果.md) · [四页简报](output/pdf/nanobody_transportscore_zh.pdf) · [交互图](index.html)

## 复核方式

先解压到新文件夹。保留 source 子目录。在解压目录运行 `python -B reproduce.py`。Python 3.11 以上标准库即可，无需联网或安装其他软件。请勿开启 -O。程序刷新当前目录的结果表，再比对 [29 份冻结校验值](source/frozen.md)。不会修改输入表或计划。使用其他版本解释器时，随机打乱实现或浮点末位的差异可能使字节校验不同，届时需要对照结果表。压缩包内 SHA256SUMS.txt 另含各文件的校验值。复算覆盖数值分析，第三方原始文件的提取过程和排版不在离线运行范围。

[原计划](plan.md) 先保存了问题和判断规则。[三项分解](extension.md)、[测法分解](nested_plan.md)、[内部资料补充](control_plan.md)和[同分解释](order_plan.md)依次说明看到哪些结果后追加了什么。以 [来源](sources.md) 及 [数学说明](methods.md) 为准。

## 数值表索引

- [单列](singles.csv)、[两项分解](comparisons.csv)、[分篇](groups.csv) 及 [方向](directions.csv)。gain 为 before 减 after。hold_order 保留之前次序，hold_values 保留之前的数值。p 与 q 分别是早期数值下与后期数值下的次序收益，lo 和 hi 表示并列的两个极端。order 在单列表表示方向命中率，在两项分解中表示次序收益。行权重与对权重不同。
- [三项](attribution.csv)、[状态](states.csv)、[路径](paths.csv) 与 [重分组](partition.csv)。[四项](nested.csv)、[状态](nested_states.csv)、[路径](nested_paths.csv) 及 [按测法](method.csv)。各项正值代表降低 MAE。all 为全路径，MP_block 与 PR_block 分别限制两个字母相邻。主集统一用 main，删一篇用 omit，删一测法用 without，预印本引文排除用 no_preprints。linked 与 no_link 只描述另一份名单。
- [全局错配](reference.csv)、[逐篇端点](matching.csv)、[精确频数](histogram.csv)。identity 表示没有原行保留，value 表示每行数值均改变。ge 和 permutations 的整数超过常用电子表格有效位，请用文本阅读。逐篇总和按百分之一摄氏度记，最终均值用摄氏度。
- [改动下限](limits.csv)、[惩罚匹配](duals.csv)。前者的 minimum_units 与 target_units 同除 denominator 得到 °C。跨篇只需检查到 3 条。
- [同折分组](blocks.csv)、[各折](folds.csv)、[各轮](repeats.csv)、[三轮均值](control.csv)。doi、extended、all619 分别从 403、596、619 条归档记录出发。内部 gain 为 ave 减 stack。三轮均值对每轮赋相同权重。folds 中的三项只在该折内部交换。分组层面的次序极端以 p_lo、q_lo 等为准。

仅供本地研究审阅。未安排公开分发、上传或投稿。
