# 前期研究 64　·　测量上限与平均温差

[四页中文简报](output/pdf/nanobody_limits_zh.pdf)　·　[交互图](index.html)　·　[中文全文](研究结果.md)　·　[数学附录](methods.md)　·　[原始来源](sources.md)

在 Fricke 等报告的分箱、上限、互补统计表和秩相关约束下，保留上限记录的配对平均温差为正，只取上限以下读数时为负。负号对计算相关时的实际分母敏感。只用于本地审阅，未对外发布。

## 复核方式

用 Python 3.11 或更新版本，在解压的可写目录运行以下命令。只需标准库，无需网络。使用普通模式，不能启用 -O。会重建同目录中 10 张结果表。

    python reproduce.py

[原始计划](plan.md)与[更正及事后扩展](extension.md)记录了假设如何变化。当前是修正并列中秩系数后的版本。[数学附录](methods.md)和[来源](sources.md)列出条件、反例及未确认的原始配对。输入、计划及输出校验值见[复核清单](source/frozen.md)。结果显示 PASS 代表当前表格和检验通过。若跨平台小数末位有出入，需先比较差异。

- 输入为[五度分箱](source/hist.csv)、[互补划分](source/splits.csv)、[中位数](source/medians.csv)和[外部表格](source/external.csv)。m1 与 size 分别对应熔解读数 X 与聚集记录 Y。均差均按 Y−X，单位 °C。平方和以 °C² 计。
- [各次合计](totals.csv)、[分组与界](contrasts.csv)、[顺序核对](median_checks.csv)和[不加中位数](without_medians.csv)。n 为配对总数，d 为其中低于 95 的数量，h 为其中记 95 的数量。full 是全部配对，uncapped 是去最高档的子组。cost 为整数化的最小代价。lost_low 与 lost_top 指无 X 的 Y 数量，lost_x 是无 Y 的 X 数量。
- [保留数试算](retained.csv)、[切点计数](cutpoints.csv)、[条件变化](stress.csv)和[合成相容例证](feasible.csv)。kept 表示保留的最高档配对数。omitted 是计算秩相关时缺少的共有行数，rho_ceiling 是相关上界，upper_distinct 指最高档中可能不同值的记录数，bin_padding 指每侧边界放宽多少，aggregate_padding 是对总量的放宽。各项分开变动。no_rho 只展示去掉秩条件时能出现正均差。
- [独立文献](external.csv)及[温度窗口](windows.csv)。numeric 表示成对数值，top95 表示未检出按 95 封顶，twelve 表示对 13 个不明标记轮流略过其一。omit_NA 是略过的空白项在空白项中的顺序。lo_pm 与 hi_pm 为 ± 栏和显示舍入共同放宽后的界。
- [一键复算](reproduce.py)依次启动[主计算](analysis.py)、[中位数核对](controls.py)、[敏感性](stress.py)、[外部表](external.py)、[相容性示例](synthetic.py)及[独立逆向核验](verify.py)。公共输入函数在 [public.py](public.py)，整数下界在 [dual.py](dual.py)。

本材料为公开统计量复核，不包含真实个体的重建数据，没有新实验或临床结论。
