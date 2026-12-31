# 第 74 项　纳米抗体标记的核孔计数

[五页中文简报](output/pdf/nanobody_pore_zh.pdf) · [离线交互图](index.html) · [研究全文](研究结果.md)

建议从简报第一页的总结果读起。交互图第二页可任选 942 对核孔，第四页可改变距离条件。三维主数据来自一个细胞。按公开坐标重新分段得到的结论仅适用于指定假设。

## 复核方式

将文件解压到空目录。使用 Python 3.11 或更高版本，在该目录运行 `python -B -S reproduce.py`，不要启用优化模式。只用标准库，从已保存的派生数表重算并覆盖同名结果 CSV。共校验 [41 份方案与数字文件](source/frozen.md)。包内 SHA256SUMS.txt 另列各文件摘要。校验使用原字节，保存时变更换行也会改变摘要。

- [初始方案](plan.md) · [档案核验补记](extension.md) · [等量比较计划](opportunity.md) · [删点和边界](sensitivity_plan.md) · [距离计划](geometry_plan.md) · [独立档案计划](reference_plan.md)
- [原始来源及授权](sources.md) · [推导](methods.md) · [2019 年独立资料](reference.md)
- [原表分母](table.csv) · [标记率假设](binomial.csv) · [各版分段](sweep.csv) · [可重现区间](phase_matches.csv)
- [逐孔配对](partners.csv) · [共享来源行](overlap.csv) · [逐孔双点](individual.csv) · [每段点数](segments.csv) · [多版差距](effects.csv) · [孔级比较](comparisons.csv)
- [等量保留的精确整数分布](subset_law.csv) · [平局和上下限](subsets.csv) · [整体极值](deletion.csv) · [偏好](tilt.csv) · [旋转范围](rotation_bounds.csv) · [无法消除的超量](unavoidable.csv) · [距离](spacing.csv)

### 核对原件

公开原件体积大，未装进交付包。依据 [来源](sources.md) 的路径在另一个目录放置 m7.xlsx 和所列档案成员。支持原始相对路径，亦可用成员编号加原扩展名。在安装 NumPy、SciPy、openpyxl 和 h5py 的环境中执行 `python source/extract.py 原件目录`。用 `python source/independent.py 原件目录` 从第 12 版坐标、已提取的中心和来源行号独立计算分段、配对、等量期望和距离统计。后者需要 NumPy 和 SciPy。2019 年档案的原件核查另见二维资料说明。完成原件提取后可再做标准库复算。

完整版另附研究稿、交互图和简报。资料限于对公开测量的复核，不含新实验或已确认的作者声明。
