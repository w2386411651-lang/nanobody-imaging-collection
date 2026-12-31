# 纳米抗体前期研究 56　·　亲和力汇总方法的复核

[四页简报](output/pdf/nanobody_deletion_zh.pdf)　[逐行交互图与离线试算](index.html)　[中文研究稿](研究结果.md)　[数学证明](methods.md)　[数据出处](sources.md)

本项扩展第 55 项。新增一篇明确使用几何平均、同时提供逐次表和汇总表的论文。原来的 40 行中，在两种指定算法内恰好匹配一种的有 30 行，增加第三种后为 17 行。结论不用于识别未知程序或推定作者操作。

页面第 1 部分可切换舍入窗口并逐行查看结果。第 3 部分可粘贴两列正数做纯数值试算，副本只用于统计程序，切勿当作测量数据。第 4 部分可比较不同精度。页面本身离线运行，原始论文链接需要联网。没有上传、投稿或署名授权操作。

## 复核方式

解压后用 Python 3.11 或更新版本运行 `python reproduce.py`。不使用 -O，不需额外安装库。程序离线运行，先解压所附的前项精简包到临时目录复算，再重写当前副本中的生成结果。原始资料在 source 内。最后应报告 12 个汇总数、83 个子集、80 个分类及 16 项程序对照均通过。可用 SHA256SUMS.txt 核对文件完整性，清单不含自身。研究计划和事后扩展见 [plan.md](plan.md)。

### 从输入到判断

- [sources.md](sources.md) 提供文献及下载入口。source/visible.csv 是公开工作簿两个指定区域的数值提取，按原行号保留。source/table.csv 是补充汇总表与正文报告。source/control.csv 是另一材料的补充对照。原工作簿与补充图文档未打包。可另外下载原附件到本地再用 `python extract.py 原附件路径` 校验并重取。所有原始数字未经模型选择或实验处理。
- prior.py 独立解压 source/study55.zip 并逐项比较。source/reported.csv、external.csv、joint.csv、classification.csv 等均来自校验过的前项精简版。第 55 项的原始说明和证明保留在嵌套包中。
- actual.py 生成 [汇总复算](summaries.csv)、[正文对照](figure.csv)、[83 个子集的三个窗口](subsets.csv)、[替代口径](variants.csv)、[分层汇总](strata.csv)和[逐次数字差异](individual.csv)。subsets 中两个边界各自通过并不自动表示联合相容。此处全部通过的集合又由原始点值直接确认。
- geometric.py、geo2.py 给出 G 规则在 n≥3 和 n=2 时的严格判定。[逐行表](comparison.csv)的 reported 与 external 分别对应 Fridy 和 van Schie，width 为 1/2 或 1。compatible 按字母列出所有单独可行的规则，none 表示没有。G_endpoint_only 为 1 表示几何中心相容需取到窗口端点。[几何证明参数](geo_paths.csv)与 [推导](methods.md)配合阅读。
- diagnostic.py 生成 [分离下界](guarantees.csv)。fixed 是假定第一列中心为算术平均的理想下界，fixed_uniform 兼顾其为几何平均的可能。gap_steps 和 coarse、direct、finer、once 为固定显示尺度的加法对照，不能用于可逆测试解码。deletion_only、with_full 分别是仅删除和也允许看全样本时残差的保守下界。后者仅在两次重复时改用全样本。shift_error 是误差平移对照的末位数下界。
- validation.py 在两种比值来源、两组整表、五个可见分组和一个补充对照上重算，见 [程序测试](trials.csv) 与 [精度对照](programs.csv)。每组数据复用两次，16 项检查不独立。d2 至 d8 是指定有效数字下三种输出是否互异，norm 为全部先归一化后的对照。针对 630 份合成输入、其中 5 份恒定第一列、42 次极点穷举另做核验。
- verify.py 独立复核汇总及两套构造证书 reconciled.csv、display_case.csv。前者以存储数为中心，后者以显示近似为中心。两个文件均为数学构造，不能当作论文原始读数。可选重新搜索使用 find.py 和 find_display.py，需要 NumPy 和 SciPy。主复核不依赖搜索过程。
- 页面试算器用浏览器近似数，只有离线证明脚本的精确判定用作论文结论。试算器的原始值不离开页面。输入超过可表示范围或接近舍入边界时不用页面作严格证明。

本地研究材料。没有新增实验、临床结果或期刊审稿结论。
