# 同条件对照能否保留曲线方向结论

[交互页面](index.html) · [四页简报](output/pdf/nanobody_null_zh.pdf) · [完整报告](研究结果.md) · [充要界与证明](theorem.md) · [同条件比较](controls.csv)

解压后直接打开 index.html，可离线操作。交互页提供 38 个换算上限和 0 至 80% 的放宽量。表格按 0.1 个百分点步长以精确分数向上取整的门槛判断。图中数值仅为示意，全部连续 H 与 d 的证明由独立证书完成。切换上次示例后 29 对通过，切换上限例后 30 对通过。在 H=2.5 时继续将 d 从 17% 加至 21%，可达到 31 对，但原分组不再保留。

## 复算

使用 Python 3.12，在本目录执行。不能用关闭断言的选项。快速核查只需要标准库和原始工作簿。

```
python -B rerun.py --quick
python -B rerun.py
```

完整复算还需要 SciPy、openpyxl、pdfplumber。核验环境为 Python 3.12.14、SciPy 1.18.1、NumPy 2.5.4、openpyxl 3.1.5、pdfplumber 0.11.9。在 tmp 下的新副本中由三个原始工作簿和一份补图 PDF 重建，比较 19 份结果的字节摘要。不同平台的浮点输出末位和 PDF 矢量路径顺序可能变化。结果见 [run_check.json](run_check.json)。如本机临时目录不可用，可直接运行以下四个文件检查证明。

- sharp.py 给出全表 12 段的上界，以及 30 对情况的每个拟合节点。cover.py 直接由行区间验证同条件冲突和非右移例。t4sharp.py 的七段条件进一步把 T4 上限压到四对。t8.py 给出 T8 能通过六对的实例。以上证书均仅依赖标准库，不依赖统计求解器。
- verify_sharp.py 另从工作簿读取原表，以线性规划检验上述全表和单独上限的端点或构造。alternate_sharp.json 与精确证书分开保存。alt_null.py 同样从三个工作簿独立读取，核对主分析 200 对不移动门槛，仅覆盖固定零点和 0.5 至 2 倍约束。单向判断不由这 200 次检验单独证明。
- sources.py、read_cftr.py 和 imaging.py 生成 source 目录内的三个 JSON，保留全表位置和原始数值或逐视野映射。marks.py 只核对 S11 的实心标记及可识别的四条标准差误差线，不补缺点。
- shift.py 是上轮的分数工具。profile_pairs.py 按实测网格遍历浓度交比和交叠边界，保留并列点。continuum.py 使用 h=1/H 计算约束随换算范围的变化，dashboard.py 导出页面所用的摘要。results.py 生成各层次汇总与 S11 差值对照。

## 文件与口径

- [controls.csv](controls.csv) 为 96 对同条件比较。main_pct 是主口径的固定零点不移门槛，alternative_pct 对 CFTR 与 S11 将多孔改为单均值，对成像则将视野合并计数。diff_pp 为后者减前者的百分点数。
- [comparison.csv](comparison.csv) 为逐模型结果，[summary.csv](summary.csv) 为分组计数，[calibration.csv](calibration.csv) 为联合方向和同条件门槛，[profile.csv](profile.csv) 为同条件极值与中位数，[difference.csv](difference.csv) 为 S11 的差值口径。通过数只计算同条件对照。calibration 中 survive 只用非右移上界计数，须同时检查右移是否可行，不是单独的判据。
- A 为 CFTR 图 1。X、Y 为 S11-A、B。Z 为成像面板。CFTR 的 B 和 C 指抗原状态。S11 的 B 和 C 分别代表不带和带加号标签的原始列。成像只用 B 作为内部列编号。null 条目是同条件比较，paired 是同块异条件，cross 是异块异条件，joint 是所有同块异条件共用一个 r。S11 的原始列差异不能解释为独立处理实验。
- 分类字段中 null 指两规则均容许不移，none 指至少一种无解，left、right 指两规则均只能向该侧移动，both 指两规则均排除不移且两向都可，sensitive 指剩余依赖基线的情况。d 字段或列名中的 5、10、15、21 都按极差百分比表示。无解和只能移动分开记录。
- [thresholds.json](thresholds.json) 按原始多孔 native、视野等权 field、合并计数 pool、孔均值 means 保存。每个 d 数组前三项是自由基线的仅平移、对称两倍、任意正倍数，后三项是固定零点的同三种选择。每项依次是左移、不移、右移。每个结果的三个值分别为下确界分数、不可取标记、代表比例。标记 1 时阈值本身不能取到。means 只列不移的两个值。
- 设 t=βD₂/(D₁+βD₂)。在固定 r 下，消去自由截距后的每对上下界约束可写成 d≥a+bt。固定零点则直接减去两侧零均值，另查全部正浓度上端能达到零。所有线性下界的最大值为凸折线，在允许的 t 区间检查端点与折点。若 β 任意正，t 的 0 与 1 不纳入。每个方向取最小门槛，联合比较先对各块取最大再对区间取最小。对称倍数上限、基线、正浓度重叠与分组要求是问题定义，不代表实验室校准。
- [原始记录和选择依据](sources.md) 收录公开来源。目录只供本地研究者审阅，未对外发送或代发。
