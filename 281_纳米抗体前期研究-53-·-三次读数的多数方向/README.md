# 纳米抗体前期研究 53　·　三次读数的多数方向

本地审阅包。直接打开 [index.html](index.html) 即可离线切换图表、试算严格胜数。也可先读[四页简报](output/pdf/nanobody_triplicates_zh.pdf)与[中文报告](研究结果.md)。外部论文链接需要联网。研究没有对外发布。

## 复算

解压到新目录，使用 Python 3.11 或更新版本，正常模式运行 `python reproduce.py`。主流程仅用标准库，不联网，会重新生成本目录内的结果 CSV 并逐项核对清单。只检查现有结果可执行 `python verify.py`。请在本目录运行单项程序。保留源表小数和原始文本编码，用电子表格软件重新保存可能改变文件摘要。

主流程依次运行以下检查。

1. [summarize.py](summarize.py) 从 432 组三数和 80 组汇总数据取得均值和样本方差，用 [triplicate.py](triplicate.py) 的有理数根式判断生成 1,839 对 [bounds.csv](bounds.csv)。[check_observed.py](check_observed.py) 核对预先锁定的摘要文件指纹，再比对实际九项胜数和六种配对，输出 [detail.csv](detail.csv)、[summary.csv](summary.csv) 和 [distribution.csv](distribution.csv)。
2. [audit_figure.py](audit_figure.py) 采用已记录的图形坐标核对 F 列，[optical.py](optical.py) 检查 Cheng 图 7b 的两种读图容差。重新读取 Barykina 原图的可选步骤见[图表核查](figure_notes.md)。
3. [joint.py](joint.py) 输出两个系列的冲突、区间和存在性证明。[crosscheck.py](crosscheck.py) 从九项比较独立检查连续模型。[population.py](population.py) 单独重算总体标准差口径。
4. [grid.py](grid.py) 检查原数值只取固定小数位时的相容性，枚举能同时达到的计数组合。[grid_verify.py](grid_verify.py) 用另一种表示和求解法核对。
5. [verify.py](verify.py) 除数表外，逐一核验 2,709 个阈值、区间及域外案例和 3,136 对小整数三数组合。前者用样本方差 3a²、3b² 和 a=1+3t²、b=4t，其中 0≤t≤1/3，分母不超过 31。此时 4a²−3b² 是有理数的平方，便于精确检验等号。后者直接枚举三数与全部配对。详见[逐对证明](proof.md)、[联合证明](joint_method.md)和[小数精度](precision.md)。

## 数表读法

- [来源](sources.md)和[计划](plan.md)列出工作簿、选择规则、追加项目和时间顺序。离线包包含匿名编号及所用数字，不含原始工作簿、论文 PDF 或原图。若自行取得五份原件并按原名放在同一文件夹，可在此目录运行 `python extract.py 原件目录路径`，经哈希校验重建 source 下四份工作簿提取表。图像坐标 [opt.csv](source/opt.csv) 单独沿用前期第 52 项。
- [原表索引](source/groups.csv)、[逐次读数](source/triplets.csv)、[发表摘要](source/published.csv) 和[比较清单](source/comparisons.csv)以组编号连接。DC、DE 为主分析的 C 和 E 列，DD、DF 为背景。[summaries.csv](summaries.csv) 以分数精确保留方差。比较时用较高均值的一方作 A，均值相同时保留原顺序并单列。摘要输入只有 SD，不存在真实胜数的地方留空。
- 明细的 low、high 是九项严格胜数可达端点。wins、ties 为实际严格胜、平局项数。paired_min 为摘要下三对一一配对的最少胜数。min_match、max_match 为固定实际读数后六种配对的极值。by_id 仅在原表实验编号可追踪时计数。adjacent 表示同一位置没有均值落在两者严格之间。unique 在每个研究分层内按两组三值分别排序、再交换两组去重。摘要行改用两组各自的均值和方差去重。
- 汇总表均排除均值相等的比较。filter=all 为全部均值不同的比较，其他行各自单独筛选，不能相加。no_date 排除异常 F 列，no_first 排除 Barykina 各表首组，no_summary_issue 排除 Liu 标记行。baseline 是两种基准中较强者。maxsd 是简化充分条件。rounded3 按舍入前数量级取三位有效数字的末位单位作敏感性检查。popsd 仅表示将输入的离散量改作总体 SD 时的理论计数。nonnegative 表示所有相容实数解均非负的比较数。opposite_midrank 按平局各半计算，仅为对照。
- [joint.csv](joint.csv)、[population.csv](population.csv) 与 [lattice.csv](lattice.csv) 分别对应连续样本 SD、连续总体 SD 与指定小数网格下的联合计数。all 是各列全部比较，adjacent 是相邻子集。构造和相容解均为证明用途。请勿把点的个数当作概率，或把分列结果当作独立研究。

本包结果限于公开数字的分析。没有取得主论文逐次值，没有新实验或独立同行评审，未作原创优先权或署名认定。
