# 纳米抗体前期研究 55　·　亲和力汇总的可识别性

[四页简报](output/pdf/nanobody_moments_zh.pdf)　[离线交互图](index.html)　[中文报告](研究结果.md)　[推导](methods.md)　[出处](sources.md)

原表精度下，第一张表 32 行中，22 行只符合均值之比加一阶传播，9 行也能符合逐次比值汇总，1 行都不符合。另一团队 8 行全部只符合逐次计算。9 行中有 3 行允许两套算法产生完全相同的六个数。全部是有条件的数学判断。

## 复核方式

解压后在本目录使用 Python 3.11 或更新版本运行 `python reproduce.py`。默认离线、只依赖标准库，不需 GPU。禁用优化选项 -O。程序在当前资料副本中重新生成判定表，请先保留原压缩包。预期最后显示 40 行、80 个联合判定、264 个逐次汇总检验通过。SHA256SUMS.txt 可独立核实每个交付文件，清单不包含自身。

1. [研究计划](plan.md) 记录研究前已经知道的线索及对照选择。正式计算后的交集分析是探索性的。[来源](sources.md) 附两份原表和 XML 摘取方式。source 下 reported.csv、external.csv 保留六个数的印刷精度。scope.csv 标记第一表全部 40 个表体行，limits.csv 的 Y、Z 仅为上限数字。重新提取可分别运行 `python extract.py 原表1.xml`、`python extract_external.py 原表2.xml`。文件须与所列版本校验值相同。
2. [数学证明](methods.md) 解释符号。core.py、study.py 为主判定。positive3.py、four.py 处理三次及四次重复。positive4.py 独立核验第一表第 18 行。pcheck.py 检查第一表的传播等式并提供勾股构造。centers.py 验证连续性。joint.py 求同值相容性。verify.py 执行额外控制与计数核验。
3. [classification.csv](classification.csv) 是所有情景，reported、external 分别对应 Fridy 和 van Schie。width 的 0、1/2、1 代表印刷中心、半末位、一末位。mean、P、P_free 依次为只检验均值、协方差项置零、自由相关。R 列为逐次汇总。reason 是最先命中的证据。positive 是正性，two_mean 和 two_error 是两次重复限制，residual 为余项，sum 为正数和，phase 为三次相位，projection 为四次投影，triangle 为三次乘积误差，sample 为正数构造，arc 为介值证明，open 为未决。
4. [joint.csv](joint.csv) 只按表中误差类型和 n 计算。P_only、R_only 表示只符合相应规则，distinct 表示两规则分别可行但同一精确点不可能，identical 表示至少有一组相同精确汇总，neither 为均不相容。ratio_upper 是同值必要条件右端的向上舍入上界，低于 1 即排除同值。大于等于 1 仍需存在证书。
5. [certificates.csv](certificates.csv) 中 normalized 的前 n 个数乘原表 X、后 n 个数乘原表 Z，再逐项相乘得到 Y。sample 用该组有理数直接核对，arc 只用作旋转初始方向。[coincidence.csv](coincidence.csv) 是同值证明用的精确有理数与弧参数，搭配 [frame.csv](frame.csv) 和 centers.py 复核。所有向量都是数学构造，不是取回的原始测量。
6. witness.csv、external_witness.csv、extra.csv 保存搜索候选。可选重新搜索时，按 search.py、search_external.py、solve.py 顺序运行，需要 NumPy 和 SciPy，运行结果可能随平台不同。find_frame.py 可用标准库重新搜索旋转方向。正常复核不调用搜索过程，搜索失败不能用于证明排除。

在第一表第 9 行改读为 SD 且半末位时仍未判定。原表两种舍入宽度均无未决。所有结果只供本地审阅，未经同行评议，没有新实验或对外发布。
