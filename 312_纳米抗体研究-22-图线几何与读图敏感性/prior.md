# 两条方向相反的交比不等式与经典极小极大逼近

2026 年 12 月 28 日 · 数学先例与本地证据复查 · 仅供研究审阅

**结论。** 现有 22 条图线的自由指数下界都能用经典的交错与零点计数解释。20 条可以构造同一族内的五点交错比较曲线。另两条 SPR_7、SPR_13 可以用边界函数加原点附近的符号给出等价的反证。后两条的边界函数不能充当可行上界。这说明应把本项贡献限定在**怎样自动找到并检查少量端点，排除所有正指数，并与可直接代入的上界配对**。一般交错原理、交比单调性、二分法和小冲突集均有先例。本次检索未找到完整实现此特定任务的现成算法，也不足以认定首创。

## 一、先把误差度量说清楚

[方案](plan.md)和[输出定义](schema.md)把每个读数独立放入半宽为 e 的正方形。横纵坐标均用图面单位。设 F 是以图面横坐标为自变量的模型曲线，已包含横轴换算。在线性轴上设中心 xᵢ 非负，把 F 在负半轴按 F(0) 常值延拓。这样做与把方框左端截到 0 等价。对数轴不需延拓。

令 sᵢ=xᵢ+yᵢ，p 为 p+F(p)=sᵢ 的唯一解，定义 H_F(sᵢ)=F(p)。由于 p+F(p) 连续严格递增且遍历实轴，解总存在。方框相交条件恰为

    F(xᵢ−e) ≤ yᵢ+e 且 F(xᵢ+e) ≥ yᵢ−e
    ⇔ xᵢ−e ≤ p ≤ xᵢ+e
    ⇔ |H_F(sᵢ)−yᵢ| ≤ e。

因此求的量精确等于变换后固定节点上的离散一致逼近误差下确界，也等于原坐标中从有限读数集到曲线的单向最大最近距离，距离使用最大范数。Lévy 度量有相近的两侧移位条件，见 [Encyclopedia of Mathematics，Lévy metric](https://encyclopediaofmath.org/wiki/L%C3%A9vy_metric)。这里仅检验指定读数，不要求曲线上每一点也被读数覆盖。横轴变换和两轴单位改变都可能改变答案。节点重合、原点截断和参数域不紧时，不能凭此变换套用要求最优解存在且唯一的交错定理。

## 二、直接复核当前下界与交错原理的关系

以下是针对本地文件的推导。它不依赖最优曲线存在，也不把插值曲线当作最优曲线。记 t 为变换到模型坐标后的横轴，重写曲线为 F(t)=(A+B tʰ)/(1+C tʰ)，C>0、B>AC、h>0。下文 (tⱼ,Yⱼ) 是在下界 e 处对齐的框端点，U 要求不高于 Yⱼ，L 要求不低于 Yⱼ。每组点按实际端点排序。使用

    R(w) = (w₂−w₁)(w₄−w₃) / [(w₃−w₁)(w₄−w₂)]。

对严格递增四元组，R 在第一、三位置严格递减，在第二、四位置严格递增。分式线性函数保持交比。

### 20 组五框证据

两项四点反证具有相同的正 h，恰好共用相邻的中间三点。合并后得到 ULULU 或 LULUL。令 z=tʰ，并把中间三点临时编号为 1、2、3。设

    r = (Y₂−Y₁)/(Y₃−Y₁)
    q₀ = (z₂−z₁)/(z₃−z₁)
    q∞ = q₀ z₃/z₂。

用下附检查得到全部 20 组均严格满足 q₀<r<q∞。因此可解出 C=(r−q₀)/(q₀z₃−rz₂)>0，再由首末两点唯一解出 A、B。所得 F 穿过中间三点且严格递增。两项交比的严格方向保证 F 在外侧两个端点都严格违反各自要求。以 ULULU 为例，前四点满足 R(z)<R(Y)，后三个值相等，故 F 在首点偏高。后四点满足 R(z)>R(Y)，前三个值相等，故 F 在末点也偏高。

把中间三点的插值纵值向违反约束的方向作充分小的扰动，U 调高、L 调低。由显式公式的连续性，正有限 C 与两端的严格偏差都能保持。于是有同族比较曲线在五个位置交替偏高、偏低。任何可行曲线 G 都使 G−F 至少有四个不同的正零点，即使首位置等于 0 也如此。但通分后分子至多含 1、tʰ、tᵏ、tʰ⁺ᵏ 四种幂，k 为 G 的指数。非零的四项广义多项式至多有三个不同正零点。把最小幂除去、求导并反复用 Rolle 定理即可证明。故不存在 G。

反向也可核查。在同样的严格有序端点上，若有同族比较曲线在五处严格交替违反约束，则其指数必使连续两组四点出现上述相反方向的不等式。因此在中间三点可按该指数正参数插值的条件下，**这对交比反证与同指数严格交错比较等价**。此论证仅用交错给下界，不等同于已经求出等幅振荡的最佳逼近。

### 两组四框证据

SPR_7、SPR_13 都是全四点 ULUL 和前三点 ULU，且 t₁>0。设共同指数为 h₀。前三点给 r≥q∞(h₀)，其中 q∞ 随 h 严格增加并趋于 1。故有 H≥h₀ 使 q∞(H)=r。令 D>0，使边界函数 P(t)=M−D t⁻ᴴ 通过首、第三点，第二点也随之相等。四点交比 R(tᴴ)≤R(tʰ⁰)<R(Y) 保证 P(t₄)<Y₄。将 H 略微减小，保持首、第三点插值，第二点便严格偏低，第四点仍严格偏低。再整体略向上平移，使首、第三点严格偏高。

任意可行 G 在 0 附近有限，而 P 趋于负无穷。因此 G−P 在首点前为正，在四个端点依次为负、正、负、正，仍迫使至少四个正零点。乘以 t 的相应正幂及 G 的正分母后同样至多四项，矛盾。这里的第五个符号来自极限，不能把极限函数作为有限参数解。该推导只针对当前两例的排列，并未证明任意三点和四点组合都能这样化简。

## 三、最相关的先例

| 文献与原文 | 对本题已能解释什么 | 限制 |
|---|---|---|
| Rice，[Criteria for the Existence and Equioscillation of Best Tchebycheff Approximations](https://doi.org/10.6028/jres.064B.011)。Watson，[Approximation in normed linear spaces](https://doi.org/10.1016/S0377-0427%2800%2900333-2)，[第 24–25 页](https://perso.uclouvain.be/alphonse.magnus/watsonjc.pdf#page=25)。Jameson，[Counting zeros of generalised polynomials](https://doi.org/10.1017/S0025557200179628) | 非线性一致逼近中的交错、局部可插值性及广义多项式正零点限制。上述比较论证属于经典交错下界思路。 | 不能据此直接推断任意框都能选出五个交错点，或最优参数一定有限。 |
| Shen，[Decay of geometry for unimodal maps: An elementary proof](https://annals.math.princeton.edu/wp-content/uploads/annals-v163-n2-p01.pdf#page=7)，第 2.4 节 | 负 Schwarzian 导数的微分同胚扩大该文交比 C。该定义满足 C=1/R−1。幂映射 u↦uᵖ 的 Schwarzian 为 (1−p²)/(2u²)，p>1 时为负。令 p=k/h 即得正横轴上 k>h 时 R(tᵏ)<R(tʰ)。 | R 与 C 方向相反。含零端点时要单独验证严格性，可直接用幂差公式。该文不处理误差框搜索。 |
| Peiris、Sukhorukova，[The extension of the linear inequality method for generalized rational Chebyshev approximation to approximation by general quasilinear functions](https://doi.org/10.1080/02331934.2021.1939342)，[作者稿](https://arxiv.org/abs/2011.07731) | 固定基函数、正分母、给定误差下的线性化与可行性二分均有先例。 | 本题方框端点随 e 移动，固定 e、h 后能线性化。改变 h 会改变系数矩阵，文中的固定基结果不能单独解决此步。 |
| Fernández Torvisco 等，[A New Algorithm to Fit Exponential Decays without Initial Guess](https://doi.org/10.2298/FIL1812233T)。Rodríguez-Arias Fernández 等，[Chebyshev approximation of exponential data](https://arxiv.org/pdf/2304.02686#page=8)，预印本算法 3 | 最接近的单指数例。给定指数后解内层问题，利用最优误差随指数的拟凸性搜索。 | 具体为 λ₁ exp(kt)+λ₂ 与固定横坐标下的纵误差。算法 3 输入有限搜索区间再细分，没有本题自由分母和全正轴排除证明。 |
| Geoffrion，[Generalized Benders decomposition](https://www.anderson.ucla.edu/faculty_pages/art.geoffrion/home/docs/GBD.pdf)。Hooker、Ottosson，[Logic-based Benders decomposition](https://doi.org/10.1007/s10107-003-0375-9) | 固定难处理的参数，解子问题，再把证明推广成对主参数的限制，是已有分解思路。 | h 进入每行系数，不能照搬某个 h 的线性规划乘子就排除整段。把端点组合转成整条半轴上的证明依赖本族的交比或三点单调性。 |
| Gleeson、Ryan，[Identifying Minimally Infeasible Subsystems of Inequalities](https://doi.org/10.1287/ijoc.2.1.61)。[Motzkin transposition theorem](https://encyclopediaofmath.org/wiki/Motzkin_transposition_theorem) | 固定线性系统中定位极小冲突及检验严格约束均已有理论。 | 求解器的非零对偶权重只用于选候选。有限参数和严格上升要另查。按包含极小与全部数据中框数最少也不同。 |
| Amenta，[Helly-type theorems and generalized linear programming](https://doi.org/10.1007/BF02574379)。Eppstein，[Quasiconvex Programming](https://library.slmath.org/books/Book52/files/16epp.pdf#page=15)，定理 3.1。Goaoc 等，[Bounding Helly Numbers via Betti Numbers](https://drops.dagstuhl.de/storage/00lipics/lipics-vol034-socg2015/LIPIcs.SOCG.2015.507/LIPIcs.SOCG.2015.507.pdf#page=9)，推论 10 | 低维小约束集、拟凸规划与拓扑 Helly 界均有通用依据。 | 固定 h 的凸截面不能推出联合凸性或广义线性规划所需的局部性。五框结论需验证非空交集的拓扑条件，详见第 21 项的 five_prior.md 和 five.md。两个四点约束一般先给八框粗界。 |
| Jaulin、Walter，[Set inversion via interval analysis for nonlinear bounded-error estimation](https://doi.org/10.1016/0005-1098%2893%2990106-4) | 有界误差下对全部相容参数作集合反演与保证性包围已有成熟框架。 | 一般区间细分并不自动给出无截断的正轴证明、少量端点证据或特定族的消元公式。 |
| Liu 等，[Recovering the raw data behind a non-parametric survival curve](https://doi.org/10.1186/2046-4053-3-151)。Zhang 等，[PlotGround: Grounding Plot Digitization in Real Scientific Figures and Their Source Data](https://arxiv.org/abs/2610.06825)，预印本 | 已发表曲线的读图误差分析、与作者源表核对都有先例。 | 前者研究阶梯曲线的数值重建，后者评测图表读数。这里检验已给坐标能否与函数族相容，不能据此保证读数正确或恢复原始数据。 |

## 四、计算与表述的边界

- [搜索程序](certify.py)先用固定指数子问题的对偶信息挑端点，也会在退化时查看其他活跃约束。[验算器](verify.py)重新检查解析不等式。对偶选择、搜索失败或数值停止条件都不承担全局证明。两个方向相反且覆盖正轴的排除区间已足够，属于一维区间交的基本性质。
- 无截断指**已验证的排除范围**。搜索有迭代、精度和试探上限。不能据此称为对任意输入必将有限终止的精确算法。下界处不可行仍允许该下界恰为不可取的下确界。
- 本次对 22 条下界的分析沿用其已经选出的端点。它检查理论解释，未增加验证样本。上下界宽度、读图误差、原始数据误差是不同的量。
- 检索覆盖已发表曲线数字化与误差、nonlinear Chebyshev approximation、varisolvent、exponential data、logistic curve、cross ratio、negative Schwarzian、generalized rational minimax、inference dual、irreducible infeasible subsystem、LP-type、bounded-error set inversion。未做穷尽性专利检索，部分文献仅核验摘要或作者稿。

## 附　复查本地 22 条自由指数证据

在本目录使用 Python 3.11 或更新版本运行下列片段，保持断言启用。复用了验算器的有向数值包围，不调用搜索程序。检查共享三点的 q₀ 上界、q∞ 下界时，分别代入各自最不利的三个端点。运行结果为 20 和两项 SPR 标识。核查时 bounds.json 与 source/all.json 的 SHA-256 前十二位分别为 8B33E257C96E 和 43ECCAE96FB0。

```python
from verify import Panel, number, read, F
data = read("source/all.json")
five, four = 0, []
for key, row in read("bounds.json").items():
    P = Panel(data[key])
    e = number(row["hill"]["lo"])
    u, v = row["hill"]["proof"]["cuts"]
    s, h, _ = P.cut(u, e)
    r, k, _ = P.cut(v, e)
    assert s == "ULUL" and h == k and h > 0
    A, B = u["endpoints"], v["endpoints"]
    if r == "ULU":
        assert A[:3] == B and P.s > 0
        four.append(key)
        continue
    assert r == "LULU"
    if A[1:] != B[:-1]:
        A, B = B, A
    assert A[1:] == B[:-1] and len({i for i, side in A + B}) == 5
    X, Y = zip(*(P.end(i, side, e) for i, side in A[1:]))
    Z = [P.z(x, h, 60) for x in X]
    assert 0 < Z[0][0] <= Z[0][1] < Z[1][0] <= Z[1][1] < Z[2][0]
    ratio = (Y[1]-Y[0]) / (Y[2]-Y[0])
    a, b, c = Z[0][0], Z[1][1], Z[2][0]
    assert ratio - (b-a)/(c-a) > F(25, 1000)
    a, b, c = Z[0][1], Z[1][0], Z[2][1]
    assert (b-a)/(c-a)*c/b - ratio > F(5, 1000)
    five += 1
print(five, four)
```
