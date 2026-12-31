# 第 77 项　稳定的两个点，换次成像还能配上吗？

[五页简报](output/pdf/nanobody_stability_zh.pdf)　[离线交互图](index.html)　[中文研究稿](研究结果.md)

交互图第二页可选全部 3,724 个原始点对，改变移动进度看哪个条件先失效。第三、四页可调整跨读出门槛、坐标处理及起始方向。最后一页检查不同模拟误差下有多少配对虽稳定却配错。

## 复核方式

在解压后的目录内用 Python 3.11 或更高版本运行 `python -B -S reproduce.py`。使用标准库，不要用 -O。程序离线重算 942 对孔的对应、全部 12 个版本、整数核查、局部位移界、组合约束、两次读出的 1,218 个选区、分层排序与按选区重抽，检查模拟表内的计数恒等式，并逐项检验 [46 个输入、计划及结果的 SHA-256](source/frozen.md)。会覆盖同名派生 CSV。校验使用本机 Python 3.12 环境写出的文件字节，其他平台的数学库末位或换行可能影响字节比较。包中另有 SHA256SUMS.txt。精简版省去交互页面、长稿及 PDF。

### 三类资料

- [主方案](plan.md)、[补充约定](extension.md)、[公式](formula.md)、[证明](methods.md)、[来源和前例](sources.md)。主输入 [epochs.csv](source/epochs.csv) 含 23,066 条未重复的编号记录。GA、G5M 两列为成对孔号，method 为所在算法，id 为原表记录编号。x、y 是纳米，s 为 1 到 16 的分段号，后缀是对齐版号。CR 与 NR 分别对应 1 至 8 和 9 至 16。仅在原工作区数据齐全时可用 prepare.py 从第 74 和 76 项数表与已下载的 24 个原始成员恢复输入，不属于默认复算。
- [RESI 双读出说明](resi/README.md)和[独立计划](resi/plan.md)。此处来源 87 指四轮汇总，90 指常规，编号从零开始。组号、点号不可跨资料直接比较。[排序计划](prediction_plan.md)、[追加检查](decompose_plan.md)与[迁移假设](compatibility_plan.md)明确哪些是在看到结果后提出的。
- [模拟说明](simulation/README.md)。包里只含汇总与少量反例。要从完整模拟坐标重做，取回[来源表](simulation/sources.csv)所列的九包后，在本目录另运行 `python -B -S simulation/simulate.py --input 归档文件夹`。只有显式添加 --download 才请求缺失档案。核验用的九包未随包再分发。

### 读表

[逐对半径](pairs.csv) 中 simple 为三角不等式下界，critical 为首次失效半径，length 仅考虑两端距离，limit 给出先达到的条件，anchor 为主动比较的点，third 为竞争点。以 critical 严格大于 e 为通过。[移动实例](witness.csv)按 method、a、b 关联各受影响点。输出近似到 12 位有效数字，临界门槛请用程序重算。
 
[整环与局部比较](transfer.csv) 的 same 和 flip 为原两端留在同名环或一起移至异名环，split 为分开，additional 指出现新点的比较次数，comparable 排除后两类。pool 合计 11 个重复版本。whole 与 local 是两个充分保证，union 计并集。
 
[组合约束](compatibility.csv) 的 fail 为不相容环数，failed 为其中的原配对数，on_fail 为其中通过几何保证的对数。其余环中的原配对分为强制、两可与不可能。所有结论只在列明的有限假设内成立。[排序分解](decomposition.csv)中 center=1 为减质心，shift 为常规侧组号的循环偏移，gate 为跨读出门槛。此表两种方向的 repeat 不应相加。

仅供本地审阅。没有真实分子标签，不能将几何稳定性当成生物学准确率。
