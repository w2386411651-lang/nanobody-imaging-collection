# 交付格式

data.json 与 results.json 同键，每个键为一种分析。data 每条含 x, l, u 三个数组，值均为正则有理数字符串 n 或 n/d，按分数读取；横轴非负严格递增。results 每条含 mix, single, mono, concave 四个对象。

mix 含 lo, hi, weights, base, terms。数值均为有理数字符串。上界使用 base + sum A*x/(x+K)，每个 terms 成员为 [K,A]，K>0、A≥0，另允许 K='inf' 表示 A*x。逐点检查落入 [l−hi,u+hi]。下界 lo≥0，若正则 weights 是长度 n 的有理权向量 w。必须 sum w=0，sum w*x≥0，所有 K>0 满足 sum w*x/(x+K)≥0，且 sum wᵢ*(uᵢ if wᵢ≥0 else lᵢ)+lo sum |w|≤0。证明方式可用通分在 K=t/(1−t) 下取 t∈[0,1]，正分母，零横坐标对应项略去，做有理数 Bernstein 细分或 Sturm 检验。lo=0 时权重可为空。

single 只含 lo,hi,base,terms。上界相同，最多一个有限 K 且无 'inf'。下界如下核验，给定 e=lo，任意固定 K>0 令 f=(a+b*x)/(K+x)，允许先忽略上升性。则对每个 i 构造线性半空间 (lᵢ-e)(K+xᵢ)≤a+b*xᵢ≤(uᵢ+e)(K+xᵢ)，用精确 Fourier–Motzkin 依次消掉 a、b，若无 K>0 则下界成立。还可用逆序对或已证 mix.lo 直接证明，下界 lo 为 0 时无须证明。若可行只因下降而原函数不可行，用逆序对覆盖。

mono, concave 分别只给出非下降和非下降凹函数的误差下确界，字段均为 exact。核验公式为 max(0,max_{i<j}(lᵢ−uⱼ)/2)；凹性另加所有 i<j<k 以 lᵢ、lₖ 连线在 xⱼ 处高度减 uⱼ 的一半，也取最大。
