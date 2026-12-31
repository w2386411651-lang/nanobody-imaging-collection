# 界限文件约定

source/all.json 与上一项 coordinates.json 同形，只保留 x,y,decade,e 四个字段。x,y 均为导出的有限十进制图面坐标。decade=0 表示线性，原生横坐标单位中线性原点为 0。正值表示十倍横轴的像素或 PDF 点间隔，允许 x 为负。中心点序号一律从零起。令 e 为每轴半宽，构造 x 的两端 x−e 和 x+e。线性轴小于 0 时取 0。将横坐标转换到模型坐标 t。若线性轴，t=x/max(x)，若对数轴，t=10^((x−max(x))/decade)。max(x) 始终使用全部中心中的最大值，其值与 e 无关。

bounds.json 顶层键为图线，第二层键为 hill 和 unit，分别为任意正 h 与仅 h=1。每组为包含 lo,hi,witness,proof 的对象。lo/hi 按导出的十进制精确理解。hi 的 witness 含 a,b,c,h 四个数字，预测值直接为纵轴图面单位 y=(a+b t^h)/(1−c+c t^h)，要求 0<c<1 且 b(1−c)>ac。对每个框验证 y(t左)≤Y+hi 与 y(t右)≥Y−hi，最好有严格余量。lo 的 proof 为以下二者之一。

- {"type":"pair","indices":[i,j]} 表示 xi+lo<xj−lo 且 yi−lo≥yj+lo。也允许横端点相等而纵向严格反序。
- {"type":"cuts","cuts":[{"h":数值,"endpoints":[[i,"U"],[j,"L"],...]}]}，每条 cuts 长 3 或 4。U 表示原生坐标 (x−lo,y+lo)，L 表示 (x+lo,y−lo)。trace 有序交替，横纵值严格增加。固定 h 下，ULU 若 r≥q∞、LUL 若 r≤q0，则排除所有 0<h'≤h。四点 ULUL 若 R(t^h)<R(y)，则排除所有 h'≥h；LULU 若 R(t^h)>R(y)，则排除所有 0<h'≤h。另允许 h=0 的 ULUL，若 R(log t)≤R(y) 则排除一切正 h；第一位置 t=0 时第一段比例按极限 1。unit 模式只需排除 1，hill 模式需覆盖所有 h>0。见旧目录 interval_theorem.md，q0=(z2-z1)/(z3-z1), q∞=q0*z3/z2，r=(y2-y1)/(y3-y1)。交比 R(d)=(d2-d1)(d4-d3)/(d3-d1)/(d4-d2)。
- 候选生成可能先找到不超过八个框的证据，尽量缩为不超过五框；验证器报告实际使用框数，不因未达到五框强行宣称合格。lo==0 时可给 {"type":"nonnegative"} 表示仅有平凡非负下界。

给定区间只对固定坐标刻度与各框可独立取值的情形有效。
