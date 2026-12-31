# 第 51 项　热后结合信号与固定排序

本项是对公开乳品检测图表的二次复核。仅供本地审阅。

- [离线交互图](index.html)可切换任意一对材料、图中位置范围和读图误差。
- [四页简报](output/pdf/nanobody_heatpanel_zh.pdf)和[完整中文报告](研究结果.md)解释不同结论各自的前提。
- [统计推导](proof.md)、[原始出处](sources.md)和[分析顺序](plan.md)区分已知信息、原计划与看图后提出的问题。

## 数字复算

完整包和精简包均含必要数字。使用 Python 3.12 标准库，在解压副本根目录依次运行下列命令。各项会重建同名统计表。无需网络，也不会运行任何生物模型。最后一步会自动调用独立验证程序。

```
python -B plot.py
python -B band.py
python -B compare.py
python -B orders.py
python -B proofs.py
python -B rescaling.py
python -B verify.py
```

完整包中另有 pixels.py，需要 Pillow、NumPy 和出版方的原始图文件 inputs/fig2.png，文件校验值见[出处](sources.md)。该可选步骤从本地原图复核坐标刻度和蓝带位置，不会自动判读全部点心。两次点心判读的现成坐标作为固定输入提供。网页与 PDF 内嵌当时的固定输出，修改数字后不会自动更新。

## 表格约定

- readings 为图上坐标和相对信号，mark 表示两次可读，shared 表示同色带遮挡，unresolved 表示未能分清。中心空白代表没有确认的中心。differences 是左列减右列。panels 与 deletions 为相应面板的横轴平均，omitted 为 0 表示全图内位置，−1 表示删同名交点，正数表示单次去掉的位置。
- orders_all 的 fixed_lower 使用热转变温度的先后，free_lower 枚举全部次序，free_fraction 是后者的精确分数，cover 是无额外误差时需要的最少次序数，omit 是只用一个次序至少要删的位置数。within 只比较相同形式内的两组，matched 只比较每组单域和融合形式，all 计算全部四项约束。
- selection 中 clear 保留四线可读位置，no_cross 删除全部同名交点，strict 同时执行这两项。keep_G 和 keep_HI 只保留交点的一边。px 为读图和轴端余量。brackets 记录 50% 所在区间，非拟合值。allowance 是额外绝对误差下的计数。
- band_pair 和 replicates 是未公开技术读数的条件性范围，不含实际重复值。replicates 中 divisor 表示标准差对应方差的分母，background 是对单个深蓝重复数的最低要求。sensitivity 中 width 是横向半宽。
- rescaling 中 free 允许任意次序，fixed 使用表列温度次序，matched 只要求同组两种形式满足温度次序，relax_close 允许最接近的两个温度互换。equal 为 1 表示必要和可行的范围界限相等。
- 主分析使用百分数的百分点差。旧文献表采用各自原指标的单位。全部结果限于图示比较，不承担候选物筛选、新样品的性能预测或临床推论。
