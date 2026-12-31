# 第 78 项　核孔图中再次出现的一对，在三维里还相邻吗？

[五页简报](output/pdf/nanobody_register_zh.pdf)　[交互图](index.html)　[完整研究稿](研究结果.md)

第二页可以逐条查看原场 336 对的投影和侧视图。第三页比较不同校正策略，第四页改变平移的不确定范围，第五页核对同轮和跨轮读数。

## 复核方式

在本目录运行 `python -B -S reproduce.py`。Python 3.11 以上版本，不加 -O。使用标准库，离线重算，部分表会被覆盖。完整计算包含任意精度整数卷积及多次全平面搜索，可能需数分钟。本次使用 Python 3.12。跨平台浮点末位和换行变化可能影响字节比较。两个版本包含相同的计算程序与数表，精简版去掉了长稿、PDF 和交互图。

1. [主计划](plan.md)和[空区记录](blocks_note.md)。[原始选区坐标子集](source/coordinates.csv)与[来源](sources.md)。两读出分别为 87、90，数字指前项档案索引。87 的 round 是四个轮次的序号，round_row0 是该轮文件内从零开始的位置。行号只在原文件内使用。
2. [统一平移](opt/README.md)。主程序调用 opt/verify.py 以另一种计算核查平面最优证书。如要重新搜索，也可运行 `python -B -S opt/solve.py`。新增的所有最优清单与共同误差半径见[计划](robust_plan.md)、[清单统计](maximum_sets.csv)和[保证表](guarantees.csv)。
3. [独立来源复核](audit/README.md)。常规离线程序以保存的独立结果逐行比较，不依赖档案原件。若有[六个已核对的原始 HDF5](source/members.csv)，按成员号命名为 83.hdf5 等，运行 `python -B prepare.py 文件目录` 可重建入选坐标表。原件另用 `python -B audit/audit.py 文件目录` 独立检查，仅这一项需要 NumPy 和 h5py。归档原件未打包。
4. [三维追加方案](additional.md)、[轮次方案](rounds_plan.md)、[计算校正记录](correction.md)及[公式和列说明](methods.md)。[原始双读出](planar.csv)、[高度结果](axial.csv)、[重配](rematch.csv)、[精确条件分布](rounds.csv)。
5. [51 项校验值](source/frozen.md)覆盖输入、计划和派生结果。包内 SHA256SUMS.txt 另对各个分发文件给出 SHA-256。

所有表格属于一个细胞核中已有的定位中心。上游聚类使用了三维信息，未提供配对的分子身份真值。请勿用几何计数宣称药物效果或将同一资料的不同分析当成独立重复。
