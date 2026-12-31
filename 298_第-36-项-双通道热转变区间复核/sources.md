# 资料来源与贡献边界

[中文结果](研究结果.md)　[复核方法](README.md)　[数学说明](math.md)

## 数据

[NanoMelt 论文](https://doi.org/10.1080/19420862.2024.2442750) · [期刊正文](https://www.tandfonline.com/doi/full/10.1080/19420862.2024.2442750) · [作者数据目录固定版本](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/tree/dc6a141f767aa1d913eb439b49f4df3563feca25/notebooks/data) · [拟合档案原件](https://gitlab.doc.ic.ac.uk/api/v4/projects/sormanni-lab%2Fnanomelt/repository/files/notebooks%2Fdata%2Fnanomelt_fitted_results.pkl/raw?ref=dc6a141f767aa1d913eb439b49f4df3563feca25)。

原件 SHA-256 为 c129be7c24ffe46188835d45e569bb01cfc3edc3c1390dddc86f9990a3150bb6。只对该版本使用静态读取。原文件中的 ratio_fluo_trace、350_fluo_trace、330_fluo_trace 为三份数据来源。名称中的 corrected 字段不用于原强度相除。第 35 项已查到归档的内部温度轴比强度少两点。本次核对每次内部网格，使用原 22–95°C 等距轴补两端。单通道选区来自绘图横轴两端各向内收 1/202 跨度后的最近网格索引，一致性和局限已在第 35 项说明。

归档按出现顺序编号，标识首次出现时分配匿名组号，同一组恰好有两次。未用信号相似性配对。第 65 行来自[手选表原件](https://gitlab.doc.ic.ac.uk/api/v4/projects/sormanni-lab%2Fnanomelt/repository/files/notebooks%2Fdata%2Fmanually_selected_full_study_all_temps.csv/raw?ref=dc6a141f767aa1d913eb439b49f4df3563feca25)。不含表头，从 1 起算。第 35 项 source/paired_fits.csv 中逐字匹配到 10、85 号，原比值中点为 60.6134830951、60.6122079179°C。既有配对只用于说明此例，主分析不读取手选表。包内保留固定数值和匿名组号，没有序列。来源权利归原作者和发布方，本包限本地审阅。

## 有关先例

- [Žoldák 等，Protein Science，2017](https://doi.org/10.1002/pro.3170) 在平坦基线下说明两个波长的强度比不能直接按普通两态分数解释，分母通道的亮度变化会影响表观结果。
- [Augustijn 等，European Journal of Pharmaceutics and Biopharmaceutics，2019](https://doi.org/10.1016/j.ejpb.2019.06.001) · [机构摘要](https://portal.fis.tum.de/en/publications/novel-non-linear-curve-fitting-to-resolve-protein-unfolding-trans/)。双波长联合拟合、线性基线、约束拟合比值和导数已有研究。
- [溶菌酶的荧光与量热比较，ChemistryOpen](https://doi.org/10.1002/open.202400340) · [公开全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC12138054/)。已知两种状态的温度依赖强度，可从比值反推平衡信息。本项关心基线未知时的可识别性。
- [两态热力学分析](https://doi.org/10.1017/S0033583516000044)说明温度及热力学解释的有关前提。本研究将模型用作函数族，未验证每条曲线可逆或遵循平衡热力学。
- [Calafiore 与 Campi 的支持约束讨论](https://staff.polito.it/giuseppe.calafiore/Documenti/Papers/Book%20Springer_Probabilistic%20and%20Randomized%20Methods%20for%20Design%20under%20Uncertainty.pdf#page=190)提供凸优化中有效限制数量与维数关系的背景。本项从线性规划对偶直接推导，分别保留上下两端，未把一般凸几何定理作为新结果。

资料查阅至本次研究。没有完成全球优先权检索。保留反例与可核对的数值，避免从同一份公开数据推断新实验发现。
