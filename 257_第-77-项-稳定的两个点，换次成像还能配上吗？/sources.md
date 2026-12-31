# 公开数据、先例与更改

## 成像资料

Rafal Kowalewski, Susanne C. M. Reinhardt, Isabelle Pachmayr, Shuhan Xu, Luciano A. Masullo, Ralf Jungmann. [Molecular mapping in DNA-PAINT via modified Gaussian Mixture Modeling](https://doi.org/10.1038/s41467-026-70198-5). Nature Communications (2026). [PMC 原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC12976027/) · [Zenodo 档案](https://doi.org/10.5281/zenodo.18429674)。

图 3 是单个 U2OS 细胞的 Nup96-GFP。沿用本地第 74 至 76 项按空间匹配的 942 对核孔，一对指两个算法输出中指向同一个孔的两条记录。每路另有若干未入选的孔。原档案中提取的 24 个成员见[清单](source/members.csv)。本包从[孔中心](source/centers.csv)重新求出距离不超过 30 纳米、互为唯一最近的 947 对，排除任一侧涉及[重复归属](source/overlap.csv)的 5 对，确认名单一致。每路的名称沿用原数据标签。分组数和点数均沿用本次分析所取范围，不能直接替换论文的统计量。

本次逐份检查成员摘要、孔号、原行顺序、后五个字段及在上次登记的逐行角度和环别。各次平面坐标独立读自对应的 avg_locs_all 文件，位置以纳米计。用前两项的 source_row、同孔对应号及分段号合并成[12 轮数据](source/epochs.csv)。仅用其中的匿名坐标与数字标识，不运行原作者脚本。

[Reinhardt 等，Ångström-resolution fluorescence microscopy](https://doi.org/10.1038/s41586-023-05925-9)，Nature (2023)。[PMC 原文图 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC10208979/#Fig2) · [Ralf Jungmann，RESI Localization Microscopy Datasets](https://zenodo.org/records/7795826)。从另一档案的第 87 和 90 个索引成员提取选区号、点号及平面坐标，详细文件名、字节摘要、单位推定和重复方式见[技术报告](resi/README.md)。同一细胞核的两种读出，不能当独立细胞。两项研究有共同作者，不主张独立实验室验证。

两套档案按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 标识署名。此处为数值子集、格式和单位转换、重新配对、交互展示及派生统计。原始档案使用成员级解压和校验，未声称下载或复核全部归档。原作者没有为本次分析背书。

## 完整模拟坐标

[Maria Theiss 等，Simulating structurally variable nuclear pore complexes for microscopy](https://doi.org/10.1093/bioinformatics/btad587) · [公开全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10570993/) · [BioStudies S-BSST1058](https://www.ebi.ac.uk/biostudies/studies/S-BSST1058) · [九个包及文件摘要](simulation/sources.csv)。复核时请遵循 [EMBL-EBI 使用条款](https://www.ebi.ac.uk/about/terms-of-use/)。

本次模拟坐标来自九个已有 CIR4MICS Nup96-C 条件。归档没有实际标记成败或实验误差标签。本包只附派生汇总和必要的数值示例。对内及其他两点的极值摘自前项的穷举检查，见[18 条极值](source/extremes.csv)。配对参考、遮挡、噪声、迁移约束均由本次或前项计算定义。

## 几何与方法优先权

- [Evans 与 Sember，2008，技术报告第 6 节](https://www.cs.ubc.ca/sites/default/files/tr/2008/TR-2008-17_0.pdf#page=5)给出不确定圆盘的保证最近邻区域和双曲线边界。
- [Tobias Emrich，博士论文第 6 章，特别是第 75 至 76 页](https://edoc.ub.uni-muenchen.de/16028/13/Emrich_Tobias.pdf#page=91)已用查询球边界的全角度比较处理三个不确定区域。这里仅讨论等半径圆盘，另一项相关工作为[Emrich 等，SSDBM 2010](https://doi.org/10.1007/978-3-642-13818-8_35)。
- 既有几何问题、核孔模拟与成像方法属于前人工作。本项给出便于复算的等半径三次式、双向互近邻的最小失效实例、逐记录判断，以及在两套核孔档案中对稳定性和再次成对的分开检验。没有完成覆盖所有学科和语言的优先权检索，不声称首创。

本地研究稿没有指定真人作者、独立验证声明或投稿信息。
