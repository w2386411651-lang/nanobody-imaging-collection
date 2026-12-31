# 资料来源、先例及本次分析的范围

## 研究资料

- Susanne C. M. Reinhardt、Luciano A. Masullo 等，[Ångström-resolution fluorescence microscopy](https://doi.org/10.1038/s41586-023-05925-9)，Nature，2023。[图 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC10208979/#Fig2)展示由抗 GFP 纳米抗体标记的 Nup96-mEGFP。原文侧重三维结构平均和分辨率。[扩展图 7](https://pmc.ncbi.nlm.nih.gov/articles/PMC10208979/#Fig11)包含近邻分布和对两个环的平均结构比较。本次没有重建原作的结构平均，新增的是逐个选区中端点身份能否再次成对以及平面投影造成的选择变化。
- [采集说明](https://pmc.ncbi.nlm.nih.gov/articles/PMC10208979/#Sec17)和[同核分析](https://pmc.ncbi.nlm.nih.gov/articles/PMC10208979/#Sec33)说明常规采集和后续四轮同属一个细胞核，四轮读出不同标签子集。[配准](https://pmc.ncbi.nlm.nih.gov/articles/PMC10208979/#Sec23)、[三维聚类](https://pmc.ncbi.nlm.nih.gov/articles/PMC10208979/#Sec25)、[坐标平均](https://pmc.ncbi.nlm.nih.gov/articles/PMC10208979/#Sec26)均在本研究之前。因此本次拟合没有用 z，仍不能视 z 为完全独立的观测。[扩展图 6](https://pmc.ncbi.nlm.nih.gov/articles/PMC10208979/#Fig10)对展示色标采用局部高度零点。本次保留存档高度，主要统计采用同组选区内两点之差。
- Ralf Jungmann，[RESI Localization Microscopy Datasets](https://zenodo.org/records/7795826)，2023。[六个档案成员的文件名、行数与 SHA-256](source/members.csv)。沿用第 77 项已读取并按成员校验的档案子集，未声称下载整包。使用 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 署名。提取数字字段、改为 CSV、增加行号、按完整记录找回轮次、换算单位、重做匹配与图表。原作者没有为本次分析背书。
- [Picasso 文件格式](https://picassosr.readthedocs.io/en/latest/files.html)中关于 1.0 以前文件的说明，结合[仪器像素标定](https://pmc.ncbi.nlm.nih.gov/articles/PMC10208979/#Sec20)，支持平面像素乘 130、轴向按纳米解释。原表的 /locs 没有直接的单位属性，仍需保留假设。另给缩放 z 的敏感性分析。没有把点号跨两张表直接当作分子标识。

## 方法基础与范围

- [Nup96 定量成像参照研究](https://pmc.ncbi.nlm.nih.gov/articles/mid/EMS84044/)已经讨论核孔的多层几何。此处不把大高度差直接指定为相对两个环，也不把所有三维邻点指定为某一结构单元。
- [Drory 等，Best Buddies Registration for Point Clouds](https://openaccess.thecvf.com/content/ACCV2020/papers/Drory_Best_Buddies_Registration_for_Point_Clouds_ACCV_2020_paper.pdf)已经以互近邻作为点云配准依据。[平移下最近邻图的叠加](https://arxiv.org/pdf/1411.7273#page=27)是相关的计算几何背景。本项对同组两次读出中已成对的两个端点同时建立双向约束，给连续平移的上界、所有最优点对清单，以及有界共同偏移下的同时保留数。
- [三维标记的配准研究图 3c](https://pmc.ncbi.nlm.nih.gov/articles/PMC3599789/)已有留出基准点的验证。这里留出整个区域，端点对应本身未知，不能报告已测得真实配准误差。[轴向位置与横向畸变的关联](https://doi.org/10.1371/journal.pone.0142949)另说明为何不宜预设不同坐标轴在物理上独立。
- 第 77 项的两个单侧临界半径仅用于回看 173 对。本包附[既有临界值](source/local_bounds.csv)，不重新推导单点位移模型。第 78 项的共同平移模型只移动 D 全场，两种模型的 2 纳米含义不同。

本次以已有公开档案的计算研究推进前期成像评价。未检查所有专利和所有语种文献，不能声称优先权。计划、拟合、复算与写作有 
