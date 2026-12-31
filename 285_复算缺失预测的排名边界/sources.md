# 文献和历史版本

[主报告](研究结果.md) · [分析顺序](plan.md) · [数学依据](proof.md) · [复核](README.md)

## 发表资料和时间顺序

[Mao 等，ACS Applied Materials & Interfaces，2026](https://pubs.acs.org/doi/10.1021/acsami.5c19073)，[补充工作簿](https://ndownloader.figshare.com/files/61202867)的 S12 表左侧为 83 行，右侧为 118 行。工作簿 SHA-256 为 `c81cf4a2f564607b1ee8da243c4dc7a7df5149b27582a5097bf75c3a0eb2864e`。左侧从第 3 行开始的 B 至 E 栏是名称、参考值、NBsTem_Tm、NanoMelt。右侧 H 至 K 栏同序。[配套说明第 3 至 4 页](https://ndownloader.figshare.com/files/61202861#page=3)说明训练集、测试集和数据年代。查阅的公开材料没有给出足以逐项核查的 131 行至 118 行取舍说明。未取得期刊正文中全部方法文字，不能推断正文一定没有解释。

下列版本均来自作者公开项目，日期按 UTC。以固定提交和文件内容标识区分，不能用仓库最新版本替代。文件标识是 Git 对象标识，不是对数据独立性的判断。

| 档案 | Git 文件标识 |
|---|---|
| 2024 年 12 月 [143 行](https://github.com/jourmore/NBsTem/blob/49c3e13560a76c0c47003686685040fd2bf6ea2f/FASTA_CSV/Test_set-Tm-143.csv) | 8bd31313ca54851d0fc99127352d2f6af171a2ad |
| 同版 [142 行](https://github.com/jourmore/NBsTem/blob/49c3e13560a76c0c47003686685040fd2bf6ea2f/FASTA_CSV/Test_set-Tm-142.csv) | ab4224b6ed37be3125f2abf1790376ac61762261 |
| 2024 年 12 月 13 日 [767 行](https://github.com/jourmore/NBsTem/blob/0510776dbfca7dcde819ace94cb2f7fec1a5da87/FASTA_CSV/Tm_updating.csv) | a54446e92d5de50a31c1fcd2d5185eb285617b21 |
| 2025 年 2 月 19 日 [131 行](https://github.com/jourmore/NBsTem/blob/ca7d2476f9f254e838c071893688c3c2d0cdad59/FASTA_CSV/Tm131.csv)及[次日版本](https://github.com/jourmore/NBsTem/blob/175e307085d0d20b5ca1fc857f56cbb584732e99/FASTA_CSV/Tm131.csv) | b6a84f657e86fc1b53eb5f430282e2451a289dbb |
| 2 月 19 日 [83 行](https://github.com/jourmore/NBsTem/blob/ca7d2476f9f254e838c071893688c3c2d0cdad59/FASTA_CSV/Tm83.csv) | 97291fd4d486adfbbf96ae866d64f57f74ee1c20 |
| [2 月 21 日](https://github.com/jourmore/NBsTem/blob/5abc2264dd996f2291ae662337604a95209b468d/Data/Tm131.csv)和 [3 月 5 日](https://github.com/jourmore/NBsTem/blob/2831fd5d2de337d02c33fc6dc89efc6f8a7e7d56/Data/Tm131.csv)的 131 行 | ebfaebe190c98d633c6923d4761ab4edef2cc634 |
| 4 月 24 日 [11:35:27 变更](https://github.com/jourmore/NBsTem/commit/54bcb4af1f1aa920b008410b16b012cb75b2f96c)和[随后重传的 118 行](https://github.com/jourmore/NBsTem/blob/d8d873870814358caa494eadb6f058c86dc70c8a/Data/Tm118.csv) | 19381c0692d1edc30a059b906dcfa40f819850d5 |

2 月的 Tm83.csv 首列为名称，第 3 至 5 列依次为参考值、NanoMelt、NBsTem_Tm。旧版 131 行的第 3、4、6、8 列依次为参考值、NBsTem_Tm、DeepSTABp、TEMPRO。两张表的行号以首条数据为 1。日期与文件发布先后不证明预测计算先后。对较早的 143 和 142 行名单仅检查标识覆盖，分别只有 129 和 128 个不同名称。两个版本各能覆盖 13 个未保留标识中的 12 个，不能据此重建逐行沿革。

## 名称对照和参考值

[Ramon 等的 NanoMelt 论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11730357/)及其公开归档。两份 640 行表按名称栏，83 行表按首列标识，均去首尾空白并忽略大小写。表内别名未作推断。

- nm1 使用[数据集目录的 640 行](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/datasets/NanoMelt_640_nanobody_apparent_melting_temperatures.csv)。nm2 使用[笔记目录的 640 行](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/notebooks/data/dataset_640.csv)。
- n83 使用[83 行外测资料](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/datasets/NanoMelt_83_external_dataset.csv)，a83 使用[另一历史版本](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/c11ec430ba75d0ff851cb462e6b3443db6d227fd/datasets/NanoMelt_83_external_dataset.csv)。feb83 为 Mao 团队的 2 月表，early 为上述 767 行工作表。
- [Alvarez 与 Dean，2024](https://www.nature.com/articles/s41598-024-70101-6)和 [TEMPRO 归档](https://github.com/Jerome-Alvarez/TEMPRO/blob/e28e7f34559cd5a552c43cf7a4e4bb44cdfa69bb/paper_results.zip)提供替代数值。第 47 项整理的 567 行目录摘要 SHA-256 为 `aebc6f84114b339960140a805376e03bbc2939d62ac64bbebe4fa73e66f26539`。62 个编号全部能指到目录，仍不等于同一测量。
- 既有 46 对行号来自第 46 项的 prior.csv，SHA-256 为 `3cb0861a37e15317f796aa7cf4d5b0eb32637ac75f242e32e82a2bb4afe390b5`。该对应源于此前已完成的输入字段核对，本项把行号作为既有信息，不重新匹配分子，也不按数值相等选择配对。45 条核心另有编号与书目对应。这项对应是历史资料假设，主分析 131 行的数学边界不依赖它。

第 48 项追到的 33 个温度来自 [Wagner 图 1D](https://doi.org/10.3389/fimmu.2023.1264179)、[Zeven 表 1](https://doi.org/10.3389/fimmu.2023.1268900)、[Kandalaft 表 1](https://doi.org/10.1007/s00253-015-6594-1) 和 [Yonehara 表 2](https://doi.org/10.1016/j.jbc.2022.102804)。其中除去可追溯至 2015 年的 9 条得到 24 条。以上资料仅用于核对既有记录和统计分析。
