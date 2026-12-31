# 证据与此前工作的联系

[复算方式](README.md) · [数学附录](methods.md) · [第 67 项解释更正](correction.md)

## 评分和标签

- [Mao 等目录中的 S12](https://pubs.acs.org/doi/abs/10.1021/acsami.5c19073)对应[归档工作簿](https://ndownloader.figshare.com/files/61202867)。早期结果为 2025 年 2 月的 [Tm83.csv](https://github.com/jourmore/NBsTem/blob/ca7d2476f9f254e838c071893688c3c2d0cdad59/FASTA_CSV/Tm83.csv)。原作将这部分列为外测。没有另行核实所有记录的训练隔离，未能确定两版预测不同的原因。
- [Ramon 等图 6](https://pmc.ncbi.nlm.nih.gov/articles/PMC11730357/)及[名册](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/datasets/NanoMelt_83_external_dataset.csv)用于分组。按第 67 项匿名外表原顺序取 9 个多行 DOI 组，保留相同行号。D03、D04、D06、D08、D09、D10、D12、D13、D14 分别有 3、11、2、5、11、16、6、3、8 条。名册 CD、DSC、DSF、nanoDSF 四类对应 4、2、2、1 篇。五个单行 DOI 和十三条其他标签保持不纳入。测法分类沿用名册，不能代替逐条原始实验的来源说明。
- 第 46 项对一篇[原始论文表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC5466252/#tbl0005)的两列数值已作核对。本研究只复用该项的匿名相容类别与重复映射标记。按共同的 row83 行号加入 compat、repeat。两条记录指向同一原表行，所以另在 unique 情境移除这两条。compat 表示与哪列数字相等，不能证明测量过程。其余文献按名册保留，不假定它们的标签都正确。
- [本次匿名评分输入](source/scores.csv)包括原行号、文献组、名册标签、参考数、两列评分数、相容类别和重复映射。[基准表](source/baseline.csv)仅用于独立复现前一项的汇总值，不参与上限运算。

## 两幅图中可交叉核验的读数

[Kunz 等论文图 3B、3C](https://pmc.ncbi.nlm.nih.gov/articles/PMC5548252/)的图注确认两图对同一批记录使用染料法与内源荧光法。原作者还讨论了缓冲背景差异等解释。两图的条件不完全相同，面板差并不单指仪器差异。图中标注的 2.3°C 对应原文比较，与本研究每行读图的 C 减 B 差值是两个不同的量。

沿用第 47 项固定的[作者稿第 19 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC5548252.1/PMC5548252.1.pdf#page=19)坐标与第 46、47 项保留的交叉编号。原始画面 2096 × 1353。先按图例与归档标识确定位置，未按数值远近寻找对应。本轮复查两幅坐标轴和原位置标记。原图每幅有 8 个横轴位置、各有两种标记。能够接回主评分表的是其中 9 个标记，涵盖不同位置与标记类型，不能把它们说成 9 个独立的横轴对象。两图各有一处中心受遮挡且落在不同记录上，两图共同可辨者共 7 个。对于灰点无法单独取中心的情形，外框只作灵敏度假设。

[坐标](source/geometry.csv)按 panel 与 row118 联接[配对评分](source/paired.csv)。早期和正式取自同一 Tm-83 评分档案，log 取自 [2025 年 1 月具名日志](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/c11ec430ba75d0ff851cb462e6b3443db6d227fd/notebooks/ext_test_set_study.ipynb)。另有 S12 右侧 Tm-118 归档列的六种成对比较，限定在上述交叉行。[TEMPRO 归档](https://github.com/Jerome-Alvarez/TEMPRO/blob/e28e7f34559cd5a552c43cf7a4e4bb44cdfa69bb/paper_results.zip)提供早期目录线索，不据此认定各数据集互相独立。

## 本地上游文件和 SHA-256

本包只含完成数值复核所需的匿名字段。先前专题已提取表格和读图坐标。本次直接重读对应文件并核对行数、交叉键及指定列。相同历史记录没有另计为独立实验。

    77462d394ca34b772aa636946122df779d313c96039a9f1882e5176cd0b514c1  67/source/external.csv
    8270984ac4386d2fbf1a0d759ae5a0463b17ac0d1e19f2fbdd7c2bf91caa74e8  67/nested.csv
    ac05772ec2fceb8fdafb4f46be4c452b382077ed12a0d2a1d4e54b2f6d2c2b34  46/source/original.csv
    aab67c8a2ec2d52706406651eb489dd00637b0daff57dcef1f08a002ea98e957  47/source/geometry.csv
    b2ad299cc12f1e7ba6e9f2b4edeba661d42865900e49bf3fe26a7bc9682338e5  47/source/cross.csv
    09f7019e3fd5bb82841764a845d4b8acb8e23ca424d6f00f3f0d6fbb1ed7add3  47/source/external.csv
    b17e90867293b9c95a437b7aeb8af9647124d0d7898cf734bd1cd1b07d8ffcf9  Kunz 2017 作者稿

## 最接近的方法和数据

[Shorrocks 的顺序平均分解](https://doi.org/10.1007/s10888-011-9214-z)、[双因素固定效应与可识别性](https://bpb-us-e1.wpmucdn.com/blogs.cornell.edu/dist/4/7616/files/2017/10/abowd-creecy-kramarz-computation-1lh7f0p.pdf)、[完整集合划分的精确算法](https://www.sciencedirect.com/science/article/pii/S0004370215001423)均是已有工作。此前第 4 项看过图中部分点的排序，第 46 项和第 47 项核对过标签与读图依据，第 67 项给出固定测法优先的名次分解。本项把论文优先的贡献写成所有不重叠子集的可加函数，证明对这些历史分数的精确极值，再用两列配对读数直接重算分数。没有宣称通用算法首创。

公开资料检索还核对了 [Kunz 等 2018 年补表一](https://pmc-oa-opendata.s3.amazonaws.com/PMC5962586.1/41598_2018_26338_MOESM1_ESM.pdf#page=9)和 [NbThermo](https://doi.org/10.1093/database/baad021)的线索。现有补表不能证实此前汇编中全部双列读数的逐一对应，故不将其用作独立跨测法验证。检索没有覆盖未公开资料。
