# 文献、数据来源与限制

[完整报告](研究结果.md)　[复核步骤](README.md)

## 数据出处

- [Ramon 等，NanoMelt](https://doi.org/10.1080/19420862.2024.2442750)的[全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11730357/)说明对来自 Kunz 等的 64 例原始数据重新分析，并另选六个对照进行复测。文中介绍优先分别拟合两条强度再取平均，需要时使用比值。不能从文中的总体占比反推这 64 例中每条的处理方式。原作者并未提出通过温差辨认身份的任务。这是本研究设计的压力测试。
- [Kunz 等，2018](https://www.nature.com/articles/s41598-018-26338-z)给出不同条件的表观热转变结果，讨论比值、聚集以及读出。其图 1、图 4 和方法段是原始语境。同一 DOI、同一名称和同一大类仪器不足以把两个数追到同一次扫描。本文没有用温差反推具体实验条件。
- [NbThermo 论文](https://doi.org/10.1093/database/baad021)说明人工汇集和按技术分类的温度读数。用作比较的两份快照均为 548 行，不能代表文章提及的全部 564 行或在线数据库此后的版本。[开发者档案](https://github.com/Valdes-Tresanco-MS/NbThermo/blob/f035d6266e247fa2dec8d7fc5135ba9519206604/src/app/dashboard/data/database.json)的文件摘要以 034ca70c 开头，与 NanoMelt 内嵌快照的文件摘要不同。按 2018 年文献 DOI 筛出 67 个编号，两份快照的 Info 与 Tm 字段按编号逐一相等。该检查是同源版本一致性核查。

## 输入与匹配

全部 NanoMelt 文件固定在 [dc6a141f 的目录](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/tree/dc6a141f767aa1d913eb439b49f4df3563feca25/notebooks/data)。下面为文件直达位置。哈希值见 extract.py。

- [补图 S2 配对表](https://gitlab.doc.ic.ac.uk/api/v4/projects/sormanni-lab%2Fnanomelt/repository/files/notebooks%2Fdata%2Fpatrick_ratio_fitting.csv/raw?ref=dc6a141f767aa1d913eb439b49f4df3563feca25)中两列温度来自同一绘图文件。通过[绘图记录](https://gitlab.doc.ic.ac.uk/api/v4/projects/sormanni-lab%2Fnanomelt/repository/files/notebooks%2Fpatrick_vs_aubin.ipynb/raw?ref=dc6a141f767aa1d913eb439b49f4df3563feca25)确认早期列与复测列的含义。只读文本，未执行来源代码。文中“早期参照”专指文件中标记为 Patrick 的值，未得到 Kunz 实验室的逐次原始强度来独立重建这一列。
- [复测工作簿](https://gitlab.doc.ic.ac.uk/api/v4/projects/sormanni-lab%2Fnanomelt/repository/files/notebooks%2Fdata%2FProm_2deg_Patricks.xlsx/raw?ref=dc6a141f767aa1d913eb439b49f4df3563feca25)取 330nm、350nm、Ratio 三个工作表 B4:H868。六列标识依次连接至表中六行，温度轴完全相同。各列 865 点，22–95°C。按原顺序核查三表的位置编号与名称。工作簿的比值和逐温重算值相对差最大约 0.00297%。分析使用重算值。逐列与第 36 项的 94 个数值档案在共同温度轴插值后作均值归一化比较，最近的强度最大差至少为均值的 4.12%，未发现整条数值重复，不能据此排除所有同源关系。
- [基准表](https://gitlab.doc.ic.ac.uk/api/v4/projects/sormanni-lab%2Fnanomelt/repository/files/notebooks%2Fdata%2Fdataset_640.csv/raw?ref=dc6a141f767aa1d913eb439b49f4df3563feca25)取 source 为 stAbPred_patrick 的 64 行，先剔除补图 S2 的六个样品，其余按 ID 与[内嵌数据库](https://gitlab.doc.ic.ac.uk/api/v4/projects/sormanni-lab%2Fnanomelt/repository/files/notebooks%2Fdata%2FNbThermo_database.json/raw?ref=dc6a141f767aa1d913eb439b49f4df3563feca25)比对名称、文献和 nanoDSF 读数。未用其他技术补缺。数据只在本地核查，不含分子设计、序列或实验流程。编号来自档案，各数据使用权归原作者和发布方。
- 独立公开档案检索还检查了 [Kopp 等](https://doi.org/10.1038/s41467-023-43707-z)的[来源数据](https://pmc-oa-opendata.s3.amazonaws.com/PMC10692205.1/41467_2023_43707_MOESM4_ESM.zip)，SI Fig. 3 有比值和导数，未找到两条单通道同列原值。[MoltenProt 演示数据](https://github.com/kvr2007/moltenprot/blob/c50aa20d99e58b15cf9199f6637fda81a247a865/moltenprot/demo_data/Ratio_F330_F350_Scattering48.xlsx)有双通道，未确认是纳米抗体。两者都没有纳入本项的验证数据。定向检索可能有遗漏。

## 数学先例

[Felsner、Müller 与 Wernisch 的期刊论文](https://doi.org/10.1016/S0166-218X(96)00013-3)及[作者全文第 5 节](https://page.math.tu-berlin.de/~felsner/Paper/traps.pdf#page=10)给出矩形偏序的反链方法。第二列反号后，每行可行区间成为一个矩形。最大无冲突子集是最大反链。另见[匹配与链分解](https://www-sop.inria.fr/members/Frederic.Giroire/teaching/ubinet/pdfs/ubinet.pdf#page=84)。本文用等半径时的直接排序构造和逐行可验的证据。凸代价的一维同序匹配与[一维最优传输](https://cermics-lab.enpc.fr/wp-content/uploads/2024/01/Nenna_introduction_to_Optimal_Transport.pdf)相关。

[Žoldák 等](https://doi.org/10.1002/pro.3170)已讨论比值读出的偏移问题。[Augustijn 等](https://doi.org/10.1016/j.ejpb.2019.06.001)已讨论综合荧光读数的拟合。本项把第 37 项的尺度区间证明用于指定参照的最小偏差，并查明这种得分在六例中无法恢复原配对。没有把这些已有数学或物理方法列作首创。
