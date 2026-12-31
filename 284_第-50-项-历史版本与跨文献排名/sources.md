# 资料版本和数据口径

[研究报告](研究结果.md)　[复核说明](README.md)　[来源分组](source/sources.csv)

## 早期表与正式补充材料

[Mao 等原文](https://pubs.acs.org/doi/10.1021/acsami.5c19073)的[补充表 S11、S12](https://doi.org/10.1021/acsami.5c19073.s003)对应[归档文件](https://ndownloader.figshare.com/files/61202867)。只读表内已发布字段。S12 左侧 B3:E85 用于 83 行对照，右侧 H3:K120 检查另一组 118 条的名称。S11 的 B3:E8 用于 6 行对照。

早期记录为 2025 年 2 月 19 日提交的 [Tm83.csv](https://github.com/jourmore/NBsTem/blob/ca7d2476f9f254e838c071893688c3c2d0cdad59/FASTA_CSV/Tm83.csv)、[Tm6.csv](https://github.com/jourmore/NBsTem/blob/ca7d2476f9f254e838c071893688c3c2d0cdad59/FASTA_CSV/Tm6.csv) 和 [Tm131.csv](https://github.com/jourmore/NBsTem/blob/ca7d2476f9f254e838c071893688c3c2d0cdad59/FASTA_CSV/Tm131.csv)。六行表的 TEMPRO 与 TEMPRO_original 两列分开保留。使用早期 131 行表只作行名和数字交集检查。查阅的[公开仓库说明及发布记录](https://github.com/jourmore/NBsTem/releases)未能确认两份预测表差异的具体成因。未取得 ACS 付费正文做全文排查。

## 具名日志与引用来源

[Ramon 等原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11730357/)与[NanoMelt 的外部评测名册](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/datasets/NanoMelt_83_external_dataset.csv)。跳过名册前三行，以标识、参考温度、方法与来源字段对应。移去 DOI 链接前缀，忽略首尾空白与大小写，按首次出现编码 D01 至 D14。未把 U1、U2、U3 当作经核实的三篇研究。[D13](https://doi.org/10.1101/2024.08.28.609651) 和 [D14](https://doi.org/10.1101/2024.09.15.612864) 的原始引文为 10.1101 编号，额外排除两条引文重算。各 DOI 字符串不重复，无法以此保证实验互相独立或穷尽不同稿本的对应关系。

[2025 年 1 月具名输出](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/c11ec430ba75d0ff851cb462e6b3443db6d227fd/notebooks/ext_test_set_study.ipynb)和[2026 年 7 月具名输出](https://gitlab.doc.ic.ac.uk/sormanni-lab/nanomelt/-/blob/dc6a141f767aa1d913eb439b49f4df3563feca25/notebooks/ext_test_set_study.ipynb)仅读取已保存的打印结果，不运行笔记本。另核验其所列误差等于对应预测与参考差的绝对值。两版只在第 3、4、5 行有变化。原表对照的数值重排关系按整列验证，没有按相近数值寻找身份。

[Alvarez 等表 4 和图 9](https://www.nature.com/articles/s41598-024-70101-6#Tab4)使用[公开 XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC11330463.1/PMC11330463.1.xml)中 Actual Tm 的中心值及三列预测。相关平方为含截距一元回归的拟合优度，等于 Pearson 相关系数平方，不能解释成原始预测的 1−SSE/SST。原始 6 个实测中心值与两份历史记录按顺序吻合，但没有据此给不同档案的记录认定分子身份。

## 复用的匿名行号

[行号标记](source/links83.csv)来自第 49 项 source/version83.csv 的 row118 非空状态。核对全部 83 个行号、参考值、原表对照及两个版本数字一致后，只保留是否有对应行。该来源表 SHA-256 为 10e6a09436a113b449ae61492edadb7579a77e9cdf2601c610d13b19e6f0df56。与第 49 项共享上游数据。12 月 12 日的 Tm83 核查已经描述位置关系，该处不主张首创。

## 可选档案核验用的本地文件名与 SHA-256

用于 [extract.py](extract.py) 的文件如下。原始第三方工作簿和笔记本不随包分发。表内已发布的必要数字见 [83 行](source/scores83.csv)与[6 行](source/scores6.csv)。

| 文件 | SHA-256 |
|---|---|
| acs_61202867.xlsx | c81cf4a2f564607b1ee8da243c4dc7a7df5149b27582a5097bf75c3a0eb2864e |
| feb83.csv | 121d622d8c3d6eda8f5d1f1ed739d10b86a55521cca9df455de962ad989b7e2d |
| six.csv | b8730eafaf5609aefc574e4e54726eb5537e5c43fceae061b582143e2d7c82a4 |
| feb19.csv | 05ebcd1cae8970d2660dbda9adf3c6ff89b29aa3af276be1a2dbfbc41dde8bab |
| NanoMelt_83_external_dataset.csv | d6e74f91dab98beacfe87413c4a194995adda322473b8b67aa137f22e3f9e52f |
| ext_202501.ipynb | 170a4fb517e079ea88987c3d092d59d3ca431cbbaac2c9ee2ea23ecea4dc8abb |
| ext_test_set_study.ipynb | 819da771fea56426f394fe93bcfe4881f0b4308dd7fa086c29a2dd9c4f8cd377 |
| tempro.xml | e49e8a2474a3866495ae7163bcc4677e412feb03e9357f7ef06c3c0aa2d62505 |
