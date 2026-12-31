# 核查依据与引文

[研究报告](研究结果.md) · [技术说明](proof.md) · [复核步骤](README.md)

## 版本链

- [Mao 等正式论文](https://pubs.acs.org/doi/10.1021/acsami.5c19073)，[正式工作簿](https://ndownloader.figshare.com/files/61202867) S8、S10、S11 与 S12。四表中 Tm-118 的名称、参考值、NBsTem_Tm 值依次一致。S11 和 S12 读取右半部分。S10、S11、S12 分别给出 DeepSTABp、TEMPRO、NanoMelt。工作簿 SHA-256 为 `c81cf4a2f564607b1ee8da243c4dc7a7df5149b27582a5097bf75c3a0eb2864e`。[配套说明第 4 页](https://ndownloader.figshare.com/files/61202861#page=4)的外部数据年份为 2022—2024 年。文件散列为 `9ca1256929e0c9d6dec6af388255d0e0d00cb31303fab16dfe98b9044e3e53ee`。
- 2024 年 12 月 13 日公开的 [Tm_updating.csv](https://github.com/jourmore/NBsTem/blob/0510776dbfca7dcde819ace94cb2f7fec1a5da87/FASTA_CSV/Tm_updating.csv)，Git 文件标识 `a54446e92d5de50a31c1fcd2d5185eb285617b21`。使用名称、参考温度、引文。它只有工作表级别的证据。后 253 项的起点取自 514 项与正式训练表规模一致的分界，并未把它们全部认定为外测数据。
- 2025 年 2 月 20 日归档的 [Tm131.csv](https://github.com/jourmore/NBsTem/blob/175e307085d0d20b5ca1fc857f56cbb584732e99/FASTA_CSV/Tm131.csv)，Git 文件标识 `b6a84f657e86fc1b53eb5f430282e2451a289dbb`。使用首栏标识和第 3、4、6、8 栏数值。忽略内置误差列，全部重算。可参见 [4 月 24 日仓库更新](https://github.com/jourmore/NBsTem/commit/54bcb4af1f1aa920b008410b16b012cb75b2f96c)。早期档案的名称与行数会随提交变化，复核须使用上述版本。
- 目录标识沿用 [TEMPRO 论文](https://www.nature.com/articles/s41598-024-70101-6)及其[历史归档](https://github.com/Jerome-Alvarez/TEMPRO/blob/e28e7f34559cd5a552c43cf7a4e4bb44cdfa69bb/paper_results.zip)中的命名方式。这里只检查是否具有整段 sdab 加数字的目录标识。该标识不证明参与过训练。未找到能逐项解释 131 到 118 行差异的公开取舍表，不排除其他资料另有说明。

## 原始读数与 2024 年工作表

以下使用论文内表格的顺序。所有行号从 1 开始，不含表头。先由标识配对，再看参考值，在原表里出现同样的数值只核查一次。没有重新测量。原文数据各归相应来源。

| 代号 | 原始来源与版本 | 2024 年工作表行号 | Tm-118 行号 | 规则 |
|---|---|---|---|---|
| A | [Wagner 等，图 1D](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2023.1264179/full#F1)，[归档 PDF 第 3 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC10757926.1/PMC10757926.1.pdf#page=3) | 712–725 | 1、96–107 | 图上第一个温度统计列的均值。标签忽略大小写。原图第 13 行只出现在旧工作表。图上的三次技术重复计一条。 |
| B | [Zeven 等，表 1](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2023.1268900/full#T1)，[原始 XML](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2023.1268900/xml) | 660–668 | 78–86 | 按两段表头下的五位编号，加统一前缀，取第 4 列首个读数。 |
| C | [Kandalaft 等，2015，表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC4768215/#Tab1)，[归档 XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC4768215.1/PMC4768215.1.xml) | 519–527 | 69–77 | 首栏只统一上下标、大小写和横线形式。核对 9 行第 4 栏。原文 DOI 尾号为 1。 |
| E | [Yonehara 等，表 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC9852558/#tbl2)，[归档 XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC9852558.1/PMC9852558.1.xml) | 684–685 | 91、92 | 前两行去除通用的 Clone 字样，剩余标识一致。取第 2 列。2022 年 12 月 15 日在线、2023 年编卷。 |

D 是核查后排除的书目线索。[Dal Maso 等图 2](https://www.nature.com/articles/s41467-025-60134-4#Fig2)涉及相对变化。通用编号单独出现不足以对应表内的绝对温度。第 114 行在无目录编号组中两列相等，未获上述四篇原文支持。

A 的图像页为按图中数字转录，已对照页面核查，另与 2024 年的 14 条历史数据逐个比对。原始 PDF 的 SHA-256 为 `0a3542add143fa45b801f6141043bc5d2ae37b451bdd10cec2734719e24ec9b2`。B、C、E 的 XML 版本摘要写入 [extract.py](extract.py)。2024 年稿漏写或变化的引文没有直接改回原表，单独保留一致标记。以 2024 年稿作交叉对照，不能把它作为独立验证。
