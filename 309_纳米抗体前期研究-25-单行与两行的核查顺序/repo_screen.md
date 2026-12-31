# 公开数据仓库与 eLife、PLOS 附件筛查

2026 年 12 月 28 日。依照[事前问题和选择规则](plan.md)核对来源，不运行任何拟合或删行比较。以下为目的性检索，不代表完整数据库普查。

## 纳入一份独立的微量热泳数据

Tatsiana Charnavets，捷克科学院生物技术研究所。[Interaction of hen egg white lysozyme with B09 nanobody](https://mbdb-data.org/mst/5s81t-w6s49)，MBDB，2025 年 1 月 24 日开放。DOI [10.71479/5s81t-w6s49](https://doi.org/10.71479/5s81t-w6s49)。数据库[元数据](https://mbdb-data.org/api/records/mst/5s81t-w6s49)标注 [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/)。

- [原始下载地址](https://mbdb-data.org/api/records/mst/5s81t-w6s49/files/Lys%20VHH%20B09%2025%20nM%20Lys100uM%20max_CompareResultsRawData.xlsx/content) · [本地原件](source/B09_CompareResultsRawData.xlsx) · [提取程序](repo_read.py) · [原值表](source/repo.json)。原件改了本地文件名，文件字节未变。长 14,870 字节，SHA-256 为 `a1e38d5f6a952a591535a3ce27405b981931c89aadbbba272f728b4c5e167ae2`。
- Export 页 A45:A60 为 16 个不同非负浓度，单位 nM，B45:B60 为仪器软件导出的 16 个响应点。两张工作簿内嵌图的纵轴都写 Fnorm [‰]，观测系列都引用该区间。C 列是 Err-Values，未用作重复或同时置信区间。Fit-Values 页是连续拟合值，不能当作实测。另一份时间序列附件未分析。
- 数据库的 48 条测量记录每个浓度恰有三个编号。逐个换算 µM 至 nM 后与工作簿 16 处横坐标全部一致。原件文件名含 100uM，但工作簿 B13、A60 及记录均指向最高 130 µM。采用实际数值单元格，保留其原始十进制精度。工作簿只有单个汇总响应，无法确认每个编号是否进入该点估计，也不作三次独立实验推断。
- 文件中的配体为鸡蛋清溶菌酶，固定对象为 B09 纳米抗体。仪器拟合端点 B36（结合态）小于 B37（未结合态），浓度响应按下降方向处理。原值表保留 B 列原始数字，主分析另以 B37 减 B 列把方向转为上升。B37 为软件估计的 929.479610268114 ‰，不视为独立的实测零点。加减常数不改变自由截距模型的误差，但可能改变非负截距模型。此处是信号层面的形状对照，既未证明 Fnorm 与分子占有率成正比，也不把作者含质量守恒项的拟合模型等同于本项目模型。
- 提取程序按 XML 十进制转为有理数，另用 openpyxl 只读模式和十进制数值逐格复核 A、B 列与相应行号，32 个数字完全一致。运行 `python -B repo_read.py` 只需标准库。输出键 MST_B09，行格式为浓度、工作表行号和单个原响应构成的列表。导出 SHA-256 为 `11b24d5e3b9ed4fe8943f07a035d31beee2a19fa2e9ae89bf2c46ed2e69f545b`。

## 检索范围与近似候选

检索入口包括 DataCite、Europe PMC、eLife、PLOS、Figshare、Zenodo、Dryad、OSF。DataCite 检索标题中的 nanobody、nanobodies 或 VHH，资源类型限 Dataset，排除结构数据库前缀 10.2210 与 10.15785 后返回 373 条记录。Europe PMC 检索相同题名或摘要词，期刊限 eLife、PLOS Biology、PLOS ONE 或 PLOS Genetics 且开放获取，返回 156 条记录。以上是筛查入口的条目数，含非相关与版本重复记录。依据题名、摘要、附件类型及原表字段继续检查。上轮已用工作簿不再纳入。

|近似来源|选择依据|
|---|---|
|[PLOS ONE，PRL-3，S1 表](https://doi.org/10.1371/journal.pone.0285964.s001)|七个分组虽有六档非零浓度，但 BLI 主表按时间记录，另表为逐浓度拟合参数。没有作者给定的单一实测响应终点。不自行挑取时刻。|
|[PLOS ONE，dysferlin，图 1A](https://doi.org/10.1371/journal.pone.0364496)|图示结合曲线。三个电子表分别为质谱鉴定、定量及功能富集，未见该曲线数值表。|
|[eLife，肌联蛋白图 3](https://elifesciences.org/articles/79343/figures)|图 3B 为结合与解离时间过程，图 3 源数据的说明指向蛋白凝胶。|
|[eLife，EPS15，图 3 补图 1](https://elifesciences.org/articles/41768/figures)|有定量滴定图，但 PMC 公开附件目录未见逐点电子表。|
|[eLife，人 ASIC1a，来源页](https://elifesciences.org/articles/67115/figures)|电子表为不同纳米抗体筛查及电流读出，未找到同一配对的合格直接结合浓度曲线。|
|[Mendeley，白蛋白结合 VHH](https://doi.org/10.17632/jc4ncn3r8v.2)|仓库摘要说明 SPR 传感曲线。未确认可直接提取的平衡读数。|
|[Zenodo，GCase](https://doi.org/10.5281/zenodo.11084812)和 [CCR7](https://doi.org/10.5281/zenodo.3568028)|可读取 DataCite 摘要，未能通过仓库接口核验原工作簿，未作不存在数据的判断。|

除 MBDB 一组外，本支未取得其他满足记录要求的公开原始数值表。不能把未取得数据解释成其他实验未出现相关现象。
