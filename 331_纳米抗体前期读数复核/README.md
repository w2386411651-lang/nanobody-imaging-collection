# 纳米抗体前期读数复核

打开 [index.html](index.html) 查看本地交互图。无需网络。推荐先看[中文报告](研究结果.md)，再查[公式、证据和反例](数学核查.md)。本次只分析已公开的体外测量，不含临床疗效推断、实验步骤或分子设计。没有联系原作者或代用户发布。

## 材料与来源

- [分析前记录](plan.md)和[资料确认后的追加记录](additional.md)。最初关注同分母的单体与结合功能。可用的新资料直接提供了结合浓度或峰面积，故以它们优先。未把单臂构建体的纯度与亲和力截面数据混入。本次的分母问题是读到论文后追加的探索性分析。
- [原始数值转录](observed.json)的 peak 是 [McAdoo 等 2026 年](https://doi.org/10.1186/s41181-026-00469-5)正文结果，依次为另一张图的主峰、全图结合及未结合、两峰结合及未结合。每对数值分别是报告值和 ± 项，未自动假定它们的统计含义。controls 是两张常规抗体表中按原顺序的全部 10 行占比。正式版 XML、PDF 和补充 DOCX 已按[文件摘要](sources.json)核对。未取得[预印本](https://doi.org/10.64898/2026.01.23.699790)全文，不能判断版本间数字有无变化。
- H 为 [Hartmann 等表 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC6739820/#pro3712-tbl-0005)原行序，列依次为可溶百分比、总浓度 M、活性浓度 M、显示的活性百分比、第 2.4 节汇报的氧化形式占比、图 9 所列当量浓度 nM、图 9 面板。按名称手工核对 b 与 c 的对应，保留原文。
- R 是 [Ramos 等表 2](https://ojs.wiserpub.com/index.php/NAT/article/download/3482/1594#page=13)的全部四行，依次为总浓度 M、活性浓度 M、显示的活性百分比。根据出版商页面的检索结果及[全文镜像](https://www.researchgate.net/publication/373669549_Genetic_Incorporation_of_Non-canonical_Amino_Acids_in_Anti-HER2_VHH_Expression_and_Characterization)人工交叉核对。未下载或校验该 PDF 原件，无独立实验室复现之意。
- [浓度表](ratios.csv)中 joint 是两类舍入区间的交集。conditional_start 表示有可溶比例时按复溶基准换算的活性当量。空白表示资料缺失。未提供虚构的逐批实验记录。
- [完整结果](results.json)中 areas 采用百分数和百分点，activity 的份额及容差采用 0 至 1 的比例。areas 中 swap、sd_example 与 rounded_sd_example 是数学构造。它们和论文实测资料应当分开。

## 复算与审计

解压后在该目录以 Python 3.11 或更新版运行，不要关闭断言。核心计算只用标准库，以下命令无需联网。重建会覆盖同名派生文件，建议在副本上运行。

```text
python run.py
python tests.py
python refresh.py
```

测试包括 2940 个网格情景，101 个可行区间构造，两个标准差极值构造，改变权重的反例，全部 7 行浓度、容差临界值及三行两类模型的线性规划顶点。测试通过仅证明代码和给定假设相容。

若需回到来源逐项检查，可选用 [requirements.txt](requirements.txt) 所列依赖。原始文献不随包转发。以下第一条命令从公开来源取得未缓存的资料。第二条只读本地文件，核对 2026 年三个来源及 2019 年页面字段，R 表仍需人工比照。若只运行 fetch.py 而不加 --with-html，缺少 2019 年页面时检查会明确标为跳过。若网页受限，可将公开正文按 UTF-8 另存为 inputs/2019.html。

```text
python fetch.py --with-html
python check_sources.py
```

2026 年以出版版为准。DOCX 复查使用原生嵌入图 S5–S8 和图注，未据图片估算逐次积分。2019 年动态 HTML 按关键字段核对，不以整个网页字节流作稳定标识。压缩包内 SHA256SUMS.txt 记录了所有交付文件的内容摘要。
