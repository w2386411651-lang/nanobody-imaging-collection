# 前期研究 57　·　条件覆盖与汇总顺序

先看[四页简报](output/pdf/nanobody_weighting_zh.pdf)或[离线交互图](index.html)。第一页可切换“只看共同标签”、“恰好持平”、“原表各三行”，第二页可调读数误差，第三页可调两层权重。[研究全文](研究结果.md)包含负结果、误差范围和适用条件。

## 复核方式

解压到独立目录，使用 Python 3.11 或以上版本，无需第三方库或联网。在目录中运行 `python -B reproduce.py`。这会由 source 里的只读数字摘录重建 13 份结果 CSV，再作独立计算与资料完整性检查。不会下载工作簿或改写原始 Excel 文件。输出表格保留约 12 位有效数字，校验清单按交付环境生成。不同系统的浮点末位如有不同，可对照原包复查。不要使用关闭断言的优化模式。

需要从原始资料重新取数时，在另一个解压副本中按[来源](sources.md)取得原工作簿，然后分别运行 `python -B extract_c.py "Cao.xlsx"`、`python -B extract_s.py "Suresh.xlsx"`、`python -B extract_t.py "Goetzke.xlsx"`。引号内可换成实际路径。程序对文件散列、关键标签或公式做检查，重写副本下对应数字摘录。表图说明摘录 source/table.csv 由第 56 项沿用，不参与主计算。完成后再运行复核。重算覆盖数值表，不覆盖研究文字、图和简报。

- [事前记录与事后变更](plan.md)　[推导与反例](methods.md)　[来源与定位](sources.md)
- [全部六对](cao_pairs.csv) 的 Rratio 和 Gratio 分别为算术与几何均值之比。all 为各自所有可见行，match 为共同层，free 允许两组独立选取行权重，common 使用相同层权重。R 后缀单独出现时指右组。绝对数值统一为 µM。
- [阈值](sharp.csv)和[权重路径](curve.csv)中 delta 是绝对误差。first、last 为允许扰动下最早和最晚的持平点，tv2、tv4 分别只允许共同两层、允许全部四层。union 前缀额外要求单调补全。
- [分层信号](signal.csv)和[计数](signal_counts.csv)以百分点计。sum 为六层差的和，difference 是除以 6 的结果。每次跨块取一个值，不推测配对关系。
- [逐项汇总](rates.csv)、[任意权重界](allweights.csv)、[速率法极值](edge_check.csv)、[百倍分界](crossings.csv)、[层均值](layers.csv)、[曲线数值](path.csv)。EH 为第二篇相除，AB、AC 为第三篇的两版。ABC 仅核对合并公式。G、R 取直接值，Gq、Rq 取两速率比值，P 先合并速率，layerP 在给定各层先取速率比再按权重作算术平均。precision 行的 id 表示让分子增大、分母减小的末位单位数，负值反向。min_l、min_h 和 max_l、max_h 分别夹住两端，采用有理数检验后以近似小数显示。连续全范围不用离散图点代替。
- [标准差](sd_check.csv)与[六种假设配对](pairing.csv)使用原单位，常数列取 M。两个版本是分析分块，六行的 sample_entries 仅供公式对照，不代表六次独立实验。
- base.py 提供算术函数，cao.py、rates.py、edges.py 执行各项复核，validate.py 另用高精度十进制、整数计数和合成反例交叉验证。SHA256SUMS.txt 列出交付版文件摘要。

供本地审阅，未经同行评议。只分析既有公开数字，不含新实验或临床验证。
