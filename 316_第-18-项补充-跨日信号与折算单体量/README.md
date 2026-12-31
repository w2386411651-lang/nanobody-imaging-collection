# 第 18 项补充　跨日信号与折算单体量

[中文报告](研究结果.md)　[两页简报](output/pdf/nanobody_rankfree_zh.pdf)　[本地交互图](index.html)　[数学推导](证据与计算.md)

解压完整目录后打开 index.html。图片保留在 source/inputs 文件夹。图上可切换 49 个截面，下半页可改档位、形状假设和百分数误差。所有运算在本地完成。此页默认打印偏移 +23 的截面。请将报告和说明与简报一同使用，保留原始来源、限制和事后分析标记。

## 验证

使用 Python 3.11 或更高版本，在本目录执行以下任意命令。标准复算只用标准库，不需联网。不要加 -O。

```
python -B check.py
python -B check.py --images
```

第一项会核查文件散列，独立枚举横轴限制，解二次方程，检查具体构造与网页参数，另在临时目录重算两份 JSON 和两张结果表。第二项还需要 NumPy 与 Pillow，从包内高清图重取刻度和线带。PDF 提取结果已收入包内。可选的完整 PDF 核验需 pypdf，先把[公开原文 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC12452691.1/PMC12452691.1.pdf)放到 source/inputs/article.pdf。没有 PDF 时会明确跳过其源图核查，继续使用随包的 PDF 线带表。工作区已经完成 PDF 与高清图两种重提取。测试环境为 Python 3.12，NumPy 2.3.5、Pillow 13.0.0、pypdf 6.21.4。图像解码器差异可能影响边缘像素。

- [原计划](plan.md)、[跨日补充](followup.md)、[追加档位与时间](extension.md)记录各阶段已知结果。主问题是中间组删去最高档后的复核。右侧组的跨日发现和后续敏感性均为探索性。
- source/retention.csv 保存原报数。source/extract.py 和 source/hd_extract.py 沿用上一版刻度与线带提取，对应 axes.csv、bands.csv、hd.csv。根目录 extract.py 组合为 readings.csv，extra.py 以同样方式提取红线等得到 additional.csv。单独运行 extra.py 需要原 PDF。建议只在副本操作，check.py 在临时目录重算，不覆盖本目录的文件。
- model.py 构造差分约束、枚举环并重建每个选点。analysis.py 使用两份线带表运行所有计算。primary.json 保存主网格、删点、跨组、读图与时间扰动。grid 的键依次为图像版本、组别、是否按精确二倍、归一方式或半格以外余量、曲线参数 p。None 表示只要求非降，1 还要求每单位输入响应不增。s 是额外乘除因子，g 是纵向乘数，q 是横轴系数。图像偏移与数据标签见推导页。
- results.json 记录两天跨档信号的界限与构造。print 为图例印刷值，strict 为精确二倍，two 只用上两档，loose 和 loose2 为两组取整极端值。gmax 为空表示该组合没有有限上界。pairs.csv 的 separated 为 1 表示第 7 天下界严格超过第 3 天上界。witness.csv 中 signal 为曲线值，calibrated 为加乘数后的读数，须落在 [lower/s, upper×s]。每个 case 的取值依据保存在 JSON。每行是数学构造，不能当作原始测量。
- SHA256SUMS.txt 覆盖本目录交付文件，清单本身与压缩包除外。

## 权利与来源

图 5 取自 [Trenker 等，Antibodies 2025, 14(3), 74](https://doi.org/10.3390/antib14030074)，© 2025 by the authors，[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。包内[出版商 PNG](https://mdpi-res.com/antibodies/antibodies-14-00074/article_deploy/html/images/antibodies-14-00074-g005.png)保持原图字节，网页和简报采用局部视窗与标框，作者未参与此次复核。源图 SHA-256 为 bc8c9cc568d50b4220f53030b79df224d92201956f6eea64c3d6e5c627af357d。中文解读、计算和复核
