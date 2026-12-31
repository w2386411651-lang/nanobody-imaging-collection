# 纳米抗体体外温度与功能读数核验

[交互版](index.html)　[两页中文简报](output/pdf/nanobody_thermal_gaps_zh.pdf)　[研究说明](研究结果.md)　[推导](证据与计算.md)　[计算前记录](plan.md)

无需联网。用浏览器打开 index.html 可切换配对行数、最高柱并列假设和功能读数误差。PDF 为同一页的固定打印版。

## 复算

在解压后的本目录内使用 Python 3.10 或更新版本，不依赖第三方库，不加 -O。下列命令只核验输入和计算文件，不会改写原件。

```
python -B verify.py
python -B activity.py
```

第一条独立枚举分支并逐项核对 290 组证书、8,742,313 个格子和 298,484 个微型弱序组合。第二条复算表格分层、方向、读数敏感性和逐一去掉一行的结果。数字在 [bounds.json](bounds.json) 和 [activity.json](activity.json)，输入见 [inputs.json](inputs.json)。机器验证用于检查数学实现，没有替代对原文统计定义的核验。

如需重新生成，用单独工作副本运行以下命令，会覆盖副本中的证明文件与派生数字。第一步另需 Node.js，无第三方依赖。程序仅用于这里列出的两项公开汇总，不能直接换成另一组柱数。

```
node prove.js
python -B verify.py --save
python -B activity.py --save
```

## 输入追溯

- [Fricke 等，2026，原文](https://doi.org/10.1080/19420862.2026.2755649)的图 3G、H，正文相关段和计算方法。用[原图](https://pmc-oa-opendata.s3.amazonaws.com/PMC13772841.1/KMAB_A_2755649_F0003_OC.webp)与[全文 XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC13772841.1/PMC13772841.1.xml) 中 f0003 的长说明核对柱数。XML 快照 SHA-256 为 102dc0f5d15f1fba90cad1693fdfeae5e8e10382176c76f270ba4021c1e0fd07，图为 6d3a688b74e5af72f6b9968ec683d412a36ed1ae246bccec230e37b1375adbc4。未取得逐行对应表。没有将柱高视作配对数据。
- [Akazawa-Ogawa 等，2016，表 I](https://pmc.ncbi.nlm.nih.gov/articles/PMC4882646/#mvv082-T1)的前一组 7 行记为 A，下一组 3 行记为 B。按原顺序只摘录 Tm、热失活半衰期及其 ± 数和 Tm 脚注。两组没有合并。原文已报告热稳定性与热失活不总同向，详见[图 6](https://pmc.ncbi.nlm.nih.gov/articles/PMC4882646/#mvv082-F6)。网页快照中的表格已与本包输入逐格比对。仅在本地提取统计数字，不打包第三方原文。
- 表格中心值按原精度保留。简报中的倍数按三位小数四舍五入，严格数值见 JSON。14.58% 是向下截断。表中的范围是分析假设，不能代替测量误差模型。
- 主问题和敏感性方向先写入分析记录。查原表后补充了按温度来源分层，计算过程中探索了不同约束、分支和惩罚强度。对任意同柱读数都保证两项相隔 5 °C 时有一对反向比较。未能在同一证明下保证更多。额外假设最高柱同值，排除用 5 行覆盖所有此类比较。尝试排除 6 行覆盖时仍有未解决分支，故只报告已经验证的范围。没有据此推断恰为 6 对。
- 研究与复核程序均仅供本地审阅，未代为投稿或发布。
