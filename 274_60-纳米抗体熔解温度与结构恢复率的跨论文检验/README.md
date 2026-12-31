# 60　纳米抗体熔解温度与结构恢复率的跨论文检验

[四页简报](output/pdf/nanobody_between_zh.pdf)　·　[离线交互图](index.html)　·　[研究全文](研究结果.md)

88 条成对读数合并后相关为 0.600。按 15 个论文均值检验，用温度和不用温度的整篇留出均方根误差约为 14.986 与 14.982 个百分点。另给出两种相同分布和相同相关、留出收益相反的数学反例。该结果是数据可辨识性检查，不是实际缺失值的预测。只作本地交付。

## 复核方式

在可写目录解压，用 Python 3.11 以上运行以下命令，已测试 3.12.14。只需标准库，无需联网。会重写分析结果，请在副本运行，不要用优化模式跳过断言。

    python -B reproduce.py

入口依次计算文献留出、按篇拆分、有限总体对照、精确反例、重排诊断及独立检查。校验清单 SHA256SUMS.txt 记录其余文件字节。浮点库或语言版本差异可能导致最后数位的散列差异。稍后的原始资料核对是可选项。

- [分析计划及增加的检验](plan.md) · [原始表与归档摘要](sources.md) · [方法及推导](methods.md)
- [均值](means.csv) · [矩分解](decomposition.csv) · [模型得分](results.csv) · [逐篇留出预测](validation.csv) · [删篇检查](delete.csv) · [评分权重分解](strata.csv)
- [分层比较](matched_summary.csv) · [每折](matched.csv) · [各小来源](small.csv) · [移除一篇](matched_delete.csv) · [原始行枚举核对](source/subsampling_check.csv)
- [留出误差分解](press.csv) · [各篇贡献](contributions.csv) · [单篇位移](shifts.csv) · [二次式](quadratics.csv) · [反例构造](witness.csv) · [反例验证](scenarios.csv) · [缺失梯度](gradient.csv)
- [补充来源](external.csv) · [置换诊断](shuffle.csv) · [九篇子集](subsets.csv) · [另删一行的结果](source/row_check.csv)

main 使用原 15 篇，complete 去掉部分缺失的 P10，two 和 three 分别要求至少 2 条和 3 条。within 和 across 分别复核文献内外数对重复。addD 加入 Dumoulin 原表，uniqueV 与 allV 分别改用 Vincke 表 2B、3B 去重与含重复版本，both 为 addD 与 uniqueV 同时实施。包含 D 的场景与独立测试 D 不混用。

paper 是整篇留出，author 按共享作者整组留出，shared2 要求共享至少两人。base 和 between 为主比较，byN 只按行数加权训练论文均值。row 和 balanced 是两种合并行回归，row_base 是按行数加权的常量。deltaMSE 为相对基线均方误差差，负数较好。在 scenarios.csv 中 weight 表示相关性按记录还是按篇计算，末尾的误差列始终按论文等权。source_balanced 只保留库内 88 对，withD_balanced 另补入 6 对，后者为简报所用的反例。二者都包含假设数值。exact_y 保留分数形式。

### 另从原始资料核对

[公开来源清单](sources.md)列有原文件和摘要。若已取得固定版本数据库及两份原文 XML，可在本包完整副本内运行

    python -B raw_check.py database.json
    python -B xml_check.py PMC12510460.1.xml PMC5772350.1.xml
    python -B reproduce.py

第一条重算文献统计矩、缺失行的温度统计、88 次删行及全部 536 个抽取组合。第二条分别核对 P、L 两篇原表的汇总。D 与 Vincke 对照为原 PDF 转录，需对照给出的表位。作者重叠用匿名计数表复核连通组，未重新下载书目。核对分析输出不等同于重做原论文实验。
