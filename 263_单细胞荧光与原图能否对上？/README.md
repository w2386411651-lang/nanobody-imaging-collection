# 单细胞荧光与原图能否对上？

第 71 项，本地审阅。先读[四页简报](output/pdf/nanobody_tracecheck_zh.pdf)，也可直接打开[离线交互图](index.html)。图中可换组、变更时间区间、切换读数和容差。另见[研究全文](研究结果.md)。

## 复核方式

在完整解压的文件夹内，用 Python 3.11 或更新版本运行 `python reproduce.py`，无需网络和第三方库。会在当前项目内重新生成结果 CSV，请在副本中运行。运行时不使用 -O。最后核对 30 个文件的校验值，包括 4 份分析计划、摘录和计算表。不同平台若有末位浮点差异，仍按字节不一致提示，请核对具体数字。压缩包内另附 SHA256SUMS.txt，列出除本清单以外的文件。

- [数据位置和许可](sources.md)注明原图、工作表位置、独立来源与读数限制。
- [数学附录](methods.md)给出比例界、误差界和可复核证据。逐帧统计与联合误差分别在 [standard.csv](standard.csv) 和 [bounds.csv](bounds.csv)。[外部复核](external_results.csv) 中 main 表示事先固定的主口径，visible 是看到时间轴差异后补查的前 20 秒。
- [主计划](plan.md)、[追加问题](extension.md)、[独立来源计划](independent_plan.md)、[事后补查](scope.md) 保留分析顺序。它们是本地记录，没有公开注册，也没有把已看到数据后的判断当作盲法。
- [数值摘录与结果校验](source/frozen.md)包含验证所用固定数值。[verify.py](verify.py) 用十进制直接重算外部记录的差额和计数，用整数行列式复核主要排除证据。
- 各组用工作表顺序编号，不能把不同组相同编号当作同一细胞。处理和计算不含临床观察、分子功能检测或新实验。

## 原始文件的可选复查

从来源页取得论文 PDF 和工作簿后，在独立副本内按下列文件名放好。脚本会核对原始文件的校验值。运行所需附加读取库为 openpyxl、pdfplumber、pypdf。仅使用随包数表复算时无需此步骤。

```
python source/read_cells.py gil.xlsx
python source/check_cells.py gil.xlsx
python source/scan.py gil.xlsx
python source/chart_read.py gil.pdf
python source/extract_independent.py d.xlsx l.xlsx
python reproduce.py
```

其中 d.xlsx 和 l.xlsx 分别指 Danielsson 与 Loreau 的工作簿。扫描结果是本地对原始文件的核查记录，离线版可核对摘要与校验值。重新扫描全工作簿需另备原始文件。本地交互图和 PDF 使用已固定的数值快照，复算不会改写这两个展示文件。
