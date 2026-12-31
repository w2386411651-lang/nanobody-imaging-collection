# PECan 早期代谢应答的排序比较

2026 年 12 月 24 日。本地研究材料，供本人审阅。研究者未作临床验证，不能据此调整诊疗。

[中文研究结果](研究结果.md)　·　[离线交互图](index.html)　·　[汇总结果](results.json)　·　[分析前计划](plan.md)　·　[读图后补充方法](extensions.md)

解压后用浏览器打开 `index.html` 即可切换八种假设，不需要安装软件。图形在本地绘制，不加载网络资源。点击论文链接才会访问期刊。报告和程序没有输出患者身份或两项检测的逐人对应表。材料不附原论文、原图或补表。

## 复算

本次使用 Python 3.12.14。建议在独立虚拟环境中执行。已有依赖可略过安装。请不要使用关闭断言的 `-O` 选项。

```text
python -m pip install -r requirements.txt
python -B run.py --inputs inputs
python -B test_response.py inputs
python -B view.py --check
```

本地研究目录已备好 `inputs`。从压缩包重算时，可以把第二个参数 `inputs` 换成解压目录外的原始资料目录。若只运行主分析，也可执行 `python -B run.py --download`。该选项向 PMC 公共存储请求下列三个固定文件，校验后在临时目录计算，无需上传。当前版本的端到端测试使用本机输入文件，未重新验证在线下载选项。网络或来源版本变化时，请使用匹配的本地副本。

| 本地文件名 | 固定来源 | SHA-256 |
|---|---|---|
| PMC12081918.pdf | [论文 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC12081918.1/PMC12081918.1.pdf) | `eaf5ddc892e0becc092e792c98a7a5578e88ca8a6c2b5d0c29ab70b6294961f2` |
| PMC12081918.xml | [全文 XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC12081918.1/PMC12081918.1.xml) | `f22f097880ed48467b0d2f9830dcdd483187919024c6b86cd86054dead7f00d0` |
| uk.docx | [补充材料](https://pmc-oa-opendata.s3.amazonaws.com/PMC12081918.1/41416_2025_2991_MOESM1_ESM.docx) | `282a71761bedac75d4b1fc858b6e607ca352bcaeb2fe2b4d95fe5930d3fc649e` |

[Hughes 等，British Journal of Cancer，2025，DOI 10.1038/s41416-025-02991-w](https://doi.org/10.1038/s41416-025-02991-w)。来源文件的使用遵循各自条款。代码使用了这一个版本的图版尺寸与颜色，不可未经校核直接套用于其他版本。

## 核验路径

- `panels.py` 校验来源和正文汇总。以补表 1 中 9 周有记录者的 SP263 评分和治疗分类为输入，按应答组与未应答组的整数总和、组中位数和治疗人数确定组织评分分布。以图 3b 矢量横坐标和治疗颜色枚举影像评分分组，检验两组均值、中位数及未应答组图示两端。纵坐标不参与判定应答。
- `contrast.py` 对单对比较用 0、1、2 表示失、平、胜，相当于将统计量翻倍。按治疗和应答类别穷举相容评分配对。对 3 名未应答者的 27 种有放回抽样逐个计算，再以整数卷积统计 10 名应答者有放回抽样下的差值分布。
- `audit_plots.py` 从原始栅格图定位分组标记，并以另一种轴线标定核对矢量点。补图 2b 使用颜色分离与局部窗口区分相邻点。`audit_arms.py` 另用两幅散点图的边际治疗颜色，核对 34,560 个排列，并用整数多项式和多项分布枚举复核重抽样。两者也能单独运行，分别执行 `python -B audit_plots.py inputs` 和 `python -B audit_arms.py inputs`。
- `run.py` 默认重算所有主分析并和已有汇总逐项比较，不覆盖结果。`test_response.py` 的 9 项检查包含小型例子全枚举、全部配对结构、166 个条件多项式、图形与结果比对。`view.py` 可根据结果重建离线图。
- 若有意更新汇总，先保留旧文件再使用 `python -B run.py --inputs inputs --write` 和 `python -B view.py`。正式核验不要使用 `--write`。压缩包内 `SHA256SUMS.txt` 覆盖所有其他条目。

## 精确结果如何读

`results.json` 中的有理数保留为字符串。以下数组按所列顺序读取。

| 字段 | 含义 |
|---|---|
| `tps`、`imaging` | 组织基准和三种影像近点关系。−1、0、1 分别表示应答者较低、相等、较高 |
| `counts`、`delta` | 各类比较数、得分和 AUC，以及影像相对组织的差 |
| `delete_controls.fixed_arm_delta` | 删除单药未应答者、联合组影像分较低或较高的未应答者后所得 AUC 差 |
| `operating` | 误报上限依次为 0 到 3，以及前 k 名中应答者人数上下界，k 依次为 1 到 12 |
| `paired`、`label_tail` | 配对经验重抽样的概率范围，以及单项评分的单侧标签排列尾数和总数 |
| `composite` | 包含 2 名影像评估前死亡者，以存活并有记录的应答为复合终点 |
| `chart_checks.boxes` | 直接分组图中确定胜、确定负、未确定数。每个标记的像素误差独立给界 |
| `chart_checks.axes`、`chart_checks.ranks` | 各图的阈值计数、连续排序得分。dx 是评分单位，dy 是变化的百分点 |
| `quartiles` | 应答、未应答两组的影像下四分位数和上四分位数，按 (n+1)p 插值 |
| `sensitivity_twice_U` | 固定分组后各读数允许变化，依次为合并、同类内、删除单药未应答者后的影像得分两倍 |
| `weaker_constraints` | 固定图示坐标，逐步减少汇总约束。键内三个数是合并、跨类、删除后的影像得分，值为相容取法数 |
| `hypothetical_tps_tie_breaking` | 若假设所有组织同分均可打破，列出各项 AUC 差的外界 |

本研究不同程序共享一项原始研究，不能替代独立样本复验。
