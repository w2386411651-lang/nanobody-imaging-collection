# 纳米抗体前期物性研究复算包

[中文报告](研究结果.md) · [交互图](index.html) · [数学核验](数学核验.md) · [计算结果](results.json)

2026 年 12 月 26 日，本地交付，未发布。打开 index.html 即可查看三组交互图，无须联网。点击期刊链接才会访问外部文献。所有读数分析均针对公开材料，本包不含第三方图表、研究原文或样品明细。

## 复算输入

把以下四项存到同一 inputs 目录下。程序根据 SHA-256 核对版本，校验值也保存在 results.json 的 source 部分。直接复核报告及合成例子无须下载资料。

| 本地名 | 公开材料 | 使用部分 |
|---|---|---|
| PMC13772841.1.xml | [Fricke 等，2026](https://pmc-oa-opendata.s3.amazonaws.com/PMC13772841.1/PMC13772841.1.xml) | 检测上限、相关、样品数和图像说明 |
| f3.webp | [图 3 原图](https://pmc-oa-opendata.s3.amazonaws.com/PMC13772841.1/KMAB_A_2755649_F0003_OC.webp) | G、H 各档标出的数字，已逐档对照，程序核验图像版本与 XML 频数 |
| KMAB_A_2755649_SM0535.xlsx | [补表 S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC13772841.1/KMAB_A_2755649_SM0535.xlsx) | S1 第 45 至 70 行的 D、L、R 列，仅读 p 值与人数。用于附加并列校正分析 |
| kunz17.pdf | [Kunz 等，2017](https://pmc-oa-opendata.s3.amazonaws.com/PMC5548252.1/PMC5548252.1.pdf#page=19) | PDF 第 19 页图 3B、3C 的原生图像与图注 |

## 运行

实测 Python 3.12.14。安装依赖需要本地软件包或软件源。分析脚本运行时不访问网络，不要关闭断言。

```text
python -m pip install -r requirements.txt
python -B run.py --inputs inputs --out repeat.json
python -B test_bounds.py repeat.json
```

没有输入文件时，可运行 python -B test_bounds.py 对随包汇总进行数学复核。此步骤不重新读图。主程序省略 --out 时覆盖 results.json。运行 python -B refresh.py 会按 results.json 刷新离线图数据。

- [bounds.py](bounds.py) 计算逆序对、涉及样品数、最少需单列的行数和反例。主结果在 fricke.orthogonal 各行的 locality_min、discordant_pairs_min 和 at_least_to_omit。spread_min 是未使用邻接限制的一版。top_tie_assumed 为 0 表示未强制最后一档并列。
- [test_bounds.py](test_bounds.py) 用另一套高精度算法、穷举 2 至 5 行的 8656 组排序与并列组合、辅助动态规划的全分割复核。穷举中固定 Y 由低到高，允许两列都出现任意并列，排除常数列。代码还核对舍入和缺失情景。
- [tie_check.py](tie_check.py) 与 [cap_bounds.py](cap_bounds.py) 分别处理附加的 U 检验假设和封顶次序不确定性。两者不决定主要下界。
- [kunz.py](kunz.py) 校准原图，在灰色标记横向定位 ±1 像素和 5 个深色阈值下取区间并集，不拆相连墨迹。图内纵轴位置单调，秩不依赖绝对温度换算。穷举严格可行次序，在需要时再枚举允许并列的排序。[kunz_checks.py](kunz_checks.py) 通过子集动态规划、三行的传递性限制、统一温差平移界和精确重抽权重复核。读图容差是人为灵敏度检验，没有仪器误差或置信水平含义。
- [初始记录](plan.md)、[读图后追加问题](additional.md)、[涉及样品数分析](coverage.md) 说明探索顺序，不具有公开预注册效力。

本轮未使用原始研究未公开的逐行信息。工作中另行检查了其他资料，均未混入这两项分析。包内 SHA256SUMS.txt 仅校验随包文件。
