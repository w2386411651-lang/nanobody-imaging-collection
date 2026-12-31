# 热后单体信号与结合活性复核

直接用浏览器打开 [index.html](index.html) 即可离线查看。工作区保留了公开 PDF。审阅包只含分析与校验文件、原文地址和哈希，不包含该 PDF。外部文献链接需要主动点击。

[研究结果](研究结果.md) · [复核方法](核查方法.md) · [原文来源与版本](sources.json) · [分析前记录](plan.md) · [后续选择](additional.md)

## 复算

测试环境为 Python 3.12.14。已有原件时跳过 fetch.py。否则该脚本只从 sources.json 指定的大阪大学机构库读取公开文件，逐字节核对 SHA-256。若机构库更换文件，先确认版本，脚本不会覆盖不同的本地文件。

```text
python -m pip install -r requirements.txt
python -B fetch.py
python -B run.py --inputs inputs --out repeat.json
python -B tests.py --inputs inputs --data repeat.json
```

将 inputs 替换为包含 og14.pdf 的目录即可复用原件。程序依赖 PDF 中指定分辨率的原生图像。图 4A 的九个点是人工核对的中心和误差范围，程序检查图像笔画覆盖。4B 的曲线、10A 的虚线与曲线、10B 的柱高在人工界定区域内按像素提取。所有计算都在测量信号层面。

- measure.py 比较图 4 的基线、窗口、峰高和面积。binding4 为功能读数，monomer4 为色谱读数，center 为中心值，scenarios 与 ranges 的数字键为额外像素容差。centers 表示只改变读图设置，不另加笔画包络。
- calibration.py 核对图 10B。结果 bars10 中，gain_required 的第一项为共同斜率必须达到的下限，第二项为允许的上限，第一项较大时没有解。extra_sensor_halfwidth 表示额外半宽，以 1 代表 100 个百分点。
- shape.py 重读图 10A 并计算局部面积。shape10 的 peak_test 与 window_test 分别对应两类读图结果。
- tests.py 用几何构造交叉核对 8,436 个小区间问题，另按梯形求和独立复核 240 条曲线读数，并检查结论消失的边界。
- results.json 是交付时的汇总数据，refresh.py 将它重新嵌入 HTML。原文与新文献的图形结构不可直接互换。换资料时页面说明也需对应更改。

相同环境重算时文件应与原版一致。不同数值库版本可能对拟合结果的最后若干位有影响。审阅包内 SHA256SUMS.txt 覆盖其他交付文件。结果未公开。
