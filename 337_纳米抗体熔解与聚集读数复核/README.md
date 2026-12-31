# 纳米抗体熔解与聚集读数复核

直接打开 [index.html](index.html) 即可离线查看。数据已嵌入，打开时不会发出网络请求。外部文献链接需主动点击。正文见[研究结果](研究结果.md)，来源和方法见[证据范围](coverage.md)。

## 本地检查

Python 3.12.14 实测。先在解压目录执行下列命令。只核对判定规则和已保存的汇总结果时无需安装外部包。

```text
python -B test_counts.py
```

测试对 0 至 4 五个整数端点构成的 15 种闭区间，穷举四个区间的 50,625 种组合。独立比较两项读数差之积在全部顶点上的符号，并核对端点接触、并列、未知及未检出。另检查公开表格的手算结果和图读数的不同容差。

## 从公开原件复算

原件留在本地 inputs，压缩包不含第三方论文和图像。可在已有原件的目录中运行，或用 fetch.py 下载 [sources.json](sources.json) 列出的公开版本。脚本只按列出的链接读取，逐个核对 SHA-256，不覆盖变更文件。原始网页可能更新，哈希不同需重新查明版本。

```text
python -m pip install -r requirements.txt
python -B fetch.py
python -B run.py --inputs inputs --out repeat.json
python -B test_counts.py repeat.json
python -c "from pathlib import Path as P; assert P('results.json').read_bytes()==P('repeat.json').read_bytes()"
```

已保存原件时跳过 fetch.py。读取其他文件夹可给 --inputs 传入目录。图 2E 的数字是人工双读，evidence.py 保留温度列，核验时请对照 cea.jpg 的 E 区。对散点图 5A 实行几何读取。Zhang 2026 的图和表用 pypdf 读取文字层。脚本验证原件校验值后再处理，不能证明原始实验记录准确。

[results.json](results.json) 中 primary 是主表和其他单次转变的分组复算，double_signal 为同组两次读数，visible 为独立图点。same、reverse、tied、unknown 依次是同向、反向、并列、未定。leave_one_out 是逐一删除单个样品后反向数的范围。half 和 one 为每读数 ±0.5°C 和 ±1°C，round 表示再考虑末位取整。radius_sup 为仍有确定反向的扰动半径上确界，空值表示中心值无反向。更改汇总文件后可运行 python -B refresh.py 重新嵌入本地页面。若更换数据来源还应相应修改说明文字。

[先存方案](plan.md) 和[事后补充](additional.md)记录分析选择。压缩包 SHA256SUMS.txt 覆盖其余交付文件。此为本地审阅材料，未投稿或发布。
