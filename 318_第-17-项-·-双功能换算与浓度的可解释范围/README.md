# 第 17 项 · 双功能换算与浓度的可解释范围

先看[三页简报](output/pdf/nanobody_balance_zh.pdf)，或离线打开 [index.html](index.html) 调节两处容差。详见[中文报告](研究结果.md)和[证据与计算](证据与计算.md)。材料为 数据源与以往专题有交集。

## 复算

进入本目录，使用 Python 3.11 或更新版本的标准库。运行 python -B check.py 可核对完整性，并且从四份 CSV 重新计算六个 JSON，与所存结果逐层比对，在内存完成，不改文件。请勿使用关闭断言的模式。附加的第六项共同 q 区间在单项包中为导入常数，合辑里还会核对第六项的 results.json。

如需另行输出，在工作副本中依次执行以下命令。生成结果会覆盖同名 JSON，不会自动刷新说明或图。修改源文件后请保留原版另作比对。

```
python -B readouts.py
python -B shapes.py
python -B balance.py
python -B transfer.py
python -B optical.py
```

- paired.json 存表 2、6 的主结果、舍入区间、可行的非降顺序、行子集、分组和跨表检验。比例的 fixed_one 为理想比值 1 所需因子。references.json 存表 22 至 24。
- shapes.json 存双倒数与普通直线的界限及可行点，pinned 表示经过参照。transfer.json 存单向换算和非降插值节点，表 6 节点单位为百分数。
- balance.json 存八个浓度模型。C 表示计入浓度，unit 表示已归一。one、SEC、F、M 依次为只用总量、只计 SEC 主峰、三项交集及允许其余成分活性。post 表示后续统一乘数，time 按名义月份。带 noRPissues 的对照去掉 RP 合计偏差超过 0.05 个百分点的行，含共同起点。各项 S、I、P 只在共同分母假设下作交集运算。
- optical.json 存荧光的可行权重、反例和引用的旧范围。单位权重结果用固定总和 1，放松总和另列。计算使用有理数，文件用小数表示。
- 离线 HTML 中两处控件采用原表数字与预计算界限。PDF 是静态版本。双方的 5% 代表乘除 1.05，单向 2% 代表输入乘除 1.02。

## 来源校验

原始 PDF 和网页不再打包。可选的 extract.py 从自行保存在 inputs/us.html 的[专利网页](https://patents.google.com/patent/US9265834B2/en)重提取三张 CSV，需保留原网页表格结构。网站版本可能更新，建议在副本内运行。第四份 CSV 由学位论文汇总表复读。核心复算不需要联网。原件 SHA-256 如下。

| 原件 | SHA-256 |
|---|---|
| Google Patents HTML | 3cca2af2b633a718dd1fdafffc6af421afd951f587d88efc00ebf78de5acce33 |
| [专利 PDF](https://patentimages.storage.googleapis.com/a6/f5/65/8ac6bf100c1a07/US9265834.pdf) | b3012082b6b51660ed56167238e5bfafce1d3c412fa5790e6b79cc3019373bdc |
| [第六项学位论文 PDF](https://tuat.repo.nii.ac.jp/record/1906/files/202109Md.GolamKibria_F.pdf) | b456381bf322ffcb35c2cbcb505054113414bf0405540ae0ba064999e7225ffd |
