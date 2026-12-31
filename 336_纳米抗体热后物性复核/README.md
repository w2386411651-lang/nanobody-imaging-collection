# 纳米抗体热后物性复核

[中文报告](研究结果.md) · [独立离线图](index.html) · [核查方法](核查方法.md) · [结果数据](results.json)

直接打开 index.html，无需服务器。打开页面时不联网，点击外部论文链接会访问对应出版页面。原始资料位于本地工作目录的 inputs。压缩包只含分析文件、说明、原件链接和哈希，不包含第三方论文原件。

## 用随包数据检查

以 Python 3.12.14 测试。下面的检查只用标准库，不需要下载论文。

```text
python -B test_results.py
```

检查从 1 到 5 个样品时的 1,118,480 种四集合组合，以及印刷百分比取整、图点阈值、几何边界和总面积恒等式。小规模枚举用于检验程序，适用于 68 例的界另有数学证明。

## 用原始文件复核

所需包见 requirements.txt。若已保存 inputs 可跳过 fetch.py，或把 --inputs 后的路径换成本地原件目录。fetch.py 只读取 sources.json 所列的 6 个公开来源并校验 SHA-256。该脚本不覆盖已有文件，版本有差异会停止。

```text
python -m pip install -r requirements.txt
python -B fetch.py
python -B run.py --inputs inputs --out repeat.json
python -B test_results.py repeat.json
python -B test_scale.py --inputs inputs --data repeat.json
```

同一运行环境下，repeat.json 应当与随包 results.json 一致。不同平台对线性拟合最后几位可能给出不同结果，重点检查计数、判读区间和断言。原始 TIFF 有约 1.31 亿像素，载入时需要约 1 GB 可用内存。请先核对校验值。程序只对这幅已知尺寸图像使用提高后的像素数上限。

- figure.py 读取正式 PDF 第 3 页的内嵌图像。印刷百分比按红、橙顺序录入，程序校核正文包含对应数值。补图 S1、S2 的角标为人工核对项。两份 PDF 分别为 kunz18.pdf 与 kunz.pdf。
- bounds.py 计算同组共同观察与跨组差异的最紧范围。results.json 的 cooling_visible 仅把可见点作为给定数量的一种场景，不能认定未见的点都不存在。仅用可见点时报告下界。
- area.py 从 fricke_s5.tif 两个面板辨认孤立点。test_scale.py 独立按四个角点、区间右端和删除子集复核，还检查 10,010 种小区间与剔除个数组合。
- refresh.py 把 results.json 重新嵌入 HTML，页面正文按本版文献编写。以其他资料重新分析时需另行核对文字。
- plan.md 是先存问题，additional.md 是看图后增加的分析。SHA256SUMS.txt 保存在压缩包内，覆盖其他交付文件。

文献复核和数学推导均属本地研究。未进行新增实验，未发布或对外联系。
