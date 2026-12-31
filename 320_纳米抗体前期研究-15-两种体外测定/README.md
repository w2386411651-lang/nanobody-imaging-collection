# 纳米抗体前期研究 15　两种体外测定

[两页简报](output/pdf/nanobody_within_zh.pdf)　[调节额外余量](index.html)　[研究结果](研究结果.md)　[证据与计算](证据与计算.md)

本地审阅包，沿用第 14 项的表 21、22 和公开资料。两项共享来源。交互图可在本地浏览器打开，正常显示无需网络。仅原始资料链接需联网。本项没有患者数据、独立实验或临床疗效结论。研究记录与代码

## 离线复算

解压，在本目录运行。主计算和交叉核验只使用 Python 标准库，测试环境为 Python 3.12。请保留断言，不要启用优化开关。

```text
python -B analyse.py
python -B check.py
```

第一条对照随包的 [results.json](results.json) 复算，第二条采用另一套数值实现。交叉核验穷举各层全部可选行序并复算删行结果，重算两组 1,440 种图表配对，核验 48 项图像复读以及 12 个可行构造。由同一工作流完成，不能替代外部复现。输入未修改时不必使用 --save，该选项会覆盖相应输出。

- [panels.csv](panels.csv) 是 118 条同表双终点记录。[dual.csv](dual.csv) 是 14 条含共用初始值的跨月记录。[repeat.csv](repeat.csv) 是另一专利族的 16 个跨日端点。竖线表示同格多数字，保留原精度。
- [bars.csv](bars.csv) 含 36 根柱的像素位置，含 12 根附加对照。[reread.csv](reread.csv) 含 48 条复读，用 (zero−edge)/(zero−hundred) 换算相对高度。
- [readouts.py](readouts.py) 用有理数比较区间。[analyse.py](analyse.py) 计算分层、跨测定、跨日和含量对照。[check.py](check.py) 作交叉核验。输出的 common 二元素数组表示最大下界和最小上界，前大于后表示无解。null 表示所在层更早的约束已冲突。
- [最初问题](plan.md)、[增加的跨测定问题](orthogonal.md)和[图像读法](image_plan.md)保留研究过程。展示性小数经四舍五入，结论依据程序中的未舍入界限。
- SHA256SUMS.txt 包含除清单自身以外的包内文件摘要。包中只附用于核验的派生数值和脚本，不附原件全文。

## 原件和可选复读

| 文件 | 来源与定位 | SHA-256 |
|---|---|---|
| dual.html | [US9884117B2 英文网页](https://patents.google.com/patent/US9884117B2/en) 实施例 1、4.4、4.5 和表 4、5、6、9、11、20、21、22 | 3011e5b0407b71540e7b88384b98d80bc5c2694c82e3ec904f9fbcc3ced89c69 |
| dual.pdf | [US9884117B2 表 5](https://patentimages.storage.googleapis.com/56/94/90/57de53018a696b/US9884117.pdf#page=86) 与 [图 10](https://patentimages.storage.googleapis.com/56/94/90/57de53018a696b/US9884117.pdf#page=17)，另读第 29 页的图 16 | 86b0780536e972797ff9d9c9da62aca3b89f67c73d37896076eb8a5537294feb |
| ep.pdf | [同族 EP2473527B1 表 5](https://patentimages.storage.googleapis.com/9d/a8/56/feffcf35c92673/EP2473527B1.pdf#page=43) 和[图 10](https://patentimages.storage.googleapis.com/9d/a8/56/feffcf35c92673/EP2473527B1.pdf#page=73)，另核对表 22 | 2fb195a6d75f6289b582183b9925c5789e6ace04e71871e969b2c786447322fa |
| repeat.pdf | [EP3828201A1 表 4a、4b](https://patentimages.storage.googleapis.com/d8/02/fc/13af2e55db17f6/EP3828201A1.pdf#page=23)，另见[跨日描述](https://patents.google.com/patent/EP3828201A1/en) | c5b5e2f585fc1bc63de67e4da75a53d73857c97f9b1fe07c6abde324fe51fa69 |

同族版本提供复读机会。另一族也是同名分子资料，没有证实独立团队复验。网页会更新，哈希可能随抓取时间改变。原件另存为上列文件名后，可选运行以下脚本。表格复读额外用 pypdf 6.21.4，图像复读还用 numpy 2.3.5 和 Pillow 13。原始 PDF 文件变动时需重新核对页码和像素，不应跳过校验。

```text
python -B tables.py dual.html repeat.pdf
python -B bars.py dual.pdf
python -B reread.py dual.pdf ep.pdf
```

[tables.py](tables.py) 只对照汇总表格。[bars.py](bars.py) 重读美版原图。[reread.py](reread.py) 由另一套像素判读规则分别复读美欧两版。欧洲版本表 5 的初值和末次为目视核验，未编写整份欧版表格的自动抄录程序。
