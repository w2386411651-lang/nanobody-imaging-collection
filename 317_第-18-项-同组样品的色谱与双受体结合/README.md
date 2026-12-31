# 第 18 项　同组样品的色谱与双受体结合

[两页简报](output/pdf/nanobody_independent_zh.pdf) · [交互图](index.html) · [原图核查](inspect.html) · [中文结果](研究结果.md) · [证据与计算](证据与计算.md)

这是本地研究副本。所有计算均为公开体外汇总读数的再分析。先解压整个目录，保持 inputs 子目录原位。原图核查页面可切换定位框。网页不发出数据请求。

## 运行

在此目录内用 Python 3.11 或更新版执行 python -B check.py。核验散列并从已提取的像素带和数表重算五份 JSON，另检查每个构造点、两份图的数值、逐删结果和 HTML 参数，标准库即可。请不要关闭断言。需要重提取像素时，使用 python -B check.py --images。在独立临时目录运行，不覆盖现有表。测试环境为 Python 3.12、NumPy 2.3.5、Pillow 13.0.0、pypdf 6.21.4。JPEG 解码器实现不同可能产生边缘差异。

- hd_extract.py 从随包高清原图提取 hd.csv。extract.py 从出版 PDF 提取 axes.csv 和 bands.csv。PDF 为可选来源，未随包重发。若缺少则 --images 明确跳过 PDF 提取。需要复查时把[原文 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC12452691.1/PMC12452691.1.pdf)保存为 inputs/article.pdf。
- retention.csv 为图 5 邻近正文数值，未检出保留空白。counts.csv 为另外三份来源的原序汇总，仅用于测量分母对照。数值为百分数，nB 空白表示这里未录入可确认的重复数。按原文四行、三行和两行匹配，不填入其他来源。EGFR_other 不能与同研究另一测法并表。
- response.py 计算计入偏差后的区间与跨档比较，见 response.json。compare.py 给出任意连续非降曲线与固定比例的可行性检验及 counts.json。shape.py 求印刷刻度条件下的反例与斜率界，gain.py 求给定单体比例时的精确余量门槛及逐删结果，alternatives.py 存放假设改变后的具体相容例。单独运行这些文件会更新同名输出，建议只在副本操作。
- 数据键 A7aD 表示中间组第 7 天的 α 蓝色第 3 档。aL 为第 2 档，bU 为 β 第 7 档，bJ 为第 6 档，bE 为最高可见线带。只有在确认最高档被画出时才将 bE 作为它的限制。其他缩写见[推导](证据与计算.md)。

## 来源和许可

[Trenker 等，Antibodies 2025, 14(3), 74](https://doi.org/10.3390/antib14030074) 的[图 5](https://mdpi-res.com/antibodies/antibodies-14-00074/article_deploy/html/images/antibodies-14-00074-g005.png)，© 2025 by the authors，按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 使用。图像字节保持原样。本地网页采用局部视窗并叠加可隐藏的定位框，数字和中文分析未将其他来源的全文或原图收入本包。

核对来源的 SHA-256 如下。PMC 的元数据用于版本定位，科学数据来自原文与原图。

| 来源 | SHA-256 |
|---|---|
| 原文 PDF | 1f7c19a6e1857283ce2c6ca71830b3835abe34d697ccf6043a0388f6c582bebb |
| [PMC12452691](https://pmc.ncbi.nlm.nih.gov/articles/PMC12452691/) v1 XML | 844918a0ba84966557b0722d84d91f666a95ea3ea49aa851f814b7b566bf31d9 |
| 图 5 高清 PNG | bc8c9cc568d50b4220f53030b79df224d92201956f6eea64c3d6e5c627af357d |
| [PMC5732883](https://pmc.ncbi.nlm.nih.gov/articles/PMC5732883/) v1 XML | 816a9dea53db7d72f14ad451864507c5e17587e17a8c75387d200ec4610e0c3f |
| [PMC4157601](https://pmc.ncbi.nlm.nih.gov/articles/PMC4157601/) v1 XML | 6876edac5cade8f50520db6ec5b0d6bf06b0d8a7e3cef890d285b40fee7bc829 |
