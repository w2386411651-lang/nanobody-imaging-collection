# 第 19 项　纳米抗体存放前后的结合信号

[三页简报](output/pdf/nanobody_calibration_zh.pdf)　[交互图](index.html)　[中文报告](研究结果.md)　[计算说明](证据与计算.md)

完整解压后打开 index.html，可在 14 个时间、7 条曲线位置、4 个读图余量之间切换。上方比较第 1、3 组，往下滚动可核对四处原图。第二张图同时显示三组。打印恢复默认 100 秒、第 2 条和每侧 2.5 像素。网页不联网。数值在主文中经过舍入，计算使用原精度。本地审阅版，未公开发布。

## 离线核验

在本目录执行，不要用 -O。第一条使用 Python 标准库，从线带表复算正文和两项对照，检查全部位次排列、已保存的模型系数和图上读数。第二条增加原图重新提取、线性规划求解和全部留出点最不利界核对。在 Python 3.12、NumPy 2.3.5、Pillow 13.0.0、pypdf 6.21.4、SciPy 1.18 上验证。重算在临时目录完成，不会改写资料。

    python -B check.py
    python -B check.py --images --lp

- [分析计划](plan.md)、[图表选择](figure_plan.md)、[读图方法](sections.md)和[事后模型](compact_plan.md)保留决策顺序。事后探查和同图留出都不能当成独立样本的前瞻验证。
- extract.py 从两份源图重建 axes.json、bands.csv，包含图示像素位置。时间以秒计，排名从 1 开始，edge 为峰邻域可见上缘。readings.csv 是换算到 nm 后的主区间，reversals.csv 是全体严格反序。重复来源在解析中只计一次。
- model.py 处理区间、非负比例、截距和按组分解的差分约束。analysis.py 生成 analysis.json、readings.csv、reversals.csv、witness.csv。primary 是主时刻，section 是各时刻，age 指后续对初次，fresh 指初次对参考，net 指后续对参考。lo 大于 hi 表示原区间无解，s 为额外允许因子，forced_s 指指定比例时的因子。factor 的前四行是 100 秒，后四行是全部截面，分别按组别、组别加时间、组别加位次、组别加位次与时间的组合进行校正。
- compact.py 通过线性规划产生 compact.json。full 用全体时刻，held 用交错的七个时刻定参，after 只看 130 秒及之后。witness.csv 的 full、held 各含 294 个数学构造点。x 和 y 是一组满足相应余量、同时保留高低次序的值。held 示例按整表的最大测试余量构造，逐项 s_local 从实测读图区间和固定系数单独求出。多解时其他求解器可能返回不同的系数和命中数，验证比较最优目标以及对所有零额外余量训练解的最坏界。逐点构造均非原始实验值。
- contrast.py 复算早先资料 dual.csv 和新增对照 contrast.csv，生成 contrast.json。新增专利中多条线重叠，人工复读的整簇图形框为输入。此步不会从专利图像自动识别各个样品。专利 PDF 不随包分发。完整出处和显示坐标转换见推导。重跑各单独脚本会覆盖同名结果，请在副本操作。

## 资料出处与许可

[原文](https://doi.org/10.3390/antib14020029)及[原图](https://mdpi-res.com/antibodies/antibodies-14-00029/article_deploy/html/images/antibodies-14-00029-g004.png)与[补充材料](https://pmc-oa-opendata.s3.amazonaws.com/PMC12015861.1/antibodies-14-00029-s001.zip) © 2025 Moritani 等，按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 使用。inputs/fig4.png 与 inputs/suppl.zip 保持原字节，inputs/s3.jpg 是补充 PDF 单独嵌入的图像。网页只做局部显示与加框，简报按测得区间重绘。中文分析、图表和代码所有交付文件的散列见 SHA256SUMS.txt，清单自身和压缩包除外。
