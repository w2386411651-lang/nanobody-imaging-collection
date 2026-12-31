# 原图依据、读数处理和范围

[研究报告](研究结果.md) · [分析次序记录](plan.md) · [复算](README.md)

原图归相应作者和出版方。包内只提供核对所需的数字、校准表、原图链接及检验值。图像从左上角 (0,0) 起算，y 向下增大。以下编号只在同一图内有效，两个面板之间按同一材料匹配仅限同一论文明确的图例。图示均值不视为单次实验原始数据。

## F　Huang 等，Biosensors，2026，16，686

[原文与表 1](https://www.mdpi.com/2079-6374/16/12/686#table_body_display_biosensors-16-00686-t001) · [图 2F](https://www.mdpi.com/2079-6374/16/12/686/pdf#page=11) · [原图](https://mdpi-res.com/biosensors/biosensors-16-00686/article_deploy/html/images/biosensors-16-00686-g002.png) · [读点](source/independent.csv) · [遮挡](source/independent_flags.csv)

- 同文 §2.4.2、§2.10、§3.3.2。默认均值与标准差基于同一制备的三次技术重复。F 的结合信号相对未处理参照，图内另有不同种类信号未用。首日按图标 0 排除。其余 14 日使用浅蓝实线 LS、浅蓝虚线 LD、深蓝实线 BS 和深蓝虚线 BD。此前 G、H、I 的图例对应见[历史点表](source/history.csv)，[温度表](source/transitions.csv)中 R 与此次四种形式无关。
- 纵轴 40 至 120。40% 对应 y=3101.5，120% 对应 2062，其他三条刻度验证见[ticks.csv](ticks.csv)。对中心圆盘、局部圆弧、邻近实线与虚线中心复核。另一路读图保存了原始坐标。两路相互核对后整理，并非严格盲法。55 个可读中心最大差 1 像素。第 0 日四个标记用同一宽范围。第 5 天 LD/BS、第 14 天 BD/BS 均使用两者范围的并集外包区间，允许彼此交换。加回第 0 日另算 F_zero。去掉后两处为 F_clear，去掉所有有疑问的位置为 F_strict。
- 该图不少误差端帽混在不同线条之中。全图宽情景用每侧再加 90 像素，约 6.93 个百分点。按蓝色图形覆盖和可见较长端帽设置，用于检查结论脆弱性，未逐根重建每条误差线。
- 原图 5775 × 4927。SHA-256 为 80d00f7684ec69fea1fe8bcda07352d23718796c90571fded6ad7cb9dd33603b。

## J　Akazawa-Ogawa 等，Journal of Biochemistry，2016

[原文](https://doi.org/10.1093/jb/mvv082) · [图 7](https://pmc.ncbi.nlm.nih.gov/articles/PMC4882646/#mvv082-F7) · [原图](https://cdn.ncbi.nlm.nih.gov/pmc/blobs/db88/4882646/d300b9686007/mvv082f7p.jpg) · [图 7 读点](source/other.csv) · [表 I 对应](source/tableI.csv) · [可见端帽](source/other_notes.csv)

- A、B、C、D 依图例顺序为实心圆、空心圆、空心方、实心方，对应表 I 第一组数据行的 2、1、3、4。表 I 先前曾用于第 11、51 项。本次读取图 7 以核对同文的响应次序。
- 纵轴为残余活性比例，0 在 y=574.5，1 在 63.8。图框底边约 587.5，不作零点。按 1 对应 100% 换算。11 处从左到右按位置编号，未以第一处再归一化。1A、3B、4B、6B 只有局部圆弧，保留范围。第 11 处 B 无独立可辨点，原读数文件给的全框范围为标记缺失之用。主计算彻底删除该格，其他三格保留。39 个可对照的中心差至多 0.5 像素。第 10 处与表 I 标签相同，另算 J_no10，未声称确定共用同一记录。
- 图注定义误差线为标准差，许多端点落在标记内。宽情景纳入可见端帽，每侧再保证至少 20 像素的额外空间，约合 3.92 个百分点。它覆盖了这一图中记录的最长独立端帽到中心距离。原图为 633 × 674。SHA-256 为 e3b4f4302cf5a2f29a2575c67c73c273b8b898506b3d308ed646fb651c60f350。

## WA 与 WB　Wang 等，Frontiers in Bioengineering and Biotechnology，2024

[原文及 §2.15](https://www.frontiersin.org/journals/bioengineering-and-biotechnology/articles/10.3389/fbioe.2024.1440150/full#F9) · [PDF 第 14 页](https://www.frontiersin.org/journals/bioengineering-and-biotechnology/articles/10.3389/fbioe.2024.1440150/pdf#page=14) · [原图](https://www.frontiersin.org/files/Articles/1440150/xml-images/fbioe-12-1440150-g009.webp) · [点、端帽和刻度](source/wang.csv)

只看图 9 的 A 和 B，系列 A 是圆，B 是三角。横轴各八个位置，刻度间隔并不均匀，第 1 处视作参照。纵轴标有百分号，数字印成 0 至 1.2，按 y=471 对应 0、y=96 对应 1.2、1 对应 100% 处理。若坚持将 1 读作 1%，文中该图的绝对百分点量需除以 100，方向和基于像素的判定不变。图注未单独说明分母。原文统一统计说明为均值和标准误，无法由此求出每个点的重复分布。图 A 第 1、3 处，图 B 第 1、2、3、4、6 处保留共同范围。两次估读中心最大差分别为 3 和 2 像素。宽情景额外考虑可辨端帽及 ±10 或 ±32 像素，分别接近标记半宽和较长端帽的量级。未归属端帽留空，不能据此认定误差为零。

原图 1669 × 1758。SHA-256 为 2700122a457aa59d5e5aa767d699c800c6cb30715a9e5eda503a66846aec34a2。

## O　Cheng 等，International Journal of Molecular Sciences，2019

[原文 §2.4.4 及图 6、7](https://www.mdpi.com/1422-0067/20/17/4187#fig_body_display_ijms-20-04187-f007) · [原图](https://mdpi-res.com/ijms/ijms-20-04187/article_deploy/html/images/ijms-20-04187-g007.png) · [柱顶和端帽](source/opt.csv)

图 7b 按图例顺序标为 A、B，只用前六组数值横坐标，第一个位置用于归一化。最右类别对照不属于六个位置。纵轴光密度 0 在 y=1234.414，3.5 在 68.452。柱顶用黑色轮廓范围，两次估读中心差至多 0.243 像素。柱上红色误差线为三次读数的标准差。宽情景把上下端帽之间视为可能范围，另加相同读图容差。报告的是均值之比，不能视为每次重复的比值再平均。该论文给出的末端近似数值仅用于核对，没有替代图上读数。原图 3407 × 1465。SHA-256 为 7159fa3ae760601cea520776db84b5f59e8682b3589b0e516b5e984d6c7324e7。

## 复核和时间顺序

[复核读数](source/review.csv)与各图的坐标表一起确定范围。共 148 格，10 格基线、1 格缺失、137 格纳入各自的主要分析。两份中心都能估计的有 138 格，见[差异表](differences.csv)。读取同一公开图的两个过程它们没有构成新的实验或独立真人复核。33 条校准记录含 2 个被遮住的内插值。各校准差均小于一个像素。

这是有明确纳入条件的定向核对，未做穷尽检索。筛查中因不符合本轮对象范围的文献和后续线索记录于[时间顺序文件](plan.md)，没有把没有检查过的论文当作无反转。主计划初稿和分析扩展仅在本地留存，没有公开预注册。历史点表 SHA-256 为 12539f1b523cc9e5b5337294ecbce95504dc872eef57f6cd9a16a89cedbb46d4，读存放图前保存的[排序表](source/freeze.csv)为 f3fb94246adea8ac567d4ae141dfd63ecc76ba86429e30b97e036b8a25a765e7。
