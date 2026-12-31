# 纳米抗体热后结合信号的读图复核

解压后直接打开 [两页中文简报](output/pdf/nanobody_activity_readouts_zh.pdf) 或 [交互试算](index.html)。在交互图中修改读图偏差或整段标志的放大倍数，可以看到五个区间是否还相隔。页面能离线运行，需保留同目录的原图文件。

[中文报告](研究结果.md)　[公式、反例和对照](证据与计算.md)　[图源署名](图源.md)　[复算数据](results.json)

## 离线验证

在解压后的本目录执行。Python 3.12.14 实测通过。不要用 -O 关闭断言。

    python -B analyse.py
    python -B check.py

这两步只需要标准库。第一项从 [原图像素表](pixels.csv)、[网页像素表](web_pixels.csv)、[取色设置](settings.json)、[光谱统计](spectral.json) 和 [四行文献对照](ewert.csv) 复核结果。第二项不导入第一项程序，分别进行端点穷举、直线参数平面交点核查、水平平移排序及文件散列核查。

## 从两份公开图重新提取数字

程序需要 NumPy 和 Pillow。下列命令会核对本地两幅已署名图片的字节，重新产生读图区间并与保存结果比较。

    python -B digitize.py

如果有完整工作目录的 inputs 缓存，执行 python -B digitize.py --source 可额外核查原文 PDF 嵌入图与本地图片的每个像素、原文图注、网页原图和补充文件。在只有压缩包的副本中可选下列联网复算。

    python -m pip install -r requirements.txt
    python -B digitize.py --fetch

联网核对只读取 [sources.json](sources.json) 中的四份 PMC 公开文件。在线版本若变化，程序会拒绝按旧版的散列继续核对。Ewert 论文以网页原表手工转录，不在下载列表中。前一轮 15 篇文献的署名对照沿用第 10 专题的功能核查缓存，与本次数字化无关。没有读者邮箱、个人账户或任何投稿信息。

## 文件字段

- pixels.csv 和 web_pixels.csv 的 x、zero、px_per_unit 为图上横向位置、零轴及每单位吸光度对应的纵向像素。r 和 p 分别指红色与紫色，top 和 bottom 都是自上而下的像素行号。两种分辨率有不同的零轴。
- results.json 的 B 为五个内点，B_with_boundary 添加右侧端点，A_inside 为另一个样品的两个清楚内点。bands 内的 lo、hi 和 centre 为小数比例。gap_relaxed 第一项为各点容许独立零轴时的最大下界减最小上界，负值代表区间交叠。shared_zero 是共同背景的代数检验。stress 改变额外读图像素，dilation 改变原图可见标志和误差线范围的倍数。
- brief.html 可作为简报的打印源，使用 A4 纸张、无页边距、开启背景图形。浏览器字体不同可能影响分页。交付 PDF 已逐页渲染核对。
- [初始问题](plan.md)、[看到图后的计划](curve_plan.md)、[附加检验](limits_plan.md)记录了结果选择的先后顺序。选择部分来自已看到的图形，不能视作盲法验证。

完整报告只对测量读数作统计判断。数据、图形和文字均供本地审阅。
