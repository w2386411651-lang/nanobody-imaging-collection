# 第 21 项　纳米抗体结合曲线的五框判据

[四页概览](output/pdf/nanobody_transfer_zh.pdf)　[交互删框图](index.html)　[完整研究报告](研究结果.md)　[数学命题](five.md)　[整数核验](five_exact.py)

这是本地审阅材料，尚未外部同行评议。已公开的源资料与本次 请完整解压。网页离线运行，打印还原五框并列状态。

## 最短核验

在本目录运行 python -B five_exact.py 即可检查一个完整的五框例子。仅使用 Python 标准库。脚本里的五个点和五组可行参数全部写明。运行 python -B theorem_test.py 核对更多有理数小问题。不要用 -O 关闭断言。

证明依次见[指数区间](interval_theorem.md)、[边界复核](theorem_review.md)、[五框上界与下界](five.md)、[证明审查](five_review.md)。一般上界的已有出处和本次尚未确认的创新部分见[数学文献](five_prior.md)及[相邻研究](prior_art.md)。先阅读[原计划](plan.md)、[图形规则](analysis_rules.md)与[五框选取过程](five_plan.md)即可分辨主结果与事后例子。

## 全量核验

在装好依赖的 Python 环境运行。测试版本为 Python 3.12.14、NumPy 2.5.4、SciPy 1.18.1、pdfplumber 0.11.9、pypdfium2 5.13.0、pypdf 6.21.4、Pillow 13.0.0。原工作区兼容上两级的 .research-deps。建议在解压副本中运行，避免改动清单引用的原始结果。文件完整性见 SHA256SUMS.txt，自身和压缩包除外。

    python -B five_exact.py
    python -B theorem_test.py
    python -B ben.py
    python -B ben_points.py
    python -B c1r.py
    python -B readfig.py
    python -B compare.py
    python -B certificate.py
    python -B s10.py
    python -B build.py

- ben.py、ben_points.py、c1r.py 读取原始图中的轨迹和点。三份说明见 [Ben 图线](ben_notes.md)、[Ben 散点](ben_points.md)及 [C1r](c1r_notes.md)。readfig.py 统一生成 coordinates.json，另提取 FcRn、S10 和先前的补图 BLI 线。S10B 取轮廓横坐标 123 至 258.5 点，每 0.25 点一次，只用一对边界相交的内部切片。S10C 保留描线所有端点。按图中标记和源表归一分组区分两线，避免假设工作簿中的行都是独立实验。
- geometry.py、compare.py 产生 [panels.csv](panels.csv) 与 results.json。对于每条图线，把线性轴读数除以最右端值，对数轴还原为 10 的幂再做同等缩放。纵轴除以读线高度差。写 z=xʰ，方程为 (a+bz)/(1−c+cz)，0<c<1，须有 b(1−c)>ac。固定 h 检查每个矩形左右端点的线性约束。搜索范围 h 为 0.25 至 3.5，已到达的搜索端点不是全局界限。遇到找不到可行起点时保留 unknown，不能把网格空缺当成无解。理论区间性及其条件另见证明。
- certificate.py 从边界外侧的线性规划对偶信息提取少量约束，再用 60 位十进制运算消去系数。certificates.json 存有 39 份排除记录，端点从 0 计，U 表示框左端对上沿，L 表示框右端对下沿。witnesses.json 存有 49 个严格可行构造，含 h=1 和数值边界向内约 0.00025 的对照。外侧约 0.0005 的反证与内侧构造给出数值夹界。这些是高精度数值核对。只有 five_exact.py 对指定的真实五框另作了严格的整数幂和分数验证。
- s10.py 按 [S10 原表](source/42003_2025_9166_MOESM3_ESM.xlsx)复算 S10B 与 C，详见 s10_summary.json。build.py 生成本地网页，检查五个位置与原始抽取坐标逐个相等，检查四篇论文合计 5,016 处位置。打印使用 A4 纸、无浏览器页眉页脚、背景图形开启。

## 原始资料

- [FcRn 图 3，第 3 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC3552320.1/PMC3552320.1.pdf#page=3)为 source/a.pdf。另收录 [Ben-Naim 等图 1，第 7 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC13843613.1/PMC13843613.1.pdf#page=7)的完整 PDF。两份均为非商业、禁止演绎类许可的原文，仅在本地原样保存。方法图按读出的几个坐标及数学构造独立绘制。勿将整包视为获准公开再发行。
- [C1r 图 6](https://mdpi-res.com/antibodies/antibodies-15-00092/article_deploy/html/images/antibodies-15-00092-g006.png)为 source/check_c1.png。其余图文列于 [SPR 筛查](screen_spr.md)。[图 S10 的原版 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC12708788.1/42003_2025_9166_MOESM1_ESM.pdf)及[工作簿](https://pmc-oa-opendata.s3.amazonaws.com/PMC12708788.1/42003_2025_9166_MOESM3_ESM.xlsx)按原名保存，见[其他平台筛查](screen_other.md)。
- [Mycroft-West 等](https://doi.org/10.1038/s41467-024-45419-4)的 source/geometry.json 为第 20 项已保存的五条 SPR 矢量线。source/spr.py 引自该项。source/plate.png 是[同文补充 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC10864358.1/41467_2024_45419_MOESM1_ESM.pdf#page=4)第 4 页内嵌的 2057 × 3253 像素原图，使用 pypdfium2 的 get_bitmap 读出，保存为 PNG。原补充 PDF 约 163 MB，未复制进压缩包。该文件 SHA-256 为 5cfac9189edbe60f5f7edbb9cc001a1b878ad8cc96d8dca84c49bbc3f5d05bd0。

全部结论限于图示、工作簿和数学条件，不能用于推断分子机制、实验真伪或临床效果。作者与许可按各论文及对应附件的说明。未公开上传、投稿、发信或代为署名。
