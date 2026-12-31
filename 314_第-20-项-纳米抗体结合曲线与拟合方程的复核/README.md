# 第 20 项　纳米抗体结合曲线与拟合方程的复核

完整解压后打开 [交互页](index.html)，可切换五个样本和三层显示。打印恢复 nAb6 的完整图。也可直接阅读[四页简报](output/pdf/nanobody_shapecheck_zh.pdf)和[研究结果](研究结果.md)。这是私下审阅材料，未经原作者确认。

## 运行顺序

在本目录下运行，代码无须联网。核验环境为 Python 3.12.14、NumPy 2.5.4、SciPy 1.18.1、pypdf 6.21.4、pdfplumber 0.11.9 和 Pillow 13.0.0。代码在原项目中兼容父目录下的 .research-deps，独立解压可在已装依赖的环境运行。保存原始文件时不要用表格软件重新保存两份工作簿。

    python -B audit.py
    python -B secondary.py
    python -B verify.py
    python -B independent.py
    python -B dense.py --read source/prior
    python -B dense.py --verify
    python -B bli.py
    python -B build.py

重新优化 49 条轨迹可运行 python -B dense.py，随后再次执行 --verify。重新打印网页可使用本机浏览器，纸张 A4，打开背景图形，关闭浏览器页眉页脚。压缩包中的 SHA256SUMS.txt 记录交付时的原始字节，重算后数值末位、换行或 PDF 元数据差别都可能改变散列。建议在副本上复算。

## 数据与代码

- [最初问题](plan.md)、[增密计划](refinement.md)、[源数据复查](source_plan.md)、[方程探索](model_plan.md)、[同文 BLI 对照](bli_plan.md)保留问题的形成过程。先看过图与部分数据再核对模型，未做外部预注册。
- spr.py 从工作簿 XML 读出响应，并读取 PDF 第四页的描线路径。evidence.py 按刻度标定，提取填充小圆与分色轨迹。audit.py 输出 [全部复算](fit_comparisons.csv)、[汇总与坐标](markers.csv)、[图形界限](geometry.json)、[逐列差异](trace_errors.csv)和[轨迹选择](trace_summary.csv)。trace_summary 的 abs_dev 在胜出者为均值时留为 nan，表示无单列偏差可报。默认判据按各原图矢量顶点等权，转折处可能更密。secondary.py 输出[三行敏感性](sensitivity.csv)、[转折后截面](tail.csv)和[含常数项的探索](bli_exploratory.csv)。
- verify.py 从源表另行读取原始数值，用消去幅度后的另一套方法估计中点和标准误，并逐点核验矢量线。independent.py 用 pdfplumber 直接从 PDF 再取线，复现[四点反证与可行反例](independent.md)。两套程序与原表对照，并非两个独立实验。
- [随访说明](shape_notes.md)和 [BLI 说明](bli_notes.md)分别对应 shape.py、dense.py 和 bli.py。source/prior 放有第 19 项读图程序及两份原图来源，用于独立解压后的重读。shape_results.json、bli_results.json 保存构造和数值界限。build.py 将本地结果填入 layout.html，生成无需联网的 index.html。

## 出处与用途

- © Mycroft-West 等（2024），[期刊原文](https://doi.org/10.1038/s41467-024-45419-4)、[论文 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC10864358.1/PMC10864358.1.pdf)、[原表](https://pmc-oa-opendata.s3.amazonaws.com/PMC10864358.1/41467_2024_45419_MOESM7_ESM.xlsx)与图 2。对原文、图和工作表执行数值提取和重绘。补图和评审材料用作文字及图注核对，见研究结果中的来源，未打入复算包。
- © Gil 等（2020），[原文](https://doi.org/10.1038/s41467-020-17836-8)及[工作表](https://pmc-oa-opendata.s3.amazonaws.com/PMC7426870.1/41467_2020_17836_MOESM12_ESM.xlsx)，仅分析标为 BLI - LaM8 的历史记录。
- © Moritani 等（2025），[原文](https://doi.org/10.3390/antib14020029)、[图 4](https://mdpi-res.com/antibodies/antibodies-14-00029/article_deploy/html/images/antibodies-14-00029-g004.png)与[补图归档](https://pmc-oa-opendata.s3.amazonaws.com/PMC12015861.1/antibodies-14-00029-s001.zip)，重新读取图上区间。

公开论文依各自所列 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 和第三方材料标注使用。包内原始文件保持原字节。相关权利归原作者。分析、报告和代码
