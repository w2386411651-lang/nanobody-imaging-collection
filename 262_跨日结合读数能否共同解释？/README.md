# 跨日结合读数能否共同解释？

纳米抗体前期研究第 72 项。先看[四页简报](output/pdf/nanobody_contrast_zh.pdf)，或直接打开[离线交互图](index.html)。[完整研究稿](研究结果.md)区分主分析和看过结果后追加的比较。

## 复核方式

将整个目录解压至本地。在解压副本中运行 `python reproduce.py`，需要 Python 3.11 或更新版本，无需联网或安装第三方包。请保留断言检查，不要使用 -O。程序会在副本内重写结果 CSV，核对 26 份计划、原始摘录和结果表。压缩包内 SHA256SUMS.txt 另列出成员文件的摘要，不含清单自身。校验按原始字节执行，换行符或浮点数字最后一位改变也会触发提示。

- [原始证据](sources.md)与[推导](methods.md)给出读数来源、假设、逐条公式和条件限制。
- 先后写下[主问题](plan.md)、[读取修订](extension.md)、[三日期比较](joint_plan.md)、[存放表和数学对照](supplement.md)、[档位颜色](color_plan.md)。分析已见前项结果，未公开预注册。
- [汇总表](runs.csv)中 dates 的 0 为低温对照。time 的 one 是约 100 秒，early 是九个截面，all 另加十四个后续截面。core 含最高可见线和三条参照，more 再加低档，tops 只用最高可见线。mono 仅要求响应非降，limited 另要求单位输入响应不增。status 为 fits 表示存在解，individual 表示单通道已冲突，interaction 表示四个通道不能共用两类倍率。limit 是跨通道必要乘积的最大下限，无量纲。
- [五项证据](certificate.csv)与[精确可行值](witness.csv)可分别核实排除与相容。第三天顶端另按次高档解释的例子名为 third_omitted。数值含分数字段，若用电子表格打开，请按文本导入，保留日期前导零。图像和 PDF 为固定快照。

## 可选的原图和独立方法复核

按[来源说明](sources.md)取得论文 PDF 和期刊高清图，另建 inputs 文件夹，分别保存为 article.pdf、mdpi.png。需 NumPy、Pillow、pypdf。下列第一条指令重提坐标，第二条用 SciPy 独立拟合 80 种组合。对已经打包的原始数字，常规复算不需要这些库。请在解压副本内执行。

```
python source/recover.py inputs
python -m source.check_lp
python reproduce.py
```

[校验值](source/frozen.md)覆盖原图提取坐标、公开表格数值及结果，不对作者未公开的数据或实验真实性作保证。报告和可视化
