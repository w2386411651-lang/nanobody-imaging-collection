# 第 76 项　缺点时还能认出哪一对

[五页中文简报](output/pdf/nanobody_reference_zh.pdf) · [离线交互图](index.html) · [研究全文](研究结果.md)

第 1、2 页显示模拟完整位置与遮挡限制。第 3 页回到 942 对真实核孔。第 4、5 页为六组显微标尺的后段复核。可直接在浏览器打开交互图，不需要联网。

## 复核方式

用 Python 3.11 或更高版本，在解压后的目录运行 `python -B -S reproduce.py`。不要使用 -O。标准库即可。脚本从保存的数表重算成对比较、抽样区间、真实核孔的邻点冲突及三种等量保留规则，核对 [59 个记录的校验值](source/frozen.md)。会覆盖同名派生 CSV。包内 SHA256SUMS.txt 另列分发文件校验值，换行变化也会改变结果。

完整版附六份 events_*.npz，包含原始平面位置、帧号、前段归属与前段展开坐标。存在这些文件时，还会自动用独立的逆变换和组合公式核查 1,358,356 个后段坐标的主结果。精简版省略逐行定位、简报、交互页及长稿，保留逐对象读数、全部程序和研究说明。只有从原件恢复后才能在精简版核对每条原始定位。

### 三条证据路径

1. [完整模拟](simulation/README.md)与[第一轮遮挡](simulation/mask.md)。[追加比较](simulation/repair_plan.md)、[第二轮结果](simulation/repair.csv)、[任意遮挡证明](methods.md)、[18,000 个环的界](simulation/ring_bounds.csv)。模拟只随包提供派生记录。要重算原始坐标，按下方方式取回九个包。
2. [单细胞核孔](pore/README.md)与[真实点对冲突](real.csv)。完整语义、原件、上一专题配对及校验说明在该子目录。上一级程序自动运行 `pore/reproduce.py`。
3. [前段及后段方案](temporal.md) · [报告权重](weights.md) · [追加选择规则](selection_plan.md) · [按对象的比较](object.csv) · [分组结果](summary.csv) · [选点规则](selection.csv) · [稳定性](uncertainty.csv)。比较均为 G5M 减 GA。覆盖差为百分点，分布核分数不是百分比。[原件和来源](sources.md)。

### 从原件开始

模拟使用[原始清单](simulation/sources.csv)的九个公开压缩包。把文件放入本目录下的 tmp/cir，保持原文件名。check.py 的 --download 选项可以在明确运行时从 EBI 下载缺少的原件，已有完整文件时可以省略。默认的 reproduce.py 不联网。

    python -B -S simulation/check.py tmp/cir --download
    python -B -S simulation/mask.py tmp/cir
    python -B -S simulation/repair.py tmp/cir
    python -B -S simulation/certificate.py tmp/cir

若要从头重建标尺表，另装 NumPy、SciPy、h5py。按[清单](source/members.csv)保留解压路径或改名为成员号加扩展名。将下列命令中的“原件目录”替换为实际目录。spatial.py 可只重算场地筛查，若同时传入 43.hdf5 的路径则重算角点径向分布。

    python source/extract.py 原件目录
    python source/weight.py 原件目录
    python source/spatial.py
    python coordinates.py
    python measure.py
    python choices.py
    python -B -S reproduce.py

外部数值库版本、运算顺序和换行可能改变末位或文件摘要，出现差异时请对照原始数值。资料没有提供核孔的逐位置真实分子身份，不能用模拟正确率替换这一缺口。
