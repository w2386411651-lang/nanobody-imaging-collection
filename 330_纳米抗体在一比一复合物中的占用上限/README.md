# 纳米抗体在一比一复合物中的占用上限

[直接打开离线图](index.html) · [中文报告](研究结果.md) · [数学与读图](数学与读图.md)

**范围**　2026 年 12 月 27 日，本地工作稿。数据来自 Demeler 等 2025 年发表在 *Analytical Biochemistry* 的[原论文](https://doi.org/10.1016/j.ab.2025.115859)。研究使用其[公开作者稿](https://pmc.ncbi.nlm.nih.gov/articles/PMC12131814/)的正文、表 1 和图 2、6、7。未取得仪器原始文件。原作者讨论了化学计量、游离组分过剩和光谱变化。现有理论已说明快速交换下的沉降边界与信号加权问题。

**本次增量**　用同一复合物的摩尔量把两个分母联系起来，计算两份混合物的占用上限。再用两条积分路径、整条曲线的重心上限和荧光响应反例，检验哪些分子数量解释与论文可见读数相容。若原图不是完整同标度的组分分布，重心检验就不适用。若定量校准改变浓度比，应重算上限。即使各项完全相容，也缺少起始材料的单体与功能联合记录。详见[研究结果](研究结果.md)。

用户确定了纳米抗体与前期研究方向。资料整理、图线提取、计算、反例、脚本和文本尚无独立实验、外部复现或本稿的真人审阅记录。文件只交给用户审阅，未代为发布，未指定作者。文献与图像的权利归各自权利人。压缩包不附论文原图或全文。

## 查看和复算

完整解压后在本目录操作。打开 index.html 可离线查看三个交互页。曲线高度按各自峰值归一，滑块数值为假设，图 7 横轴使用记录序号。仅核查交付表与公式时，Python 标准库已足够。

```text
python -B check.py
```

若要从头读图，本次使用 Python 3.12.14 和 [requirements.txt](requirements.txt) 中的版本。按下列顺序运行，建议在副本中执行，重算会更新生成文件。

```text
python -m pip install -r requirements.txt
python -B fetch.py
python -B run.py
python -B row_check.py
python -B check.py
python -B refresh.py
```

fetch.py 只在缺少论文 PDF 或 XML 时从 [sources.json](sources.json) 指定的 NIH 公共地址读取原件，版本由 SHA-256 锁定。已有原件时可放在 inputs 目录，文件名与清单一致。只有下载依赖或缺失原件需要网络。不要用 Python 的 -O 选项，这会跳过断言。

## 文件索引

| 入口 | 用途 |
|---|---|
| [plan.md](plan.md)、[additional.md](additional.md) | 记录原问题、调整顺序与探索性检验 |
| [areas.csv](areas.csv) | 各面板纳米抗体结合上限、最低游离占比、面积和响应倍数 |
| [traces.csv](traces.csv) | 图 6 各列横坐标与两种颜色线的相对高度，单位为像素 |
| [axes.csv](axes.csv) | 图 7 的位置、比例和误差。末五行 B 列空白表示重叠 |
| [results.json](results.json)、[crosscheck.json](crosscheck.json) | 主输出及逐行复核。比例用 0–1 表示，浓度和沉降系数见推导 |
| [conserve.py](conserve.py)、[lines.py](lines.py)、[moment.py](moment.py)、[axes7.py](axes7.py) | 正文解析、图 6 曲线、一阶矩和图 7 坐标检验 |
| [run.py](run.py)、[row_check.py](row_check.py)、[check.py](check.py)、[refresh.py](refresh.py) | 重建主输出、逐行积分、数值校验、更新本地交互图 |

复核会检查面积、重心、舍入上界、两区响应、坐标换算和反例可行性。逐行与逐列积分容许差值分别为 0.02（占比）和 0.04 S（重心），仅作代码差异报警。校验通过不保证图外数据完整，也不能确认原作者实际采用的计算方法。包内 SHA256SUMS.txt 记录各交付文件摘要。
