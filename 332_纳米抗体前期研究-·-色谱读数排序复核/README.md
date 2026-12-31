# 纳米抗体前期研究 · 色谱读数排序复核

先打开 [index.html](index.html) 或 [中文报告](研究结果.md)。可离线查看，交互图不加载外部脚本或字体。根据已发表补图做的探索性复核，属于已有色谱研究的补充。未还原真实样品编号，未进行新实验，未对外发布。

## 交付文件

- [分析前记录](plan.md)、[补充与事后决策](additional.md)、[核查方法](核查方法.md)。
- [逐点区间](intervals.csv)记录两图各情景共 1347 行，包含重用记录。只在同一 panel 和 case 内按 index_0 查找，不能把它当作样品 ID。pixel_y_panel 加 y_offset 为原图像素行。坐标从零开始。chain_0 和 pair_0 为两个独立的组号，空白表示未用于这一组合。数值区间为相对变化的百分数，显示值经舍入，判断使用精确值。
- [构造折线](constructed.csv)只含主分析上图 41 行和下图 42 行。exact 列以分数或整数保存数学构造值，不能用作实测数据。
- [原图证据](witnesses.json)各行依次为像素列、面板内像素行、十进制 RGB 值、圆心列下上界、圆心行下上界。主分析两个面板键为 0 和 6663，对应上下图的行偏移。
- [复算结果](results.json)中 cases 给出各情景的取样规则、每轴读图余量和附加百分点。chains 为反序链，antichain 是拟合的候选子集，sign_pairs 为判断升降的点对，stress 提供各临界值的精确分数和两侧证明。decreasing 仅用于方向反转对照。
- [来源索引](sources.json)含原始 TIFF 和文章 XML 的固定版本链接与 SHA-256。文章只提供解释背景。原图和全文不随压缩包转发。

## 复算

先解压，在本目录运行。使用 Python 3.11 或更新版，保留断言，不加 -O。只复核区间、反序链、阈值和构造折线无需原图或第三方依赖，也无需网络。

```text
python check.py
```

从原图重做时，另需 [requirements.txt](requirements.txt) 中的依赖。fetch.py 仅从来源索引下载缺少的两个公开文件至 inputs，并核对内容摘要。也可以自行将同版本文件放在该目录。大图处理建议预留约 2 GB 可用内存。以下命令会重建同名派生文件，建议在副本中执行。

```text
python fetch.py
python extract.py
python run.py
python check.py --raw
python export.py
python refresh.py
```

检查时出现 Edge contact 提示，表示某个附加情景在矩形相接时以极小的附加容差检验折线。主分析两图另外要求严格的未外扩验证通过。详情见方法文档。运行全部脚本以后，可按压缩包内 SHA256SUMS.txt 核对文件。输出中的两幅图不能合计，所有工作仅交付给用户本人。
