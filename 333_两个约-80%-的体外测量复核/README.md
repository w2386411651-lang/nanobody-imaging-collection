# 两个约 80% 的体外测量复核

双击 [index.html](index.html) 可离线查看。[中文报告](研究结果.md)、[核查方法](核查方法.md)、[同行与邻行读数](pairs.csv)、[逐列结果](trace.csv)和[结果数据](results.json)均可单独打开。

这是本地审阅版。公开资料检索、读图、计算与文字未新增实验，未声明独立实验室复现或人员署名。原始 PDF 存在工作区，压缩包只含链接、文件摘要和分析材料。

## 重跑

在解压目录中运行。已有同一版 kib.pdf 时，把它放在 inputs 中，或修改下列命令的输入目录并跳过 fetch.py。fetch.py 只从 [sources.json](sources.json) 指定的东京农工大学机构库读取带有 SHA-256 校验的公开文件。

~~~text
python -m pip install -r requirements.txt
python -B fetch.py
python -B run.py --inputs inputs --out repeat.json
python -B tests.py --inputs inputs --data repeat.json
~~~

测试环境为 Python 3.12.14。要重建页面和两个 CSV，先在副本中运行 python -B run.py 生成 results.json，再运行 python -B refresh.py。不同平台的小数末位可能稍有差别。SHA256SUMS.txt 用于核验包内交付文件。

- [分析前记录](plan.md)及[目视后追加分析](additional.md)说明时间顺序。位置、笔画范围和替代模型依据这份原图确定，未作预注册。
- panels.py 处理图 2.10、2.14 的两幅原生图。标记的对应和各面板读图范围由人工核对。图 2.10 其余三个面板缺少相应色谱定量，不作强行配对。
- models.py 检查统一信号比例、仿射对照和逐段线性不等式。uncertainty.py 检查共同纵轴校正和跨列可行性。tests.py 以独立的相邻斜率合并算法核查可行性，另检查直线半平面交点、线带、边界和峰读数。
- pairs.csv 给出八个图示位置的七对读数。trace.csv 记录默认阈值下 95 列的全部比较，像素差按纵坐标向下为正，等于 A 的像素减去平移后的 B 像素。触及下边界的 15 列单独标明，未列入主要 80 列。第七行没有错开两行的对应数据，留空。
- results.json 中的 cases 以额外像素为键。vertical、concave、monotone 分别比较纵向比例、形状与单纯顺序。pooled 保存跨位置结果。sec 表示上清色谱。数据内的行索引从零开始，中文表格从一开始。
