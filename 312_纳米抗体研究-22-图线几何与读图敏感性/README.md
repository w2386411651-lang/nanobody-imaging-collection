# 纳米抗体研究 22　图线几何与读图敏感性

直接打开 [index.html](index.html)。可切换图 1C 的四种情形、改变读图余量、查看 22 条图线上的反证读数。另有[四页简报](output/pdf/nanobody_certified_zh.pdf)、[中文报告](研究结果.md)与[完整数值表](panels.csv)。所有内容留在本地，使用者自行决定是否及如何发布。原始论文与材料的授权条件各自适用。

## 不运行求解器，核对导出的所有核心判断

在本目录使用 Python 3.12，保留默认断言，不启用 -O。下列命令只用标准库。首行运行合成测试，第二行检验两套模型的全部上下界与反证删框，第三行检验不同读图规则，末行检验主半宽网格、单调性、横轴、622 次换列、86 次阈值和两次单像素模拟。若只阅读，已有相应记录。

```text
python -B verify.py --self-test
python -B verify.py --extra --tamper-test --report audit.json
python -B verify.py --source source/masks.json --bounds masks_bounds.json --report masks_audit.json
python -B secondary.py
```

[文件定义](schema.md)　[核验说明](verify_notes.md)　[算法背景与相邻工作](prior.md)　[主判定证据](bounds.json)　[删框与网格](extra.json)　[单调对照](monotone.json)　[读图变化](masks_bounds.json)　[追加核验](secondary_audit.json)

## 从输入重新计算

重建环境为 Python 3.12.14，NumPy 2.5.4、SciPy 1.18.1、Pillow 13.0.0、pypdf 6.21.4、pdfplumber 0.11.9。其他版本可能选择不同的等价解。保留原离线包作比较，在副本上按顺序运行。首次 20 条线直接读取第 21 项的坐标副本 [source/reference.json](source/reference.json)。第 21 项的原图读法与论文来源保留在合辑的 21_transfer 中。两条新图线由 [Met 论文 PDF](source/met.pdf) 读取，出处、授权和刻度见 [Met 说明](met_notes.md)。

图 1 的重新提取需要 [Ben-Naim 等原 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC13843613.1/PMC13843613.1.pdf)。离线合辑已保留原件，程序自动查找相邻的 21_transfer/source 或本地旧专题目录。单项包不重复附上该 PDF。若单独重做读图，可将原件命名为 PMC13843613.1.pdf 放在 source 目录。校验值为 61965e311ba14f018c113165c6a7849c0ddd6cfabe320b161eba1beb2459e787。代码只在内存中测试单像素变更，不输出更改后的原图。

```text
python -B met.py
python -B certify.py
python -B masks.py
python -B extras.py
python -B swap.py
python -B edge.py
python -B raw.py
python -B build.py
```

重新执行上面的独立核验。求解器是候选生成程序，遇到未能判定的参数不能当作不存在。判读以独立核验实际通过的记录为准。原始读数保留小数位见各 JSON。内置有校验的全量输入和当前执行版本匹配。无须联网打开交互页。打印版由浏览器 A4 输出，页面排版和数值表另有检查。

## 执行记录与限制

- 22 条图线按原定顺序全部保留。先记录[主计划](plan.md)，看到 1C 接近 2 像素后追加[读图规则](sensitivity_plan.md)，看到末列影响后追加[像素试验](edge_plan.md)。研究问题的发现顺序见中文报告。没有向外部注册研究方案。
- 在空目录只放脚本、版式、前次坐标、两份来源 PDF 后重算，18 份生成的坐标、数据表、证据、核验记录和交互页与本批文件逐字节相同。PDF 的版式单独查看。对编码后图像字节的另一读取方式在 raw.py，原始灰度平面 SHA-256 为 5f05425097bb94345d6bf1784ceea3f6e7825df045c37626f6f9fb01963e6462。
- 证据限于图面独立误差框，方法不能据此校正实验参数。分开实现的验证程序与外部研究团队的独立复现有区别。没有新增实验或临床证据。
