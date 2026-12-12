# 分布式随机重置的最优速率能跳变几次？

**Sharp bounds and inverse design for optimal rates in distributed resetting**

[中文研究稿 · 12 页](paper/resetting-zh.pdf) · [English manuscript · 8 pages](paper/resetting-en.pdf) · [先例、检索边界与价值判断](PRIOR_ART.md) · [证明复核清单](REVIEW.md)

一个布朗粒子在无界直线上寻找原点。给定一组出发距离和抽样概率，每次失败都要等待，再重新抽取起点。当等待变得昂贵，最优重置速率会突然降低几次？

这份研究稿给出三个相关结果。它们尚未经过独立同行评议。

- 若有 $m$ 个不同正距离，最优速率在正等待成本上最多跳变 $m-1$ 次。退化的全局极小值也占用这一上界，精确形式见中文稿定理 1。
- 在零等待下，给定正的最优速率和对应偶数接触阶，阶数之和为 $2m$ 时，存在唯一一个实现全部条件的 $m$ 点距离分布。证明把接触方程化为广义高斯求积的延拓问题。
- 任意预先指定的 $m-1$ 个严格递增的正等待时间，均可由一个固定的 $m$ 点分布实现为全部跳变点。适当调节的光滑密度也能做到。这个存在性结论不保证同时任意指定每次跳变的两个绝对速率。

![三点例子的两次跳变和成功起点概率](figures/switches.svg)

## 最小的双跳变实例

取扩散系数 $D=1$，三个距离为 $(0.4,2.4,11)$，抽样概率为 $(1,26,373)/400$。固定这些有理参数，只扫描平均等待时间。初次出发与每次重置后的抽样规律相同，等待期间时钟暂停。

| 平均等待时间的严格包围区间 | 较快最优速率约值 | 较慢最优速率约值 | 预期付费次数约值 |
|---|---:|---:|---:|
| (0.00514402379, 0.00514402380) | 19.864 | 0.9977 | 2369 → 130 |
| (0.15082477323, 0.15082477324) | 0.7003 | 0.04081 | 93 → 6 |

严格证书使用 Arb 球算术验证两个区间内各有切换。排除其他切换还依赖解析定理 1。图中虚线只连接两个端点，内部点不最优。

## 复现

实际运行环境为 Linux、CPython 3.12.14。仓库包含所有数值结果、SVG 和成稿。安装依赖后，科学计算和文稿编译均可离线完成。下列命令从仓库根目录运行。

```bash
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python reproduce.py
```

若只复核严格证书，无需绘图库、模拟或排版环境，保留仓库所附的数值中心即可。

```bash
python -m pip install python-flint==0.9.0
python src/certify.py
python src/verify_designs.py
```

若还要构建 PDF，请安装 Noto Serif CJK SC、Noto Sans CJK SC 和 DejaVu Sans 字体。使用 Typst 排公式、ReportLab 生成页眉页脚、pypdf 合并。

```bash
python -m pip install -r requirements-paper.txt
python paper/build.py zh en
```

已有两组依赖时，运行 `python reproduce.py --paper` 将依次重算、验证、模拟、绘图、测试并排版。脚本会更新仓库中的相应生成文件。只跑测试使用 `python -m unittest discover -s tests -v`。本次七项测试均通过。第三方库、字体或系统不同可能影响排版及末位数字。

## 文件对应关系

| 程序或文件 | 内容 | 证据类型 |
|---|---|---|
| `paper/zh.typ`、`paper/en.typ` | 模型、三个定理、证明、数值验证 | 一般结论的依据 |
| `src/inverse.py` | 80 位十进制精度解接触方程，直接对平均时间做泰勒检查 | 生成四个近似中心 |
| `src/verify_designs.py` | 区间雅可比与压缩映射 | 结合全局接触引理验证四个严格解 |
| `src/certify.py` | 端点比较、尾部界、驻点区间排除 | 给定有理参数的双跳变证书 |
| `src/simulate.py` | 正态变量生成布朗首达时间，独立指数时钟逐轮模拟 | 更新公式的统计交叉检查 |
| `src/figures.py` | 生成三幅 SVG 及五次方根响应数据 | 示意与数值对照 |
| `data/designs.json`、`data/design_checks.json` | 中心、接触阶的一半、参数、验证误差上界 | 保留完整中心供复验 |
| `data/certificate.json` | 两个成本窗的局部区间、重置次数和最终出发概率 | 由验证代码重建 |
| `data/simulation.csv`、`data/response.csv` | 种子、样本统计及高阶响应 | 可重复的数值记录 |
| `data/literature.csv` | 部分数据库的查询与返回题名、链接，含交叉重复 | 检索轨迹 |

## 使用边界

物理速率为 $r=D s^2$，成本为 $c=D C$，物理平均首达时间为 $T_c/D$。各距离严格为正。若初次起点固定而后续随机、起点抽样有记忆、重置时钟在等待期间运行、系统有边界或外力，文中定理不能直接套用。代码给出若干实例，未实现对任意输入都能收敛的通用逆向求解器。

本仓库是由 AI 辅助形成、供人类作者复核的研究草稿。未代填署名、单位、许可或投稿声明。准备公开或用于学位工作时，应按实际贡献、所在单位及期刊的要求处理署名、AI 使用披露和独立复核。
