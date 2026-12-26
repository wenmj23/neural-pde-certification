# 一维 Poisson 方程神经网络解的误差认证

*Certifying Neural Solutions to the 1D Poisson Equation via Signed Residual Reconstruction*

给定一个已经训练好的网络，如何判断它在整个区间上的最大误差是否超过容差？本项目用分段二次或三次多项式重构带符号残差，通过 Green 函数保留正负残差的抵消，再单独估计插值余项，得到最大绝对误差的上下界。

[终稿图表与数据索引](results/2026-12-25/README.md) · [验证器使用说明](docs/certifier_quickstart.md) · [理论笔记](notes/theory.md)

## 快速核对终稿

在仓库根目录使用 Python 3.12 运行。此命令只读取归档数据，无需安装第三方库。

```bash
python scripts/final_report/verify.py
```

脚本对照表 2 和表 5，检查区间、判定数及计时汇总，最后输出 `PASS`。例如，在 12 个多项式源项网络上，容差为 10⁻⁵、每个网络取 97 个残差节点时，二次重构判定了 9 个，三次重构判定了 12 个。判定包括证明达标和证明超限。

![终稿图 4。网格由 16 加密至 64 个单元时，上界与参考中点之比以及成功判定数的变化](results/2026-12-25/figure4.svg)

图中横轴为单元数。左图越接近 1，上界越贴近参考值。右图只展示两种带符号方法，两种基线在该容差下都未能判定。相同单元数下，三次方法使用更多残差节点。

## 用固定权重重新计算

建议在独立 Python 3.12 环境运行。无需 GPU 或重新训练网络。

```bash
python -m pip install -r requirements-certifier.txt
python scripts/certify.py --case configs/examples/shallow_sine.json
python scripts/certify.py --case configs/examples/deep_sine.json
```

两个示例求解零边界正弦问题。给定误差区间 `[L,U]` 和容差 `τ`，判定规则如下。

| 判定 | 条件 | 示例（τ = 0.001） |
| --- | --- | --- |
| 达标 | U ≤ τ | 浅层网络，误差约在 [0.00010307, 0.00010353] |
| 超限 | L > τ | 深层网络，误差约在 [0.00367174, 0.00368027] |
| 未确定 | L ≤ τ < U | 当前区间跨越容差，可尝试增加网格预算 |

要复算终稿的多项式对照、图 5 的误差曲线和两组 12 月正弦实验，运行以下命令。结果写入新的 `results/generated/report_*` 目录，原始记录不变。

```bash
python scripts/final_report/replay.py
```

## 实现与范围

- [二次重构](scripts/arb_reconstruction.py) · [形状余项](scripts/arb_shaped_remainder.py) · [三次重构](scripts/arb_cubic_reconstruction.py) · [停止规则](scripts/certification_pipeline.py)
- 公共命令行入口支持零边界正弦源项和光滑 tanh 网络。多项式源项与非零边界实验使用研究脚本。连续误差界依赖有效的导数包围、边界条件和区间运算。
- 终稿引用的[基础版本 d4a43f0](https://github.com/wenmj23/neural-pde-certification/tree/d4a43f0088861779e3e5515fe9dffb10912fad18)保留了原始代码和历史记录。12 月 25 日的补充实验由 AI 助手在 Linux 上运行，详见[实验说明](results/2026-12-25/README.md)和[整理记录](notes/daily/2026-12-26.md)。
- [历史首页](README_history.md) · [研究日志](notes/daily/) · [中期报告正文](reports/midterm_final_body_2026-11-12.md) · [文献笔记](literature/reading_list.md)
