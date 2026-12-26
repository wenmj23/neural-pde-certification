# 终稿实验与复现说明

[返回首页](../../README.md) · [复核脚本](../../scripts/final_report/verify.py) · [重算脚本](../../scripts/final_report/replay.py)

## 图表与原始记录

| 报告位置 | 复核内容 | 数据 |
| --- | --- | --- |
| 表 1 | 训练配置与固定权重 | [多项式](../2026-11-02/new_forcing_study/training_metadata/) · [正弦](../2026-11-02/sine_frequency_study/training_metadata/) |
| 表 2–4、图 4 | 相同网格下的四种方法 | [144 条对照](../2026-11-02/new_pinn_baselines/accuracy/records.json) · [连续参考区间与证书](../2026-11-02/new_forcing_study/certificates/) |
| 图 5 | 双隐层网络，源项 12x²，seed 402，16 个单元 | [1,025 个绘图点](profile.csv) · [计算脚本](../../scripts/final_report/profile_curve.py) |
| 表 5、图 6 | 相同残差节点数的决策与耗时 | [实验设置](plan.json) · [216 次测量](equal_calls.json) · [72 组中位数](equal_calls_medians.json) |
| 表 6–7 | 正弦频率与容差 | [频率实验](../2026-11-02/sine_frequency_study/) · [逐级加密](../2026-11-08/sine_fixed_tolerance_online/) · [近阈值测试](../2026-11-08/sine_near_threshold_timing/) |
| 表 8、图 7 | 网格上限 | [12 月 5 日记录](../2026-12-05/sine2nets_20261205_0900_d84b/) · [8 次复算](sine_caps.json) |
| 第 5.13 节 | 常数余项与矩方法 | [12 月 9 日记录](../2026-12-09/mode_comparison/) · [9 组配对](sine_modes.json) |
| 第 6.1–6.2 节、表 9 | 可靠性检查 | [Green 权重](../2026-12-07/hourly_green_matrix/) · [分数系数](../2026-11-26/fractional_source_audit/) · [故障对照](../2026-11-29/half_hour_false_derivative_control/) |
| 表 10、第 6.5 节 | 不同停止目标与边界扩展 | [固定网格](../2026-11-02/new_pinn_baselines/timing/) · [193 节点](equal_calls_medians.json) · [收紧区间](../2026-11-02/new_forcing_study/time_to_goal/) · [非零边界](../2026-12-05/splitend_20261205_2300_1070c471/) |

## 从仓库根目录运行

```bash
python scripts/final_report/verify.py
python scripts/final_report/figures.py
```

这两条命令只用 Python 标准库。第一条读取归档文件，核对表 2 的 64 单元结果和表 5 的判定数、区间紧度与耗时汇总，并检查两组正弦实验的匹配记录。第二条在 `results/generated/report_figures/` 生成图 3–6 的 SVG。图 5 的采样仅用于展示，连续保证来自区间计算。

```bash
python -m pip install -r requirements-certifier.txt
python scripts/final_report/replay.py
```

重算程序从仓库读取冻结网络，先完成等节点数计时，再重算同网格对照、正弦网格上限、余项模式、连续参考区间和图 5 数据。它将新结果与归档比较，输出目录在启动时显示。表 6–7、表 9 和非零边界等历史研究可按上表查阅，未纳入这一条命令。

12 月 5 日的原始配置保留了当时的绝对路径，12 月 9 日的原始驱动依赖旧目录。重算脚本从本仓库定位相同的冻结权重并核对哈希。使用分数系数时请用[有理数源项实现](../../scripts/arb_polynomial_forcing.py)，旧原型仅用于预设整数系数。

## 结果如何解读

12 月 25 日的补充实验由 AI 助手在 Linux、Python 3.12.16、python-flint 0.9.0 和 mpmath 1.3.0 下运行，未重新训练网络。归档数据基于版本 `d4a43f0`，后续复算单独保存。144 条同网格记录和 120 条重构记录有重叠，不能将它们当作独立样本相加。

表 5 每组先预热一次，再按打乱的顺序各测三次。每个网络取中位数后，再对 12 个网络取中位数。计时包含权重读取、验证器构造、网格和认证计算，排除训练、参考值计算及导出。不同阶数需要的导数阶数和调用次数不同，实际耗时及排序可能变化。
