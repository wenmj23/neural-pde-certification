# 2026-12-09 固定导数预算的余项模式对照

原运行：modecompare_20261209_7e423d0b（浅层 6 条）及 deepmode_20261209_a71f30cb（深层 12 条）；`shallow.jsonl` 和 `deep.jsonl` 保留原始有理数记录。`check.py` 对 18 条记录的界、分类与 9 组余项比例做精确算术复核；执行 `python check.py` 会写出 `checked.jsonl`，请先复制到独立目录再运行，避免覆盖历史输出。不同网格的残差调用数不同，不能宣称等总工作量。区间导数、插值余项及端点拼接仍是证书成立的条件。

`deep_run.py` 和 `shallow_run.py` 是原始脚本，保留原路径约定，需要同级的 `shallowbudget_20261208_7fd301ab/inputs/` 及其中 `prior` 和 python-flint 0.9.0 依赖，并非开箱即用；该完整实验包是早前的独立持久检查点，SHA-256 `9d2286e09a1bce0613a0de6a07c22d792013a68e21eee5af55833667620c74d5`。包内 fixture 与仓库 `configs/frozen_networks_depth_2026-10-29.json` 哈希相同，都是 `58c6c7532f4bb61d9d6c715cb32be568a103ed2ea2fe249fee6d4bf9b5a910d8`。不应把本精选当作完整实验包。源码版本与依赖及网络固定配置见各 protocol；本轮没有重新训练。
