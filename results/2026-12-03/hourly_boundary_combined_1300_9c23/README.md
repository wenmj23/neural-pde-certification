# 冻结网络非零边界对照材料

固定代码源为仓库提交 7c4bdb0d32631f75d7c5c14d2546902950f69ab8 的 scripts/，输入为 configs/frozen_networks_depth_2026-10-29.json（SHA256 58c6c7532f4bb61d9d6c715cb32be568a103ed2ea2fe249fee6d4bf9b5a910d8）。driver.py 的 Combined 类为研究原型，非公共接口。运行环境 Python 3.12.16、python-flint 0.9.0、mpmath 1.3.0；输出依赖区间、网络导数、Green余项及端点拼接实现正确。

在隔离临时目录复制本目录 driver.py、config.json 及上述输入，输入复制后命名 fixture.json；安装对应依赖，将仓库 scripts 放入 PYTHONPATH，再执行 driver.py（它会在自身所在目录写 results.jsonl，因此不要在本目录直接执行）。逐行结果可与此目录的 results.jsonl 比较。日志重复不算独立网络。阈值事后选择；不是盲测。

原始运行的完整文件哈希清单含本机依赖与未纳入的研究脚本，此处不把该清单当作可独立复现包；下方 SHA256SUMS 核对精选材料。源代码属于同仓库固定提交，不通过缺失文件猜补。
