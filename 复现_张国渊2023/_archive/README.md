# 归档目录（可整目录删除）

本目录存放已被 v4 取代的过程文件，仅作留档，不再使用：

- `probe_sector4.py`：WorkPlane `quickz` 属性探测（一次性）
- `patch_v4.py`：v4 模型补 Ri/Ro 参数的一次性补丁（build_sector4.py 已内置该参数，不再需要）
- `run_transient.py` / `run_transient2.py` / `solve_t_log.txt` / `solve_t2_log.txt`：v3 时代瞬态求解失败尝试
- `run_solve.py`：v3 稳态求解驱动
- `*.mph`：中间/被取代模型（geom / half / sector / sector_x100 / sector_mesh_test，共约 103 MB）

当前基线见上级目录：`zhang2023_L1_sector_v4.mph`（保留未归档）、`build_sector4.py`、`run_solve_v4.py`、`results_v4.md`。
被诊断的 v3 参考模型 `zhang2023_L1_sector_x100_ready.mph` 仍保留在上级目录。
