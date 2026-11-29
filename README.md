# 干气密封 COMSOL 仿真

液氢/液氧涡轮泵用机械密封端面流场仿真（COMSOL 6.3 + Python `mph`）。

当前阶段：复现 张国渊等《低温高速动静结合型机械密封两相流仿真与实验》（航空学报, 2022），
目标是先"对得上"文献数据（液氢密度 68.9 → 0.19 kg/m³ 等），再展示三维 CFD 相对二维
Reynolds 方程的增量。

## 目录结构

```
复现_张国渊2023/
  build_zhang2023.py   # 参数化建模脚本（几何/网格/求解三阶段）
  params.csv           # 参数的单一来源（论文值 + 假设值）
  results/             # 算例输出（小 CSV / PNG 入库，大输出不入库）
docs/
  文献清单.md          # 文献分组阅读计划与关键数据
  领域地图_尹源2017综述.md
_tmp_read/             # 文献 PDF 的文本提取（txt 不入库）
```

## 环境

- COMSOL Multiphysics 6.3（LiveLink / Java API）
- Python 3.x，依赖：`pip install numpy mph`

## 用法

```bash
python build_zhang2023.py geom   # 只建几何并存盘
python build_zhang2023.py mesh   # 几何 + 网格
python build_zhang2023.py l1     # 几何 + 网格 + 单相层流 + 求解
```

## 约定

- **脚本即模型**：`.mph` 是构建产物，不入库；重要手动调整要迁回 `build_zhang2023.py`
- **参数进 `params.csv`**：论文给出值与假设值分开标注
- 文献 PDF 不入库（版权），引用以 `docs/文献清单.md` 的 DOI 为准
- 每跑完一个算例，把 CSV/图导出到 `results/<case>/` 后提交
