# P4b 冻结流场相变方案（2026-12-06 夜）

`kw`: P4b 冻结流场 C_lee 阶梯 自锁 COMSOL崩溃

## 方案（scripts/solve_p4b.py）
- 冻结 P4 流场（spf off + notsol 取 P4 解），fully coupled 只解 T+yv；stol=5e-3, maxiter=300, damp=0.8, initstep=0.01, pardiso。
- Lee 源光滑窗口 dT_sm=0.1[K]（原 0.01[K²] 过锐，是 C_lee≥0.03 发散主因之一）。
- 结果：C_lee=0.05/0.2/1/5/12 全收敛（results/p4b_phase_change.csv），F=1027.5N，质量误差 0.0021%；C_lee=18 时 y 过冲>1.05 被守卫拦。

## 关键结论：单向耦合自锁
流场冻结 → 压力固定 → T 被潜热沉钉在 T_sat(p) → dT_pos→0，汽化量有热力学上限（α_max 仅 ~3.4%）。突破途径：①双向耦合（相变反馈密度/压力）；②提高 T_in 降低过冷度（工况待徐洁老师确认，勿擅动）。

## 踩坑（COMSOL/mph）
- `fc.set("jtech","damped")` 非法，只接受 minimal/onevery/once；用 `damp` 数值代替。
- COMSOL server SIGSEGV（hs_err_pid14439/21726.log）多发生在求解器崩溃后的清理操作；solve_p4b 已加 try→rollback（删 std/sol/dataset 三件套）→save→exit(2)。
- 失败遗留坏 std/sol/dataset 会让 P4B_RESUME 续跑混乱——回滚必须删净。
- 续跑命令：`P4B_LADDER="..." P4B_RESUME=1 python3 scripts/solve_p4b.py > results/p4b_runN.log 2>&1 &`

## 状态
- 已提交 4485a57。P4b 阶梯探明上限，下一步要么双向耦合要么等工况确认。
- 阶段总结.md 已追加 P4b 节。
