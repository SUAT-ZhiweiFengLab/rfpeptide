# GGC 模板环肽校验报告 — cyclic 模式

## 汇总

| 指标 | 数值 |
|---|---|
| 骨架总数 | 20 |
| 骨架全部通过 | 20/20 |
| designed 序列总数 | 160 |
| 序列全部合规 | 160/160 |
| disulfide_plausible (CA3-CAL <= 6.5 A) | 8/20 |
| CA3-CAL 距离 min/median/max | 5.03 / 7.51 / 10.16 A |
| CA1-CAL 距离 min/median/max | 3.73 / 3.78 / 3.81 A |

> `disulfide_plausible` 是基于 CA-CA 距离的**代理指标**。骨架由 poly-Gly 生成, 不含 SG 原子, 因此无法直接计算 Sg-Sg (~2.05 A); 真正判定二硫键需下游侧链重建。

> **判据语义 (cyclic 主模式)**: `ring_closure_ok` 要求 CA1-CAL < 5.7 A, 是**硬性失败项**; `disulfide_plausible` 要求 CA3-CAL <= 6.5 A, 为**观测性指标**, 不参与通过判定 (主模式环化由肽键闭环承担, Cys3-CysL 二硫键为可选加固)。

## 逐条明细

| tag | L | CA1-CAL | CA3-CAL | 二硫可行 | 序列合规 | 通过 | 失败项 |
|---|---|---|---|---|---|---|---|
| cyclic_diffused_ggc_cyclic_0 | 19 | 3.771 | 5.208 | Y | 8/8 | PASS | - |
| cyclic_diffused_ggc_cyclic_1 | 22 | 3.777 | 8.183 | N | 8/8 | PASS | - |
| cyclic_diffused_ggc_cyclic_10 | 16 | 3.784 | 10.16 | N | 8/8 | PASS | - |
| cyclic_diffused_ggc_cyclic_11 | 22 | 3.734 | 8.73 | N | 8/8 | PASS | - |
| cyclic_diffused_ggc_cyclic_12 | 22 | 3.768 | 7.408 | N | 8/8 | PASS | - |
| cyclic_diffused_ggc_cyclic_13 | 23 | 3.766 | 5.419 | Y | 8/8 | PASS | - |
| cyclic_diffused_ggc_cyclic_14 | 22 | 3.774 | 5.451 | Y | 8/8 | PASS | - |
| cyclic_diffused_ggc_cyclic_15 | 16 | 3.768 | 5.608 | Y | 8/8 | PASS | - |
| cyclic_diffused_ggc_cyclic_16 | 18 | 3.778 | 5.032 | Y | 8/8 | PASS | - |
| cyclic_diffused_ggc_cyclic_17 | 25 | 3.75 | 8.137 | N | 8/8 | PASS | - |
| cyclic_diffused_ggc_cyclic_18 | 19 | 3.79 | 9.215 | N | 8/8 | PASS | - |
| cyclic_diffused_ggc_cyclic_19 | 23 | 3.752 | 6.154 | Y | 8/8 | PASS | - |
| cyclic_diffused_ggc_cyclic_2 | 17 | 3.783 | 7.604 | N | 8/8 | PASS | - |
| cyclic_diffused_ggc_cyclic_3 | 24 | 3.808 | 6.643 | N | 8/8 | PASS | - |
| cyclic_diffused_ggc_cyclic_4 | 16 | 3.787 | 5.077 | Y | 8/8 | PASS | - |
| cyclic_diffused_ggc_cyclic_5 | 16 | 3.761 | 8.892 | N | 8/8 | PASS | - |
| cyclic_diffused_ggc_cyclic_6 | 20 | 3.772 | 9.249 | N | 8/8 | PASS | - |
| cyclic_diffused_ggc_cyclic_7 | 23 | 3.795 | 7.955 | N | 8/8 | PASS | - |
| cyclic_diffused_ggc_cyclic_8 | 22 | 3.79 | 5.527 | Y | 8/8 | PASS | - |
| cyclic_diffused_ggc_cyclic_9 | 18 | 3.803 | 9.412 | N | 8/8 | PASS | - |

