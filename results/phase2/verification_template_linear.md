# GGC 模板环肽校验报告 — linear 模式

## 汇总

| 指标 | 数值 |
|---|---|
| 骨架总数 | 20 |
| 骨架全部通过 | 20/20 |
| designed 序列总数 | 160 |
| 序列全部合规 | 160/160 |
| disulfide_plausible (CA3-CAL <= 6.5 A) | 0/20 |
| CA3-CAL 距离 min/median/max | 20.15 / 25.38 / 33.77 A |
| CA1-CAL 距离 min/median/max | 23.70 / 27.91 / 36.81 A |

> `disulfide_plausible` 是基于 CA-CA 距离的**代理指标**。骨架由 poly-Gly 生成, 不含 SG 原子, 因此无法直接计算 Sg-Sg (~2.05 A); 真正判定二硫键需下游侧链重建。

> **判据语义 (linear 对照)**: 本模式刻意不加 `inference.cyclic`, 肽链 1-L 天然开口, 因此 CA1-CAL 预期为 25-35 A, `ring_closure_ok` **只作观测记录, 不计入失败项**; `disulfide_plausible` 同理仅为观测列。linear 组存在的意义是给出"不环化"的长度/序列基线对照。

## 逐条明细

| tag | L | CA1-CAL | CA3-CAL | 二硫可行 | 序列合规 | 通过 | 失败项 |
|---|---|---|---|---|---|---|---|
| linear_diffused_ggc_linear_0 | 21 | 29.095 | 26.849 | N | 8/8 | PASS | - |
| linear_diffused_ggc_linear_1 | 20 | 28.618 | 26.043 | N | 8/8 | PASS | - |
| linear_diffused_ggc_linear_10 | 18 | 31.578 | 28.342 | N | 8/8 | PASS | - |
| linear_diffused_ggc_linear_11 | 19 | 26.087 | 24.731 | N | 8/8 | PASS | - |
| linear_diffused_ggc_linear_12 | 16 | 23.695 | 20.146 | N | 8/8 | PASS | - |
| linear_diffused_ggc_linear_13 | 20 | 30.051 | 26.23 | N | 8/8 | PASS | - |
| linear_diffused_ggc_linear_14 | 19 | 26.927 | 24.713 | N | 8/8 | PASS | - |
| linear_diffused_ggc_linear_15 | 20 | 33.407 | 29.503 | N | 8/8 | PASS | - |
| linear_diffused_ggc_linear_16 | 20 | 30.037 | 24.191 | N | 8/8 | PASS | - |
| linear_diffused_ggc_linear_17 | 23 | 33.612 | 30.671 | N | 8/8 | PASS | - |
| linear_diffused_ggc_linear_18 | 25 | 36.507 | 33.766 | N | 8/8 | PASS | - |
| linear_diffused_ggc_linear_19 | 16 | 26.962 | 25.4 | N | 8/8 | PASS | - |
| linear_diffused_ggc_linear_2 | 17 | 24.435 | 22.044 | N | 8/8 | PASS | - |
| linear_diffused_ggc_linear_3 | 18 | 24.168 | 23.135 | N | 8/8 | PASS | - |
| linear_diffused_ggc_linear_4 | 17 | 25.114 | 21.842 | N | 8/8 | PASS | - |
| linear_diffused_ggc_linear_5 | 17 | 24.458 | 21.108 | N | 8/8 | PASS | - |
| linear_diffused_ggc_linear_6 | 19 | 27.208 | 25.356 | N | 8/8 | PASS | - |
| linear_diffused_ggc_linear_7 | 17 | 25.672 | 22.771 | N | 8/8 | PASS | - |
| linear_diffused_ggc_linear_8 | 20 | 29.529 | 25.915 | N | 8/8 | PASS | - |
| linear_diffused_ggc_linear_9 | 25 | 36.815 | 33.619 | N | 8/8 | PASS | - |

