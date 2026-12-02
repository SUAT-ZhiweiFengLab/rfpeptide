# 全原子校验报告 — cyclic

生成时间(UTC): 2026-11-29T02:59:21Z

## 指标口径（两套并列，不可互换）

| 指标 | 层级 | 判据 | 来源 |
|---|---|---|---|
| `disulfide_plausible` | Phase 2 **Cα 代理** | Cα3–CαL ≤ 6.5 Å | 脚本 09 |
| `disulfide_bonded` | Phase 3 **Sγ 实测** | SG–SG ≤ 2.5 Å 且 60° ≤ \|CB–SG–SG–CB\| ≤ 120° | 脚本 12 |

> Phase 2 列仅作粗筛参照，结论以 Phase 3 的 Sγ 几何为准。

## 打分后端

| backend | 行数 | 打分口径 |
|---|---|---|
| openmm | 160 | amber14-all + GBN2 单点能，`dE_interaction = E_complex − E_peptide − E_receptor`（**不是**结合自由能） |

> 两个后端的两套数字**不可比、不可合并统计**。本表若同时出现 openmm 与 rosetta，请分后端阅读。

## 汇总

| 项 | 值 |
|---|---|
| n_rows | 160 |
| backends | {'openmm': 160} |
| n_geometry_ok | 159 |
| n_disulfide_bonded | 159 |
| disulfide_bonded_rate | 0.9938 |
| n_seq_match | 160 |
| sg_sg_dist | {'n': 160, 'min': 2.005, 'median': 2.132, 'max': 9.189} |
| iface_contacts | {'n': 160, 'min': 24.0, 'median': 54.5, 'max': 119.0} |
| dG_separated | {'n': 0} |
| dE_interaction_kcal | {'n': 160, 'min': -48.92, 'median': -23.4, 'max': 2979.07} |

## Cα 代理 vs Sγ 实测 交叉表

| | Sγ 成键 | Sγ 未成键 |
|---|---|---|
| **Cα 代理判为可行** | 64 | 0 |
| **Cα 代理判为不可行** | 95 | 1 |

- 一致: 65；**假阳性**（代理可行 / 实测不可行）: 0；**假阴性**（代理不可行 / 实测可行）: 95
- 代理整体一致率: 40.6%（n=160）

> 假阳性显著 ⇒ Phase 2 的 Cα≤6.5 Å 阈值偏松；假阴性显著 ⇒ 阈值偏紧。此表是 Phase 2 结论可靠性的直接检验。

## 逐条结果

| tag | sample | scoring_backend | seq_match | sg_sg_dist | cb_sg_sg_cb | cb_sg_sg_cb_post_abs | disulfide_bonded | n_ion_pairs | iface_contacts | min_iface_dist | dE_interaction_kcal | dG_separated | dSASA | hbonds_int | disulfide_topology | status_geo |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| cyclic_diffused_ggc_cyclic_0 | 1 | openmm | True | 2.108 | -89.36 | 89.33 | True | 1 | 52 | 2.708 | -24.62 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_10 | 1 | openmm | True | 2.475 | 89.71 | 89.66 | True | 1 | 32 | 2.851 | 6.4 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_12 | 1 | openmm | True | 2.104 | 89.9 | 89.89 | True | 1 | 58 | 2.841 | -10.13 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_14 | 1 | openmm | True | 2.116 | 89.28 | 89.27 | True | 1 | 55 | 2.765 | -24.45 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_16 | 1 | openmm | True | 2.111 | 89.87 | 89.88 | True | 1 | 52 | 2.72 | -16.96 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_18 | 1 | openmm | True | 2.438 | 89.71 | 89.69 | True | 1 | 101 | 2.749 | -48.47 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_2 | 1 | openmm | True | 2.116 | -90.27 | 90.3 | True | 1 | 51 | 2.377 | -0.28 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_4 | 1 | openmm | True | 2.087 | 89.38 | 89.37 | True | 1 | 55 | 2.882 | -27.98 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_6 | 1 | openmm | True | 2.334 | 89.83 | 89.86 | True | 1 | 48 | 2.776 | -31.8 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_8 | 1 | openmm | True | 2.15 | -89.67 | 89.63 | True | 1 | 96 | 2.367 | 84.74 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_0 | 2 | openmm | True | 2.071 | -89.56 | 89.58 | True | 1 | 62 | 2.708 | -32.64 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_10 | 2 | openmm | True | 2.471 | 89.6 | 89.66 | True | 1 | 35 | 2.807 | 7.7 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_12 | 2 | openmm | True | 2.123 | 89.62 | 89.63 | True | 1 | 59 | 2.791 | -17.13 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_14 | 2 | openmm | True | 2.1 | -89.59 | 89.62 | True | 1 | 48 | 2.751 | -32.19 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_16 | 2 | openmm | True | 2.338 | -87.57 | 87.54 | True | 1 | 58 | 2.499 | 0.39 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_18 | 2 | openmm | True | 2.21 | -89.34 | 89.39 | True | 1 | 91 | 2.7 | -24.38 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_2 | 2 | openmm | True | 2.116 | -90.25 | 90.23 | True | 1 | 54 | 2.378 | -5.63 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_4 | 2 | openmm | True | 2.093 | 89.54 | 89.51 | True | 1 | 66 | 2.865 | -29.34 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_6 | 2 | openmm | True | 2.339 | -89.9 | 89.92 | True | 1 | 45 | 2.762 | -33.89 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_8 | 2 | openmm | True | 2.083 | 90.05 | 89.96 | True | 1 | 47 | 2.789 | -32.3 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_0 | 3 | openmm | True | 2.098 | -89.65 | 89.67 | True | 1 | 52 | 2.707 | -23.91 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_10 | 3 | openmm | True | 2.475 | -90.04 | 90.06 | True | 1 | 39 | 2.828 | 7.51 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_12 | 3 | openmm | True | 2.124 | 89.64 | 89.63 | True | 1 | 85 | 2.786 | -24.15 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_14 | 3 | openmm | True | 2.104 | -90.39 | 90.41 | True | 1 | 47 | 2.782 | -24.62 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_16 | 3 | openmm | True | 2.31 | -87.36 | 87.39 | True | 1 | 61 | 2.708 | -11.08 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_18 | 3 | openmm | True | 2.447 | 89.91 | 89.85 | True | 1 | 101 | 2.745 | -42.16 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_2 | 3 | openmm | True | 2.111 | -90.33 | 90.32 | True | 1 | 46 | 2.378 | 1.12 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_4 | 3 | openmm | True | 2.092 | -89.13 | 89.16 | True | 1 | 52 | 2.795 | -26.39 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_6 | 3 | openmm | True | 2.339 | -90.0 | 89.95 | True | 1 | 46 | 2.771 | -37.12 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_8 | 3 | openmm | True | 2.047 | 89.86 | 89.85 | True | 1 | 80 | 2.827 | -35.22 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_0 | 4 | openmm | True | 2.082 | -89.75 | 89.76 | True | 1 | 52 | 2.71 | -25.85 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_10 | 4 | openmm | True | 2.486 | 89.62 | 89.67 | True | 1 | 34 | 2.834 | -8.88 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_12 | 4 | openmm | True | 2.122 | 89.73 | 89.71 | True | 1 | 64 | 2.813 | -17.51 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_14 | 4 | openmm | True | 2.115 | 89.27 | 89.27 | True | 1 | 55 | 2.777 | -24.73 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_16 | 4 | openmm | True | 2.005 | -90.11 | 90.15 | True | 1 | 49 | 2.513 | 0.05 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_18 | 4 | openmm | True | 2.453 | -90.11 | 90.1 | True | 1 | 88 | 2.743 | -28.08 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_2 | 4 | openmm | True | 2.318 | -90.27 | 90.35 | True | 1 | 48 | 2.388 | -1.55 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_4 | 4 | openmm | True | 2.086 | 89.51 | 89.54 | True | 1 | 55 | 3.137 | -31.23 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_6 | 4 | openmm | True | 2.375 | -89.8 | 89.84 | True | 1 | 50 | 2.746 | -32.32 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_8 | 4 | openmm | True | 2.149 | -89.66 | 89.65 | True | 1 | 59 | 3.016 | -29.37 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_0 | 5 | openmm | True | 2.089 | 89.79 | 89.79 | True | 1 | 53 | 2.707 | -23.32 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_10 | 5 | openmm | True | 2.475 | 89.72 | 89.69 | True | 1 | 35 | 2.854 | 1.03 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_12 | 5 | openmm | True | 2.126 | 89.55 | 89.55 | True | 1 | 118 | 2.789 | -5.45 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_14 | 5 | openmm | True | 2.096 | -89.63 | 89.6 | True | 1 | 46 | 2.784 | -32.99 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_16 | 5 | openmm | True | 2.309 | -87.34 | 87.36 | True | 1 | 65 | 2.714 | -24.07 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_18 | 5 | openmm | True | 2.296 | -89.96 | 89.98 | True | 1 | 115 | 2.746 | -43.48 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_2 | 5 | openmm | True | 2.117 | -90.19 | 90.17 | True | 1 | 46 | 2.378 | -4.84 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_4 | 5 | openmm | True | 2.088 | 89.48 | 89.46 | True | 1 | 66 | 2.746 | -0.05 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_6 | 5 | openmm | True | 2.335 | 89.84 | 89.92 | True | 1 | 56 | 2.773 | -29.9 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_8 | 5 | openmm | True | 2.071 | 90.24 | 90.23 | True | 1 | 72 | 2.734 | -32.52 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_0 | 6 | openmm | True | 2.084 | -89.73 | 89.7 | True | 1 | 59 | 2.709 | -26.9 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_10 | 6 | openmm | True | 2.477 | -90.13 | 90.09 | True | 1 | 36 | 2.799 | -1.8 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_12 | 6 | openmm | True | 2.124 | 89.63 | 89.66 | True | 1 | 58 | 2.863 | -15.22 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_14 | 6 | openmm | True | 2.113 | 89.76 | 89.74 | True | 1 | 49 | 2.787 | -30.22 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_16 | 6 | openmm | True | 2.107 | 90.0 | 89.99 | True | 1 | 56 | 2.496 | -7.23 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_18 | 6 | openmm | True | 2.433 | 91.16 | 91.15 | True | 1 | 83 | 2.72 | -33.19 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_2 | 6 | openmm | True | 2.106 | -90.32 | 90.35 | True | 1 | 62 | 2.378 | -10.72 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_4 | 6 | openmm | True | 2.09 | 89.48 | 89.48 | True | 1 | 63 | 2.761 | -5.4 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_6 | 6 | openmm | True | 2.332 | 89.88 | 89.87 | True | 1 | 77 | 2.777 | -38.19 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_8 | 6 | openmm | True | 2.101 | -89.8 | 89.8 | True | 1 | 68 | 2.821 | -32.06 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_0 | 7 | openmm | True | 2.093 | -89.6 | 89.58 | True | 1 | 53 | 2.711 | -24.54 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_10 | 7 | openmm | True | 2.478 | 89.68 | 89.68 | True | 1 | 36 | 2.857 | 0.25 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_12 | 7 | openmm | True | 2.123 | 89.64 | 89.67 | True | 1 | 108 | 2.796 | -3.32 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_14 | 7 | openmm | True | 2.114 | 89.78 | 89.74 | True | 1 | 50 | 2.787 | -35.81 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_16 | 7 | openmm | True | 2.1 | 89.83 | 89.81 | True | 1 | 62 | 2.5 | -6.44 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_18 | 7 | openmm | True | 2.422 | -89.86 | 89.88 | True | 1 | 93 | 2.851 | -36.47 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_2 | 7 | openmm | True | 2.116 | -90.19 | 90.22 | True | 1 | 48 | 2.377 | -2.11 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_4 | 7 | openmm | True | 2.095 | 89.49 | 89.46 | True | 1 | 64 | 2.885 | -29.1 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_6 | 7 | openmm | True | 2.338 | -89.92 | 89.9 | True | 1 | 44 | 2.769 | -30.97 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_8 | 7 | openmm | True | 2.088 | -89.52 | 89.55 | True | 1 | 108 | 2.391 | 70.77 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_0 | 8 | openmm | True | 2.105 | 89.53 | 89.51 | True | 1 | 47 | 2.706 | -21.08 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_10 | 8 | openmm | True | 2.472 | -90.11 | 90.09 | True | 1 | 38 | 2.848 | 6.19 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_12 | 8 | openmm | True | 2.126 | -89.81 | 89.82 | True | 1 | 117 | 2.771 | -2.59 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_14 | 8 | openmm | True | 2.081 | -89.74 | 89.71 | True | 1 | 48 | 2.785 | -32.82 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_16 | 8 | openmm | True | 2.332 | -87.5 | 87.49 | True | 1 | 40 | 2.496 | -4.2 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_18 | 8 | openmm | True | 2.298 | -90.05 | 90.02 | True | 1 | 119 | 2.581 | -36.61 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_2 | 8 | openmm | True | 2.113 | -90.2 | 90.19 | True | 1 | 49 | 2.379 | 2.78 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_4 | 8 | openmm | True | 2.088 | 89.43 | 89.43 | True | 1 | 66 | 2.761 | -1.78 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_6 | 8 | openmm | True | 2.361 | -89.65 | 89.63 | True | 1 | 43 | 2.773 | -31.4 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_8 | 8 | openmm | True | 2.038 | 90.2 | 90.22 | True | 1 | 84 | 2.709 | -30.0 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_1 | 1 | openmm | True | 2.271 | 91.53 | 91.57 | True | 1 | 65 | 2.644 | -12.84 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_11 | 1 | openmm | True | 2.266 | 89.62 | 89.57 | True | 1 | 44 | 2.775 | -45.91 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_13 | 1 | openmm | True | 2.067 | 90.09 | 90.12 | True | 1 | 84 | 2.835 | -22.39 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_15 | 1 | openmm | True | 2.086 | -89.86 | 89.88 | True | 1 | 44 | 2.799 | -21.44 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_17 | 1 | openmm | True | 2.196 | 90.31 | 90.32 | True | 1 | 76 | 2.813 | -30.99 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_19 | 1 | openmm | True | 2.071 | 89.71 | 89.72 | True | 1 | 52 | 2.474 | -19.31 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_3 | 1 | openmm | True | 2.121 | 89.73 | 89.73 | True | 1 | 56 | 3.052 | -16.45 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_5 | 1 | openmm | True | 2.382 | 88.85 | 88.85 | True | 1 | 73 | 2.905 | -18.61 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_7 | 1 | openmm | True | 9.189 | 165.24 | 165.21 | False | 0 | 53 | 1.772 | 2979.07 |  |  |  | geometric_restraint | no_ss,clash |
| cyclic_diffused_ggc_cyclic_9 | 1 | openmm | True | 2.283 | 89.29 | 89.33 | True | 1 | 24 | 3.003 | -3.89 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_1 | 2 | openmm | True | 2.281 | -89.89 | 89.89 | True | 1 | 70 | 2.667 | -35.6 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_11 | 2 | openmm | True | 2.246 | 90.24 | 90.22 | True | 1 | 40 | 2.773 | -46.86 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_13 | 2 | openmm | True | 2.07 | 90.11 | 90.08 | True | 1 | 93 | 2.725 | -23.42 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_15 | 2 | openmm | True | 2.085 | -89.84 | 89.83 | True | 1 | 42 | 2.805 | -22.62 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_17 | 2 | openmm | True | 2.221 | -89.36 | 89.34 | True | 1 | 58 | 2.804 | -35.12 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_19 | 2 | openmm | True | 2.095 | 89.64 | 89.65 | True | 1 | 41 | 2.47 | -12.4 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_3 | 2 | openmm | True | 2.119 | 89.65 | 89.68 | True | 1 | 59 | 3.012 | -20.47 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_5 | 2 | openmm | True | 2.364 | 89.31 | 89.31 | True | 1 | 82 | 2.751 | -22.98 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_7 | 2 | openmm | True | 2.285 | 89.25 | 89.31 | True | 1 | 32 | 2.487 | 1.25 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_9 | 2 | openmm | True | 2.279 | -89.94 | 89.94 | True | 1 | 33 | 2.988 | -11.83 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_1 | 3 | openmm | True | 2.195 | 90.87 | 90.89 | True | 1 | 76 | 2.772 | -32.81 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_11 | 3 | openmm | True | 2.271 | 89.41 | 89.44 | True | 1 | 42 | 2.772 | -46.67 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_13 | 3 | openmm | True | 2.057 | 90.11 | 90.13 | True | 1 | 107 | 2.767 | -9.77 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_15 | 3 | openmm | True | 2.084 | -89.86 | 89.84 | True | 1 | 39 | 2.796 | -29.69 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_17 | 3 | openmm | True | 2.259 | 89.24 | 89.25 | True | 1 | 71 | 2.78 | -29.39 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_19 | 3 | openmm | True | 2.084 | -89.53 | 89.5 | True | 1 | 52 | 2.471 | -10.48 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_3 | 3 | openmm | True | 2.126 | 89.59 | 89.56 | True | 1 | 63 | 3.119 | -30.66 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_5 | 3 | openmm | True | 2.253 | 89.32 | 89.32 | True | 1 | 69 | 2.899 | -39.53 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_7 | 3 | openmm | True | 2.292 | 89.29 | 89.26 | True | 1 | 52 | 2.476 | 1.62 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_9 | 3 | openmm | True | 2.282 | 89.57 | 89.51 | True | 1 | 33 | 2.772 | -9.73 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_1 | 4 | openmm | True | 2.285 | -90.27 | 90.23 | True | 1 | 72 | 2.671 | -14.03 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_11 | 4 | openmm | True | 2.485 | -91.98 | 92.02 | True | 1 | 43 | 2.774 | -46.51 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_13 | 4 | openmm | True | 2.031 | 90.55 | 90.57 | True | 1 | 98 | 2.659 | -24.38 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_15 | 4 | openmm | True | 2.087 | -89.93 | 89.95 | True | 1 | 51 | 2.789 | -21.19 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_17 | 4 | openmm | True | 2.23 | -89.57 | 89.54 | True | 1 | 49 | 2.832 | -26.81 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_19 | 4 | openmm | True | 2.088 | 89.65 | 89.67 | True | 1 | 41 | 2.472 | -16.76 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_3 | 4 | openmm | True | 2.098 | -90.18 | 90.19 | True | 1 | 48 | 2.8 | -33.33 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_5 | 4 | openmm | True | 2.236 | -89.58 | 89.58 | True | 1 | 81 | 2.924 | -38.61 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_7 | 4 | openmm | True | 2.286 | -89.9 | 89.92 | True | 1 | 38 | 2.512 | -10.01 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_9 | 4 | openmm | True | 2.281 | 89.49 | 89.52 | True | 1 | 34 | 2.976 | 4.41 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_1 | 5 | openmm | True | 2.182 | 90.97 | 90.93 | True | 1 | 100 | 2.57 | -30.29 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_11 | 5 | openmm | True | 2.487 | -91.98 | 92.0 | True | 1 | 47 | 2.772 | -47.64 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_13 | 5 | openmm | True | 2.063 | 89.91 | 89.88 | True | 1 | 86 | 2.804 | -23.37 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_15 | 5 | openmm | True | 2.082 | -89.95 | 89.92 | True | 1 | 48 | 2.79 | -31.97 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_17 | 5 | openmm | True | 2.228 | -89.53 | 89.52 | True | 1 | 63 | 2.838 | -33.47 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_19 | 5 | openmm | True | 2.093 | 89.68 | 89.63 | True | 1 | 40 | 2.473 | -15.56 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_3 | 5 | openmm | True | 2.122 | 89.68 | 89.69 | True | 1 | 60 | 3.272 | -34.99 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_5 | 5 | openmm | True | 2.255 | -90.15 | 90.15 | True | 1 | 57 | 2.918 | -23.75 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_7 | 5 | openmm | True | 2.286 | -89.89 | 89.9 | True | 1 | 46 | 2.508 | 3.43 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_9 | 5 | openmm | True | 2.282 | 89.5 | 89.51 | True | 1 | 31 | 2.955 | -3.3 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_1 | 6 | openmm | True | 2.275 | -89.93 | 89.91 | True | 1 | 68 | 2.608 | -37.35 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_11 | 6 | openmm | True | 2.487 | -91.96 | 91.99 | True | 1 | 43 | 2.774 | -48.92 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_13 | 6 | openmm | True | 2.068 | 90.15 | 90.17 | True | 1 | 103 | 2.643 | -16.2 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_15 | 6 | openmm | True | 2.088 | -89.87 | 89.84 | True | 1 | 40 | 2.808 | -28.78 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_17 | 6 | openmm | True | 2.223 | -89.62 | 89.6 | True | 1 | 60 | 2.817 | -36.09 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_19 | 6 | openmm | True | 2.09 | 89.37 | 89.35 | True | 1 | 40 | 2.474 | -14.51 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_3 | 6 | openmm | True | 2.139 | -89.22 | 89.21 | True | 1 | 57 | 2.686 | -27.7 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_5 | 6 | openmm | True | 2.381 | 88.86 | 88.88 | True | 1 | 67 | 2.891 | -23.04 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_7 | 6 | openmm | True | 2.286 | -89.9 | 89.94 | True | 1 | 34 | 2.512 | -3.34 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_9 | 6 | openmm | True | 2.237 | 90.36 | 90.35 | True | 1 | 30 | 2.77 | -15.91 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_1 | 7 | openmm | True | 2.283 | -89.92 | 89.92 | True | 1 | 67 | 2.678 | -33.17 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_11 | 7 | openmm | True | 2.255 | -90.85 | 90.83 | True | 1 | 73 | 2.873 | -27.74 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_13 | 7 | openmm | True | 2.069 | 90.1 | 90.15 | True | 1 | 94 | 2.686 | -16.44 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_15 | 7 | openmm | True | 2.085 | -89.85 | 89.88 | True | 1 | 47 | 2.8 | -20.95 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_17 | 7 | openmm | True | 2.217 | -89.47 | 89.44 | True | 1 | 53 | 2.825 | -34.8 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_19 | 7 | openmm | True | 2.096 | 89.62 | 89.64 | True | 1 | 46 | 2.471 | -13.8 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_3 | 7 | openmm | True | 2.119 | 89.79 | 89.75 | True | 1 | 94 | 2.747 | -28.38 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_5 | 7 | openmm | True | 2.38 | 89.18 | 89.21 | True | 1 | 82 | 2.858 | -47.67 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_7 | 7 | openmm | True | 2.287 | 89.38 | 89.39 | True | 1 | 32 | 2.497 | -2.75 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_9 | 7 | openmm | True | 2.284 | 89.35 | 89.39 | True | 1 | 35 | 2.778 | -14.64 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_1 | 8 | openmm | True | 2.272 | -89.9 | 89.86 | True | 1 | 85 | 2.648 | -35.25 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_11 | 8 | openmm | True | 2.241 | 90.36 | 90.31 | True | 1 | 67 | 2.534 | -16.14 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_13 | 8 | openmm | True | 2.074 | -89.52 | 89.53 | True | 1 | 95 | 2.798 | -26.7 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_15 | 8 | openmm | True | 2.085 | -89.93 | 89.92 | True | 1 | 46 | 2.794 | -25.81 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_17 | 8 | openmm | True | 2.23 | -89.47 | 89.54 | True | 1 | 44 | 2.759 | -27.12 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_19 | 8 | openmm | True | 2.076 | 89.5 | 89.55 | True | 1 | 47 | 2.471 | -22.54 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_3 | 8 | openmm | True | 2.12 | 89.73 | 89.72 | True | 1 | 80 | 2.75 | -6.05 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_5 | 8 | openmm | True | 2.382 | 88.85 | 88.84 | True | 1 | 69 | 2.904 | -23.14 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_7 | 8 | openmm | True | 2.288 | 89.21 | 89.2 | True | 1 | 35 | 2.488 | 4.55 |  |  |  | geometric_restraint | ok |
| cyclic_diffused_ggc_cyclic_9 | 8 | openmm | True | 2.276 | -89.89 | 89.86 | True | 1 | 29 | 2.972 | -12.75 |  |  |  | geometric_restraint | ok |
