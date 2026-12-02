# 全原子校验报告 — linear

生成时间(UTC): 2026-12-02T13:10:41Z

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
| n_geometry_ok | 160 |
| n_disulfide_bonded | 0 |
| disulfide_bonded_rate | 0.0 |
| n_seq_match | 160 |
| sg_sg_dist | {'n': 160, 'min': 17.532, 'median': 26.13, 'max': 36.012} |
| iface_contacts | {'n': 160, 'min': 12.0, 'median': 51.0, 'max': 141.0} |
| dG_separated | {'n': 0} |
| dE_interaction_kcal | {'n': 160, 'min': -56.73, 'median': -30.91, 'max': 627.11} |

## Cα 代理 vs Sγ 实测 交叉表

| | Sγ 成键 | Sγ 未成键 |
|---|---|---|
| **Cα 代理判为可行** | 0 | 0 |
| **Cα 代理判为不可行** | 0 | 160 |

- 一致: 160；**假阳性**（代理可行 / 实测不可行）: 0；**假阴性**（代理不可行 / 实测可行）: 0
- 代理整体一致率: 100.0%（n=160）

> 假阳性显著 ⇒ Phase 2 的 Cα≤6.5 Å 阈值偏松；假阴性显著 ⇒ 阈值偏紧。此表是 Phase 2 结论可靠性的直接检验。

## 逐条结果

| tag | sample | scoring_backend | seq_match | sg_sg_dist | cb_sg_sg_cb | cb_sg_sg_cb_post_abs | disulfide_bonded | n_ion_pairs | iface_contacts | min_iface_dist | dE_interaction_kcal | dG_separated | dSASA | hbonds_int | disulfide_topology | status_geo |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| linear_diffused_ggc_linear_0 | 1 | openmm | True | 26.295 | -146.63 | 146.62 | False | 0 | 55 | 2.596 | -19.52 |  |  |  | none | ok |
| linear_diffused_ggc_linear_10 | 1 | openmm | True | 29.51 | 97.36 | 97.35 | False | 0 | 48 | 2.668 | -35.94 |  |  |  | none | ok |
| linear_diffused_ggc_linear_12 | 1 | openmm | True | 17.832 | -51.89 | 51.88 | False | 0 | 15 | 3.216 | -11.49 |  |  |  | none | ok |
| linear_diffused_ggc_linear_14 | 1 | openmm | True | 22.264 | -41.43 | 41.43 | False | 0 | 79 | 2.735 | -37.45 |  |  |  | none | ok |
| linear_diffused_ggc_linear_16 | 1 | openmm | True | 23.955 | -110.87 | 110.87 | False | 0 | 49 | 2.932 | -27.61 |  |  |  | none | ok |
| linear_diffused_ggc_linear_18 | 1 | openmm | True | 33.251 | 158.55 | 158.53 | False | 0 | 55 | 2.731 | -32.37 |  |  |  | none | ok |
| linear_diffused_ggc_linear_2 | 1 | openmm | True | 25.308 | -44.76 | 44.73 | False | 0 | 88 | 2.985 | -44.66 |  |  |  | none | ok |
| linear_diffused_ggc_linear_4 | 1 | openmm | True | 24.202 | 11.85 | 11.84 | False | 0 | 14 | 2.707 | -19.0 |  |  |  | none | ok |
| linear_diffused_ggc_linear_6 | 1 | openmm | True | 28.186 | -160.12 | 160.1 | False | 0 | 65 | 2.731 | -30.57 |  |  |  | none | ok |
| linear_diffused_ggc_linear_8 | 1 | openmm | True | 25.436 | 15.06 | 15.04 | False | 0 | 52 | 2.757 | -35.64 |  |  |  | none | ok |
| linear_diffused_ggc_linear_0 | 2 | openmm | True | 27.228 | 132.92 | 132.9 | False | 0 | 68 | 2.615 | -17.22 |  |  |  | none | ok |
| linear_diffused_ggc_linear_10 | 2 | openmm | True | 27.192 | -171.33 | 171.28 | False | 0 | 39 | 2.843 | -29.97 |  |  |  | none | ok |
| linear_diffused_ggc_linear_12 | 2 | openmm | True | 17.655 | -47.14 | 47.11 | False | 0 | 13 | 3.194 | -5.64 |  |  |  | none | ok |
| linear_diffused_ggc_linear_14 | 2 | openmm | True | 26.686 | 66.06 | 66.02 | False | 0 | 85 | 2.611 | -46.09 |  |  |  | none | ok |
| linear_diffused_ggc_linear_16 | 2 | openmm | True | 24.475 | -48.43 | 48.42 | False | 0 | 52 | 2.749 | -36.73 |  |  |  | none | ok |
| linear_diffused_ggc_linear_18 | 2 | openmm | True | 32.298 | 75.98 | 75.98 | False | 0 | 61 | 3.0 | -31.75 |  |  |  | none | ok |
| linear_diffused_ggc_linear_2 | 2 | openmm | True | 21.83 | -161.01 | 161.02 | False | 0 | 98 | 2.825 | -19.45 |  |  |  | none | ok |
| linear_diffused_ggc_linear_4 | 2 | openmm | True | 24.32 | 9.83 | 9.81 | False | 0 | 32 | 2.574 | -37.22 |  |  |  | none | ok |
| linear_diffused_ggc_linear_6 | 2 | openmm | True | 24.587 | -60.98 | 60.99 | False | 0 | 32 | 2.84 | -32.08 |  |  |  | none | ok |
| linear_diffused_ggc_linear_8 | 2 | openmm | True | 26.602 | -89.77 | 89.77 | False | 0 | 63 | 2.814 | -41.7 |  |  |  | none | ok |
| linear_diffused_ggc_linear_0 | 3 | openmm | True | 24.857 | 145.72 | 145.73 | False | 0 | 85 | 2.553 | 17.52 |  |  |  | none | ok |
| linear_diffused_ggc_linear_10 | 3 | openmm | True | 27.667 | -65.56 | 65.58 | False | 0 | 53 | 2.724 | -31.85 |  |  |  | none | ok |
| linear_diffused_ggc_linear_12 | 3 | openmm | True | 21.501 | -53.61 | 53.62 | False | 0 | 19 | 3.17 | -4.06 |  |  |  | none | ok |
| linear_diffused_ggc_linear_14 | 3 | openmm | True | 24.836 | -34.85 | 34.81 | False | 0 | 106 | 2.694 | -14.89 |  |  |  | none | ok |
| linear_diffused_ggc_linear_16 | 3 | openmm | True | 23.794 | 51.49 | 51.5 | False | 0 | 75 | 2.885 | -34.75 |  |  |  | none | ok |
| linear_diffused_ggc_linear_18 | 3 | openmm | True | 33.438 | 163.69 | 163.68 | False | 0 | 55 | 2.772 | -38.55 |  |  |  | none | ok |
| linear_diffused_ggc_linear_2 | 3 | openmm | True | 25.031 | 115.1 | 115.09 | False | 0 | 84 | 2.855 | -47.54 |  |  |  | none | ok |
| linear_diffused_ggc_linear_4 | 3 | openmm | True | 24.181 | 12.46 | 12.45 | False | 0 | 13 | 2.707 | -18.87 |  |  |  | none | ok |
| linear_diffused_ggc_linear_6 | 3 | openmm | True | 26.066 | 23.6 | 23.57 | False | 0 | 28 | 2.724 | -24.33 |  |  |  | none | ok |
| linear_diffused_ggc_linear_8 | 3 | openmm | True | 25.501 | 36.77 | 36.77 | False | 0 | 47 | 2.809 | -30.02 |  |  |  | none | ok |
| linear_diffused_ggc_linear_0 | 4 | openmm | True | 26.292 | -126.64 | 126.63 | False | 0 | 79 | 2.665 | -29.4 |  |  |  | none | ok |
| linear_diffused_ggc_linear_10 | 4 | openmm | True | 28.383 | 103.33 | 103.3 | False | 0 | 51 | 2.828 | -30.68 |  |  |  | none | ok |
| linear_diffused_ggc_linear_12 | 4 | openmm | True | 21.539 | -50.79 | 50.73 | False | 0 | 18 | 3.211 | -7.38 |  |  |  | none | ok |
| linear_diffused_ggc_linear_14 | 4 | openmm | True | 27.603 | 49.16 | 49.14 | False | 0 | 80 | 2.63 | -56.54 |  |  |  | none | ok |
| linear_diffused_ggc_linear_16 | 4 | openmm | True | 22.543 | -100.27 | 100.26 | False | 0 | 50 | 2.804 | -39.59 |  |  |  | none | ok |
| linear_diffused_ggc_linear_18 | 4 | openmm | True | 33.222 | 164.27 | 164.29 | False | 0 | 51 | 2.769 | -40.11 |  |  |  | none | ok |
| linear_diffused_ggc_linear_2 | 4 | openmm | True | 25.259 | -47.91 | 47.89 | False | 0 | 97 | 2.764 | -46.63 |  |  |  | none | ok |
| linear_diffused_ggc_linear_4 | 4 | openmm | True | 25.053 | 27.95 | 27.91 | False | 0 | 20 | 2.571 | -27.72 |  |  |  | none | ok |
| linear_diffused_ggc_linear_6 | 4 | openmm | True | 25.536 | -66.63 | 66.64 | False | 0 | 50 | 2.791 | -30.29 |  |  |  | none | ok |
| linear_diffused_ggc_linear_8 | 4 | openmm | True | 25.167 | 42.35 | 42.3 | False | 0 | 72 | 2.763 | -36.76 |  |  |  | none | ok |
| linear_diffused_ggc_linear_0 | 5 | openmm | True | 26.931 | 87.02 | 87.04 | False | 0 | 47 | 2.613 | -25.98 |  |  |  | none | ok |
| linear_diffused_ggc_linear_10 | 5 | openmm | True | 29.405 | -75.88 | 75.92 | False | 0 | 51 | 2.734 | -28.37 |  |  |  | none | ok |
| linear_diffused_ggc_linear_12 | 5 | openmm | True | 17.684 | -58.15 | 58.14 | False | 0 | 15 | 3.15 | -12.87 |  |  |  | none | ok |
| linear_diffused_ggc_linear_14 | 5 | openmm | True | 22.294 | -47.77 | 47.78 | False | 0 | 78 | 2.738 | -40.99 |  |  |  | none | ok |
| linear_diffused_ggc_linear_16 | 5 | openmm | True | 21.137 | -160.1 | 160.08 | False | 0 | 46 | 2.799 | -35.02 |  |  |  | none | ok |
| linear_diffused_ggc_linear_18 | 5 | openmm | True | 33.408 | 158.53 | 158.54 | False | 0 | 57 | 2.769 | -36.86 |  |  |  | none | ok |
| linear_diffused_ggc_linear_2 | 5 | openmm | True | 24.559 | 157.81 | 157.79 | False | 0 | 93 | 2.791 | -35.2 |  |  |  | none | ok |
| linear_diffused_ggc_linear_4 | 5 | openmm | True | 24.194 | 11.88 | 11.86 | False | 0 | 15 | 2.709 | -17.9 |  |  |  | none | ok |
| linear_diffused_ggc_linear_6 | 5 | openmm | True | 26.61 | -163.93 | 163.96 | False | 0 | 30 | 2.862 | -35.63 |  |  |  | none | ok |
| linear_diffused_ggc_linear_8 | 5 | openmm | True | 25.293 | 30.43 | 30.39 | False | 0 | 55 | 2.784 | -28.46 |  |  |  | none | ok |
| linear_diffused_ggc_linear_0 | 6 | openmm | True | 25.052 | 17.86 | 17.86 | False | 0 | 66 | 2.63 | 3.23 |  |  |  | none | ok |
| linear_diffused_ggc_linear_10 | 6 | openmm | True | 26.308 | 175.31 | 175.33 | False | 0 | 30 | 2.804 | -30.56 |  |  |  | none | ok |
| linear_diffused_ggc_linear_12 | 6 | openmm | True | 17.532 | -61.69 | 61.64 | False | 0 | 12 | 3.216 | -6.8 |  |  |  | none | ok |
| linear_diffused_ggc_linear_14 | 6 | openmm | True | 27.105 | -93.25 | 93.25 | False | 0 | 86 | 2.626 | -56.73 |  |  |  | none | ok |
| linear_diffused_ggc_linear_16 | 6 | openmm | True | 23.053 | 24.74 | 24.71 | False | 0 | 53 | 2.76 | -41.83 |  |  |  | none | ok |
| linear_diffused_ggc_linear_18 | 6 | openmm | True | 33.213 | 160.83 | 160.78 | False | 0 | 60 | 2.776 | -34.59 |  |  |  | none | ok |
| linear_diffused_ggc_linear_2 | 6 | openmm | True | 19.041 | 145.22 | 145.23 | False | 0 | 81 | 2.752 | -34.4 |  |  |  | none | ok |
| linear_diffused_ggc_linear_4 | 6 | openmm | True | 24.189 | 12.45 | 12.42 | False | 0 | 25 | 2.668 | -28.31 |  |  |  | none | ok |
| linear_diffused_ggc_linear_6 | 6 | openmm | True | 25.395 | -63.03 | 63.0 | False | 0 | 32 | 2.726 | -31.44 |  |  |  | none | ok |
| linear_diffused_ggc_linear_8 | 6 | openmm | True | 25.3 | -95.75 | 95.76 | False | 0 | 52 | 2.767 | -36.01 |  |  |  | none | ok |
| linear_diffused_ggc_linear_0 | 7 | openmm | True | 25.447 | -73.56 | 73.54 | False | 0 | 103 | 2.281 | 476.43 |  |  |  | none | ok |
| linear_diffused_ggc_linear_10 | 7 | openmm | True | 29.37 | -144.76 | 144.77 | False | 0 | 43 | 2.912 | -27.09 |  |  |  | none | ok |
| linear_diffused_ggc_linear_12 | 7 | openmm | True | 20.292 | -65.79 | 65.75 | False | 0 | 16 | 3.207 | -11.23 |  |  |  | none | ok |
| linear_diffused_ggc_linear_14 | 7 | openmm | True | 26.14 | 10.62 | 10.62 | False | 0 | 67 | 2.719 | -35.58 |  |  |  | none | ok |
| linear_diffused_ggc_linear_16 | 7 | openmm | True | 24.556 | -43.29 | 43.29 | False | 0 | 77 | 2.756 | -37.58 |  |  |  | none | ok |
| linear_diffused_ggc_linear_18 | 7 | openmm | True | 34.693 | 105.27 | 105.25 | False | 0 | 52 | 2.738 | -39.97 |  |  |  | none | ok |
| linear_diffused_ggc_linear_2 | 7 | openmm | True | 24.058 | 154.76 | 154.72 | False | 0 | 84 | 2.672 | -43.72 |  |  |  | none | ok |
| linear_diffused_ggc_linear_4 | 7 | openmm | True | 25.016 | 26.12 | 26.09 | False | 0 | 23 | 2.568 | -29.21 |  |  |  | none | ok |
| linear_diffused_ggc_linear_6 | 7 | openmm | True | 27.892 | 178.6 | 178.57 | False | 0 | 33 | 2.796 | -35.02 |  |  |  | none | ok |
| linear_diffused_ggc_linear_8 | 7 | openmm | True | 25.2 | 49.72 | 49.76 | False | 0 | 51 | 2.775 | -29.06 |  |  |  | none | ok |
| linear_diffused_ggc_linear_0 | 8 | openmm | True | 28.944 | 155.02 | 155.0 | False | 0 | 36 | 2.758 | -17.57 |  |  |  | none | ok |
| linear_diffused_ggc_linear_10 | 8 | openmm | True | 29.566 | -85.93 | 85.93 | False | 0 | 46 | 2.78 | -34.91 |  |  |  | none | ok |
| linear_diffused_ggc_linear_12 | 8 | openmm | True | 21.506 | -51.79 | 51.77 | False | 0 | 15 | 3.165 | -6.24 |  |  |  | none | ok |
| linear_diffused_ggc_linear_14 | 8 | openmm | True | 26.614 | 62.52 | 62.51 | False | 0 | 89 | 2.633 | -41.86 |  |  |  | none | ok |
| linear_diffused_ggc_linear_16 | 8 | openmm | True | 24.625 | -45.86 | 45.83 | False | 0 | 50 | 2.838 | -51.11 |  |  |  | none | ok |
| linear_diffused_ggc_linear_18 | 8 | openmm | True | 33.138 | 158.79 | 158.82 | False | 0 | 55 | 2.697 | -46.25 |  |  |  | none | ok |
| linear_diffused_ggc_linear_2 | 8 | openmm | True | 25.077 | 116.49 | 116.48 | False | 0 | 87 | 2.798 | -45.43 |  |  |  | none | ok |
| linear_diffused_ggc_linear_4 | 8 | openmm | True | 24.183 | 12.05 | 12.05 | False | 0 | 26 | 2.706 | -27.93 |  |  |  | none | ok |
| linear_diffused_ggc_linear_6 | 8 | openmm | True | 27.004 | -148.63 | 148.62 | False | 0 | 47 | 2.853 | -27.24 |  |  |  | none | ok |
| linear_diffused_ggc_linear_8 | 8 | openmm | True | 21.899 | -19.88 | 19.9 | False | 0 | 56 | 3.219 | -24.87 |  |  |  | none | ok |
| linear_diffused_ggc_linear_1 | 1 | openmm | True | 23.996 | -29.66 | 29.65 | False | 0 | 43 | 2.857 | -9.82 |  |  |  | none | ok |
| linear_diffused_ggc_linear_11 | 1 | openmm | True | 27.179 | -93.92 | 93.93 | False | 0 | 102 | 2.602 | 4.59 |  |  |  | none | ok |
| linear_diffused_ggc_linear_13 | 1 | openmm | True | 26.373 | -96.27 | 96.25 | False | 0 | 49 | 2.663 | -29.91 |  |  |  | none | ok |
| linear_diffused_ggc_linear_15 | 1 | openmm | True | 29.671 | -164.73 | 164.74 | False | 0 | 31 | 2.82 | -22.49 |  |  |  | none | ok |
| linear_diffused_ggc_linear_17 | 1 | openmm | True | 31.839 | -130.35 | 130.34 | False | 0 | 60 | 2.771 | -20.62 |  |  |  | none | ok |
| linear_diffused_ggc_linear_19 | 1 | openmm | True | 28.108 | 145.93 | 145.93 | False | 0 | 52 | 2.64 | -45.02 |  |  |  | none | ok |
| linear_diffused_ggc_linear_3 | 1 | openmm | True | 23.587 | 133.14 | 133.16 | False | 0 | 87 | 2.707 | -44.01 |  |  |  | none | ok |
| linear_diffused_ggc_linear_5 | 1 | openmm | True | 21.471 | -141.95 | 141.95 | False | 0 | 56 | 2.619 | -30.38 |  |  |  | none | ok |
| linear_diffused_ggc_linear_7 | 1 | openmm | True | 25.974 | -2.53 | 2.52 | False | 0 | 37 | 2.629 | -36.18 |  |  |  | none | ok |
| linear_diffused_ggc_linear_9 | 1 | openmm | True | 35.897 | 60.2 | 60.19 | False | 0 | 54 | 2.642 | -42.3 |  |  |  | none | ok |
| linear_diffused_ggc_linear_1 | 2 | openmm | True | 25.59 | -113.49 | 113.5 | False | 0 | 75 | 2.657 | -19.75 |  |  |  | none | ok |
| linear_diffused_ggc_linear_11 | 2 | openmm | True | 26.395 | 119.51 | 119.51 | False | 0 | 114 | 2.707 | -38.57 |  |  |  | none | ok |
| linear_diffused_ggc_linear_13 | 2 | openmm | True | 26.421 | -98.1 | 98.08 | False | 0 | 43 | 2.667 | -30.08 |  |  |  | none | ok |
| linear_diffused_ggc_linear_15 | 2 | openmm | True | 29.417 | -169.63 | 169.69 | False | 0 | 28 | 2.882 | -20.09 |  |  |  | none | ok |
| linear_diffused_ggc_linear_17 | 2 | openmm | True | 31.833 | -72.65 | 72.68 | False | 0 | 66 | 2.765 | -30.44 |  |  |  | none | ok |
| linear_diffused_ggc_linear_19 | 2 | openmm | True | 28.082 | 143.62 | 143.59 | False | 0 | 50 | 2.631 | -39.56 |  |  |  | none | ok |
| linear_diffused_ggc_linear_3 | 2 | openmm | True | 23.662 | 132.01 | 131.98 | False | 0 | 89 | 2.694 | -40.12 |  |  |  | none | ok |
| linear_diffused_ggc_linear_5 | 2 | openmm | True | 21.46 | -142.5 | 142.47 | False | 0 | 51 | 2.755 | -25.17 |  |  |  | none | ok |
| linear_diffused_ggc_linear_7 | 2 | openmm | True | 26.29 | 125.08 | 125.01 | False | 0 | 33 | 2.625 | -28.61 |  |  |  | none | ok |
| linear_diffused_ggc_linear_9 | 2 | openmm | True | 35.255 | 55.86 | 55.9 | False | 0 | 49 | 2.786 | -44.36 |  |  |  | none | ok |
| linear_diffused_ggc_linear_1 | 3 | openmm | True | 27.379 | 175.56 | 175.53 | False | 0 | 72 | 2.645 | -19.74 |  |  |  | none | ok |
| linear_diffused_ggc_linear_11 | 3 | openmm | True | 25.081 | -69.54 | 69.66 | False | 0 | 70 | 3.011 | -49.98 |  |  |  | none | ok |
| linear_diffused_ggc_linear_13 | 3 | openmm | True | 26.404 | -99.28 | 99.28 | False | 0 | 45 | 2.648 | -33.37 |  |  |  | none | ok |
| linear_diffused_ggc_linear_15 | 3 | openmm | True | 29.509 | -169.12 | 169.11 | False | 0 | 30 | 2.882 | -19.66 |  |  |  | none | ok |
| linear_diffused_ggc_linear_17 | 3 | openmm | True | 32.79 | -28.46 | 28.44 | False | 0 | 63 | 2.688 | -22.2 |  |  |  | none | ok |
| linear_diffused_ggc_linear_19 | 3 | openmm | True | 28.143 | 134.11 | 134.11 | False | 0 | 50 | 2.62 | -34.81 |  |  |  | none | ok |
| linear_diffused_ggc_linear_3 | 3 | openmm | True | 23.523 | 125.67 | 125.67 | False | 0 | 87 | 2.725 | -40.66 |  |  |  | none | ok |
| linear_diffused_ggc_linear_5 | 3 | openmm | True | 21.282 | -135.67 | 135.65 | False | 0 | 51 | 2.585 | -29.97 |  |  |  | none | ok |
| linear_diffused_ggc_linear_7 | 3 | openmm | True | 26.032 | -4.95 | 5.0 | False | 0 | 36 | 2.621 | -33.46 |  |  |  | none | ok |
| linear_diffused_ggc_linear_9 | 3 | openmm | True | 36.012 | 57.22 | 57.21 | False | 0 | 52 | 2.88 | -27.16 |  |  |  | none | ok |
| linear_diffused_ggc_linear_1 | 4 | openmm | True | 28.503 | 164.32 | 164.29 | False | 0 | 52 | 2.705 | -20.74 |  |  |  | none | ok |
| linear_diffused_ggc_linear_11 | 4 | openmm | True | 24.919 | -103.82 | 103.71 | False | 0 | 57 | 2.86 | -40.8 |  |  |  | none | ok |
| linear_diffused_ggc_linear_13 | 4 | openmm | True | 26.42 | -99.31 | 99.3 | False | 0 | 42 | 2.661 | -30.0 |  |  |  | none | ok |
| linear_diffused_ggc_linear_15 | 4 | openmm | True | 29.746 | -166.59 | 166.6 | False | 0 | 28 | 2.831 | -20.42 |  |  |  | none | ok |
| linear_diffused_ggc_linear_17 | 4 | openmm | True | 31.275 | 161.96 | 161.93 | False | 0 | 65 | 2.757 | -18.27 |  |  |  | none | ok |
| linear_diffused_ggc_linear_19 | 4 | openmm | True | 28.086 | 141.64 | 141.64 | False | 0 | 48 | 2.637 | -33.15 |  |  |  | none | ok |
| linear_diffused_ggc_linear_3 | 4 | openmm | True | 22.505 | -168.42 | 168.41 | False | 0 | 72 | 2.725 | -36.6 |  |  |  | none | ok |
| linear_diffused_ggc_linear_5 | 4 | openmm | True | 21.452 | -141.45 | 141.45 | False | 0 | 54 | 2.583 | -30.25 |  |  |  | none | ok |
| linear_diffused_ggc_linear_7 | 4 | openmm | True | 26.121 | 129.91 | 129.9 | False | 0 | 22 | 3.28 | -19.77 |  |  |  | none | ok |
| linear_diffused_ggc_linear_9 | 4 | openmm | True | 32.025 | -143.44 | 143.43 | False | 0 | 52 | 2.632 | -45.27 |  |  |  | none | ok |
| linear_diffused_ggc_linear_1 | 5 | openmm | True | 26.753 | -165.24 | 165.29 | False | 0 | 85 | 2.632 | -15.41 |  |  |  | none | ok |
| linear_diffused_ggc_linear_11 | 5 | openmm | True | 26.295 | 142.83 | 142.82 | False | 0 | 104 | 2.661 | -31.98 |  |  |  | none | ok |
| linear_diffused_ggc_linear_13 | 5 | openmm | True | 26.357 | -98.44 | 98.43 | False | 0 | 40 | 2.68 | -31.68 |  |  |  | none | ok |
| linear_diffused_ggc_linear_15 | 5 | openmm | True | 29.691 | -164.64 | 164.61 | False | 0 | 31 | 2.819 | -23.77 |  |  |  | none | ok |
| linear_diffused_ggc_linear_17 | 5 | openmm | True | 30.928 | -157.74 | 157.76 | False | 0 | 58 | 2.729 | -38.85 |  |  |  | none | ok |
| linear_diffused_ggc_linear_19 | 5 | openmm | True | 28.137 | 127.51 | 127.5 | False | 0 | 48 | 2.625 | -33.61 |  |  |  | none | ok |
| linear_diffused_ggc_linear_3 | 5 | openmm | True | 23.54 | 133.49 | 133.49 | False | 0 | 81 | 2.701 | -50.49 |  |  |  | none | ok |
| linear_diffused_ggc_linear_5 | 5 | openmm | True | 21.443 | -141.48 | 141.49 | False | 0 | 61 | 2.594 | -29.55 |  |  |  | none | ok |
| linear_diffused_ggc_linear_7 | 5 | openmm | True | 26.353 | 132.51 | 132.49 | False | 0 | 36 | 2.624 | -34.97 |  |  |  | none | ok |
| linear_diffused_ggc_linear_9 | 5 | openmm | True | 34.156 | 129.04 | 129.05 | False | 0 | 42 | 2.661 | -42.22 |  |  |  | none | ok |
| linear_diffused_ggc_linear_1 | 6 | openmm | True | 25.561 | -112.29 | 112.33 | False | 0 | 61 | 2.775 | -31.32 |  |  |  | none | ok |
| linear_diffused_ggc_linear_11 | 6 | openmm | True | 24.939 | -103.68 | 103.72 | False | 0 | 63 | 2.87 | -43.21 |  |  |  | none | ok |
| linear_diffused_ggc_linear_13 | 6 | openmm | True | 26.439 | -98.12 | 98.15 | False | 0 | 41 | 2.66 | -32.27 |  |  |  | none | ok |
| linear_diffused_ggc_linear_15 | 6 | openmm | True | 29.769 | -166.36 | 166.36 | False | 0 | 28 | 2.83 | -19.26 |  |  |  | none | ok |
| linear_diffused_ggc_linear_17 | 6 | openmm | True | 31.317 | 161.97 | 162.03 | False | 0 | 41 | 2.712 | -3.08 |  |  |  | none | ok |
| linear_diffused_ggc_linear_19 | 6 | openmm | True | 28.137 | 139.02 | 138.99 | False | 0 | 56 | 2.615 | -34.37 |  |  |  | none | ok |
| linear_diffused_ggc_linear_3 | 6 | openmm | True | 23.643 | 132.64 | 132.62 | False | 0 | 81 | 2.696 | -43.79 |  |  |  | none | ok |
| linear_diffused_ggc_linear_5 | 6 | openmm | True | 21.443 | -141.29 | 141.29 | False | 0 | 51 | 2.594 | -28.88 |  |  |  | none | ok |
| linear_diffused_ggc_linear_7 | 6 | openmm | True | 26.116 | -1.54 | 1.54 | False | 0 | 33 | 2.619 | -29.35 |  |  |  | none | ok |
| linear_diffused_ggc_linear_9 | 6 | openmm | True | 34.535 | 118.07 | 118.07 | False | 0 | 33 | 2.633 | -38.69 |  |  |  | none | ok |
| linear_diffused_ggc_linear_1 | 7 | openmm | True | 24.986 | -3.64 | 3.6 | False | 0 | 52 | 2.78 | -17.85 |  |  |  | none | ok |
| linear_diffused_ggc_linear_11 | 7 | openmm | True | 26.906 | -160.93 | 160.81 | False | 0 | 141 | 2.23 | 627.11 |  |  |  | none | ok |
| linear_diffused_ggc_linear_13 | 7 | openmm | True | 26.361 | -97.31 | 97.31 | False | 0 | 41 | 2.68 | -27.43 |  |  |  | none | ok |
| linear_diffused_ggc_linear_15 | 7 | openmm | True | 29.754 | -164.78 | 164.78 | False | 0 | 25 | 2.827 | -19.76 |  |  |  | none | ok |
| linear_diffused_ggc_linear_17 | 7 | openmm | True | 31.084 | 155.31 | 155.32 | False | 0 | 51 | 2.889 | -12.01 |  |  |  | none | ok |
| linear_diffused_ggc_linear_19 | 7 | openmm | True | 27.997 | 145.16 | 145.14 | False | 0 | 48 | 2.633 | -39.74 |  |  |  | none | ok |
| linear_diffused_ggc_linear_3 | 7 | openmm | True | 23.743 | 129.4 | 129.42 | False | 0 | 84 | 2.686 | -37.5 |  |  |  | none | ok |
| linear_diffused_ggc_linear_5 | 7 | openmm | True | 21.467 | -142.29 | 142.29 | False | 0 | 57 | 2.599 | -31.39 |  |  |  | none | ok |
| linear_diffused_ggc_linear_7 | 7 | openmm | True | 26.023 | -3.69 | 3.68 | False | 0 | 35 | 2.626 | -28.76 |  |  |  | none | ok |
| linear_diffused_ggc_linear_9 | 7 | openmm | True | 32.122 | 91.19 | 91.21 | False | 0 | 40 | 2.743 | -46.74 |  |  |  | none | ok |
| linear_diffused_ggc_linear_1 | 8 | openmm | True | 25.017 | -25.38 | 25.45 | False | 0 | 49 | 2.777 | -19.96 |  |  |  | none | ok |
| linear_diffused_ggc_linear_11 | 8 | openmm | True | 25.078 | -109.63 | 109.54 | False | 0 | 67 | 2.819 | -28.89 |  |  |  | none | ok |
| linear_diffused_ggc_linear_13 | 8 | openmm | True | 26.433 | -97.09 | 97.1 | False | 0 | 43 | 2.657 | -31.15 |  |  |  | none | ok |
| linear_diffused_ggc_linear_15 | 8 | openmm | True | 29.667 | -166.21 | 166.2 | False | 0 | 27 | 2.814 | -22.47 |  |  |  | none | ok |
| linear_diffused_ggc_linear_17 | 8 | openmm | True | 30.381 | -12.85 | 12.84 | False | 0 | 39 | 2.824 | -18.07 |  |  |  | none | ok |
| linear_diffused_ggc_linear_19 | 8 | openmm | True | 28.023 | 147.04 | 147.02 | False | 0 | 46 | 2.634 | -35.71 |  |  |  | none | ok |
| linear_diffused_ggc_linear_3 | 8 | openmm | True | 23.599 | 129.65 | 129.68 | False | 0 | 77 | 2.714 | -39.6 |  |  |  | none | ok |
| linear_diffused_ggc_linear_5 | 8 | openmm | True | 21.45 | -141.08 | 141.06 | False | 0 | 60 | 2.591 | -31.56 |  |  |  | none | ok |
| linear_diffused_ggc_linear_7 | 8 | openmm | True | 21.211 | -1.86 | 1.87 | False | 0 | 32 | 2.779 | -24.59 |  |  |  | none | ok |
| linear_diffused_ggc_linear_9 | 8 | openmm | True | 34.143 | 125.74 | 125.78 | False | 0 | 42 | 2.781 | -42.85 |  |  |  | none | ok |
