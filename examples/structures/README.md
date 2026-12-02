# 代表结构说明（examples/structures/）

本目录收录 **6 个代表 PDB**，覆盖三个阶段的输入/输出形态，便于访客无需 GPU、无需下载权重即可直观理解流水线产物。文件名与源项目保持一致。

> 说明：这些文件是各自阶段产物的**原样副本**，坐标未经改动。所有数字来自 `docs/PHASE3_SUMMARY.md` 与 `outputs/phase3_candidates_typical.csv`。

---

## 1. `diffused_ggc_cyclic_0.pdb` — Phase 2 环肽骨架（poly-Gly）

- **阶段**：Phase 2（RFdiffusion 模板扩散，环肽/cyclic 模式）
- **内容**：一条 GGC 模板大环肽的**主链骨架**，序列为多聚甘氨酸（poly-Gly），二硫键尚未建立。
- **看什么**：环化拓扑是否正确闭合、GGC 模板是否就位、主链几何是否合理；**不应**期望侧链或二硫键。
- **对应**：Phase2 cyclic 20/20 骨架之 0 号。

## 2. `diffused_ggc_linear_0.pdb` — Phase 2 线性骨架（poly-Gly，对照）

- **阶段**：Phase 2（RFdiffusion 模板扩散，线性/linear 模式）
- **内容**：与 #1 同源设计的**线性**版本主链骨架，poly-Gly，作为环形设计的无环对照。
- **看什么**：线性拓扑差异；无二硫键闭合时的构象基线。

## 3. `fullatom_openmm_cyclic_diffused_ggc_cyclic_0_s1.pdb` — Phase 3 全原子（成键成功）

- **阶段**：Phase 3（OpenMM amber14-GBN2 侧链重建 + 谐波 SG–SG 约束 + 5000 步最小化）
- **内容**：cyclic_0 的 sample 1 全原子模型，**二硫键成键成功**（`status=ok`）。
- **看什么**：Sγ–Sγ 距离（本例 post ≈ 2.0 Å 量级）、Cβ–Sγ–Sγ–Cβ 二面角是否接近 90°、CYX 是否已作为成键半胱氨酸出现（注意 OpenMM 可能写成 HETATM，见 TROUBLESHOOTING #5）。
- **对应**：Phase3 cyclic 160 行中 159 条 `ok` 代表。

## 4. `fullatom_openmm_cyclic_diffused_ggc_cyclic_8_s3.pdb` — A_best 候选

- **阶段**：Phase 3（同上）
- **内容**：`outputs/phase3_candidates_typical.csv` 中 `category=A_best` 首条（`cyclic_diffused_ggc_cyclic_8`，sample=3）。该条 `sg_sg_post = 2.047 Å`、`cb_sg_sg_cb_post_abs = 89.85°`、`iface_contacts = 80`。
- **看什么**：这是**几何与相对筛选**综合排序最靠前的一类代表；注意 `A_best` 仅表示在已定义指标下的相对排序，**不代表真实结合亲和力**（见 README「能做什么/不能做什么」）。

## 5. `fullatom_openmm_cyclic_diffused_ggc_cyclic_7_s1.pdb` — 失败案例（D_rejected）

- **阶段**：Phase 3
- **内容**：`cyclic_diffused_ggc_cyclic_7` 的 sample 1，**唯一一条** `status=no_disulfide` 的异常行（Phase3 cyclic 160 行中仅此 1 条）。记录值：Sγ 起点与 post 均为 `9.189 Å`（最小化零步即被拒，起点撞受体），`E_complex ≈ 1.03×10⁶ kJ/mol`。
- **看什么**：用于说明**失败模式**——起点构象本身与受体冲突、SG–SG 约束无法收敛时的表现。正是这条使 cyclic 成键率为 159/160 = 0.9938，而非 160/160。

## 6. `fullatom_openmm_linear_diffused_ggc_linear_0_s1.pdb` — 线性全原子对照（无二硫键）

- **阶段**：Phase 3（线性对照批次）
- **内容**：linear 模式 sample 1 的全原子模型。线性设计**不含**二硫键闭合位点。
- **看什么**：Sγ–Sγ 距离显著拉大（linear 批次全体 17.532–36.013 Å，中位 26.130 Å），与 cyclic 的 ~2 Å 形成鲜明对照——linear 批次 **0/160 成键**，这是预期的阴性对照，证明成键判据不是「无差别通过」。

---

## 快速查看建议

- 用 PyMOL/ChimeraX 打开 `fullatom_*` 文件，选中 CYS 的 `SG` 原子量 Sγ–Sγ 距离。
- `diffused_*` 文件为骨架阶段产物，只有主链，无侧链细节。
- 全部数字口径与限制见仓库根目录 [`README.md`](../../README.md) 与 [`docs/PHASE3_SUMMARY.md`](../../docs/PHASE3_SUMMARY.md)。
