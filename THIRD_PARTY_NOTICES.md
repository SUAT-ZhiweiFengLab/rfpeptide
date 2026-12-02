# THIRD_PARTY_NOTICES

本发布包仅包含本项目自有的脚本、文档与少量代表结构产物。以下上游组件的**源码与权重均未随包分发**，归属与分发条款以各自官方为准。

---

## 1. RFdiffusion

- **用途**：Phase 1/2 大环肽骨架扩散生成。
- **许可证**：BSD-3-Clause
- **Copyright**：Copyright (c) 2023 University of Washington / Institute for Protein Design
- **仓库**：<https://github.com/RosettaCommons/RFdiffusion>
- **锁定 commit**：`3ecb01f2423e90ed524a70a1bcf02a2a249a64ac`
- **注意**：**本包未包含其源码与权重**；权重需自行下载（见 `scripts/03_fetch_weights.sh` 与 `weights/CHECKSUMS.txt`），其分发条款以官方仓库为准。

---

## 2. ProteinMPNN

- **用途**：Phase 2 固定骨架序列设计。
- **许可证**：MIT
- **Copyright**：Copyright (c) 2022 Justas Dauparas
- **仓库**：<https://github.com/dauparas/ProteinMPNN>
- **锁定 commit**：`8907e6671bfbfc92303b5f79c4b5e6ce47cdef57`
- **注意**：**本包未包含其权重**，需自行获取，条款以官方为准。

---

## 3. 靶点结构 7zkr（GABARAP）

- **用途**：Phase 1/2 设计的靶点结构输入。
- **来源**：RCSB PDB 条目 **7ZKR**（GABARAP）。
- **使用条款**：使用须遵守 RCSB PDB / wwPDB 的数据使用政策；请核对条目页面的具体许可与引用要求：<https://www.rcsb.org/structure/7ZKR>。
- **注意**：本包不额外分发该结构文件的原始条目，仅在设计产物中以其为输入。

---

## 4. OpenMM / PDBFixer

- **用途**：Phase 3 全原子侧链重建、最小化与物理验证。
- **许可证**：MIT（OpenMM）/ MIT（PDBFixer）
- **来源**：<https://github.com/openmm/openmm>、<https://github.com/openmm/pdbfixer>
- **注意**：本包不包含其源码；通过 conda/pip 安装（见 `scripts/15_setup_openmm.sh` 与 `environment/environment.yml`）。

---

## 5. PyRosetta（预留，未执行）

- **用途**：Phase 3 的 Rosetta 后端（`scripts/11_sidechain_reconstruction.py`）已预留但**未执行**。
- **许可证**：需学术/商业 license。
- **来源**：<https://www.pyrosetta.org/>
- **注意**：本包不含 PyRosetta，使用时须自行获取合规 license。

---

如对上述归属有任何疑问，请以各上游官方仓库/条目页面的最新条款为准。
