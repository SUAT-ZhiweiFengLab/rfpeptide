# CHANGELOG

本文件记录 release 包的版本演进。所有数字口径见 `README.md`「必须随数字引用的三条口径」。

## v0.1.0 — 2026-12-02

首个可发布骨架版本。覆盖「骨架 + 脚本参数化 + 顶层文档 + environment/ + plans/ + examples/structures/」；`results/` 文件填充与 `run_all.sh` / `verify_release.py` 完整化留待后续子任务。

### 完成项

- **Phase 1/2**
  - 环境构建脚本（`02_create_env.sh`：py3.9 / torch 2.3.1 cuda120 / dgl 2.3.0）。
  - 权重获取脚本（`03_fetch_weights.sh`：RFdiffusion Complex/Base）。
  - 基线运行脚本（`04_run_baseline.sh`）。
  - 模板扩散脚本（`07_run_template_baseline.sh`：cyclic / linear 两条产线）。
  - ProteinMPNN 序列设计（`06_run_proteinmpnn.sh`、`08_run_proteinmpnn_fixed.sh`）。
  - 产出骨架 20/20、序列 160/160；`disulfide_plausible` 8/20。
- **Phase 3（OpenMM amber14-GBN2）**
  - 全原子重建（`14_sidechain_reconstruction_openmm.py`：侧链重建 + SG–SG 谐波约束 + 5000 步最小化）。
  - 全原子流水线驱动（`13_run_fullatom_pipeline.sh`：g3/subset/full/verify 分档 + `--shards` 分片）。
  - 几何校验器（`12_verify_fullatom_outputs.py`）。
  - 环境闸门（`15_setup_openmm.sh`，装进 `rfpeptides_pyrosetta`）。
- **本轮重跑结果**
  - cyclic：160 行，**159 ok + 1 no_disulfide**，成键率 **0.9938**；`sg_sg_post` 2.006 / 2.126 / 2.487 Å。
  - linear：160 行，**160 ok，0/160 成键**；`sg_sg_post` 17.532 / 26.130 / 36.013 Å。
  - G4 几何：Sγ–Sγ 2.005–2.338 Å（中位 2.088），二面角 87.36–90.57°。
- **文档产出**
  - 顶层：`README.md`、`QUICKSTART.md`、`TROUBLESHOOTING.md`、`CHANGELOG.md`、`CITATION.cff`、`LICENSE`、`THIRD_PARTY_NOTICES.md`、`.gitignore`。
  - `docs/`：`PHASE3_SUMMARY.md`、`ISSUES.md`、`RUNBOOK.md`、`ENVIRONMENT.md`、`manifest.json`。
  - `examples/structures/README.md`（6 个代表 PDB 说明）。
- **脚本参数化**
  - 9 个含硬编码的 `.sh` 脚本注入 `ROOT` / `CONDA_BASE` / `CONDA_ENV` / `CONDA_ENV_FA` 参数化头与路径替换；`scripts/` 内绝对家目录路径泄漏清零。
  - `RUNBOOK.md` / `ENVIRONMENT.md` 路径参数化为 `<REPO_ROOT>` / `$CONDA_BASE`。
  - `docs/manifest.json` 的路径为事实记录，保留不改（README 已说明）。

### 已知缺陷修复

- **A**：PDB 按 nm 落盘导致几何判据失真（ISSUES §21）—— 已修复。
- **B**：OpenMM 将 CYX 写成 HETATM 导致校验器丢残基（ISSUES §22）—— 已修复。
- **C**：PDBFixer `addMissingAtoms` 两个随机源导致不可复现（ISSUES §33-C）—— 已修复（`--fix-seed 20241127 --fix-platform Reference`，spread 0.0346 → 0.000000）。

### 预留 / 未执行

- **Rosetta 后端**：`11_sidechain_reconstruction.py` 与 `13 --backend rosetta/both` 已预留，因学术 license 凭据未执行；两套力场数字不可比、不可合并（ISSUES §30）。
- `results/` 结果文件填充、`run_all.sh` 完整串联、`verify_release.py` 自检脚本 —— 后续子任务。

## Distribution

This directory is released as `rfpeptides-release-v0.1.0.tar.gz`.
Integrity is verified externally:

- `rfpeptides-release-v0.1.0.tar.gz.sha256` — checksum of the distributed archive
- `CHECKSUMS.txt` — per-file checksums inside this tree
- `MANIFEST_OF_FILES.txt` — byte size + sha256 + path for every controlled file

Verify the unpacked tree with:

```bash
python3 verify_release.py
```

The archive is reproducible: identical contents produce an identical
checksum when packed with

```bash
tar --sort=name --owner=0 --group=0 --numeric-owner \
    --mtime='2026-12-02 00:00:00' -czf <name>.tar.gz rfpeptides-release/
```
