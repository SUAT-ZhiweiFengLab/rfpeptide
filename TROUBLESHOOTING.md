# TROUBLESHOOTING — 最影响上手的 8 条

从 [`docs/ISSUES.md`](docs/ISSUES.md) 提炼。每条按「症状 → 原因 → 处理」组织，并标注 ISSUES 章节号。

---

## 1. `clCreateContext (-6)`（CL_OUT_OF_HOST_MEMORY）—— 必须分片

- **症状**：OpenMM/OpenCL 长批次跑到第 ~49 个 job 抛 `openmm.OpenMMException: Error initializing context: clCreateContext (-6)`。
- **原因**：CL 的 `-6` = `CL_OUT_OF_HOST_MEMORY`，属驱动侧上下文**累积**（与内存/句柄耗尽无关），单个 Python 进程内反复创建 Context 必触发。
- **处理**：改用**进程级分片**——`--shards 16`（或更大），每个分片处理 `batch[i::N]` 后独立退出以释放驱动侧上下文。full 档 320 个 job **必须**开分片。（ISSUES §32）

## 2. PDBFixer `addMissingAtoms` 两个随机源 —— 必须固定 seed + platform

- **症状**：同一输入、同一 seed，多次运行 Sγ–Sγ 起点仍不一致，几何/能量数字不可复现。
- **原因**：`addMissingAtoms` 内部有两个随机源（原子顺序 + 平台相关），默认不固定。
- **处理**：加 `--fix-seed 20241127 --fix-platform Reference`。实测 spread 从 **0.0346 → 0.000000**（3 次重复的 Sγ–Sγ 起点完全一致）。（ISSUES §33-C）

## 3. CUDA PTX 222 —— OpenMM 静默回落 Reference

- **症状**：误以为在用 CUDA，实际极慢；日志里出现 `CUDA_ERROR_UNSUPPORTED_PTX_VERSION (222)`。
- **原因**：conda-forge 的 `openmm` 内置 PTX 版本高于本机驱动上限，CUDA 平台加载失败，**不显式指定平台时静默回落**到 Reference。
- **处理**：显式指定 `--platform OpenCL`（本机实测 CUDA ✗ / OpenCL ✓ / CPU ✓ / Reference ✓），或对可复现性要求高的场景显式 `Reference`。（ISSUES §27）

## 4. PDB 按 nm 落盘 —— 所有几何判据失真

- **症状**：Sγ–Sγ 显示成 0.2 而不是 2.0；所有距离/角度判据整体差 10×。
- **原因**：写 PDB 时坐标按 **nm** 落盘（未换算成 Å，且未带 unit），造成**静默数据损坏**。
- **处理**：统一按 **Å** 写盘；重跑校验器前先检查坐标量纲是否合理（键长 ~1.5 Å 量级）。（ISSUES §21）

## 5. OpenMM 把 CYX 写成 `HETATM` —— 校验器静默丢残基

- **症状**：只读 `ATOM` 记录的校验器报某个 CYS/CYX 残基「消失」，成键判据因此错误。
- **原因**：`PDBFile.writeFile` 对**不在内部标准残基表**里的残基名一律写 `HETATM`；CYX 常被写成 HETATM。
- **处理**：校验器必须**同时读 `ATOM` 与 `HETATM`**，或在写盘后对 CYX 做 HETATM→ATOM 归一。（ISSUES §22）

## 6. `amber14` 无孤立 CYX 模板，只有 `CCYX`

- **症状**：给单个 CYX 建系统报缺模板 / 无法匹配残基。
- **原因**：amber14 残基模板库里 CYX 只以 **cystine（`CCYX`，双硫桥二联体）** 形式存在，没有孤立 CYX 模板。
- **处理**：按 `CCYX` 二联体建模（把一对成键 CYS 作为整体处理），不要试图单独实例化 CYX。（ISSUES §26）

## 7. 两套力场不可比 —— 不可合并

- **症状**：把 OpenMM 的 `dE_interaction` 与 Rosetta 的能量放在一起比较/统计，得出错误结论。
- **原因**：amber14/GB-Neck2 与 ref2015/cart_bonded 的**零点、单位、能量项定义全都不同**。
- **处理**：两套后端产物**分目录隔离**（`fullatom_openmm_*` vs `fullatom_rosetta_*`），**绝不**跨力场合并统计或直接比较数值。（ISSUES §30）

## 8. 硬编码路径 / conda 环境名不匹配

- **症状**：换机后脚本找不到 `repos/`、权重、或 python；或环境名不是 `rfpeptides` 导致激活失败。
- **原因**：原项目含大量绝对路径与固定环境名。
- **处理**：本 release 已参数化。用环境变量覆盖即可，**无需改脚本**：
  ```bash
  export ROOT=/path/to/rfpeptides-release     # 仓库根
  export CONDA_BASE=${HOME}/miniforge3        # conda 根
  export CONDA_ENV=rfpeptides                 # 主环境
  export CONDA_ENV_FA=rfpeptides_pyrosetta    # 全原子后端环境
  ```
  运行前可 `grep -rn "/home/<用户名>" scripts/` 确认无路径泄漏（本 release 已清零）。
