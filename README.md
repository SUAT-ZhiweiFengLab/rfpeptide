# RFpeptides Release — GABARAP 靶向 GGC+N+C 模板大环肽设计与全原子二硫键验证流水线

> **一句话定位**：RFdiffusion → ProteinMPNN → OpenMM：GABARAP 靶向 GGC+N+C 模板大环肽设计与全原子二硫键验证流水线。

本仓库是一个**可复现的发布包（release bundle）**，封装了从骨架扩散生成、序列设计到全原子侧链重建与二硫键几何验证的完整三段式流程，以及验证所需的关键结果、脚本、文档与代表结构。目标是让 GitHub 访客、审稿人与同事能在**不接触私有环境**的前提下理解、审阅并（在具备 GPU 时）复现本工作。

---

## ⚠️ 技术栈澄清（请先读这一段）

本流水线是**三段串联**，三者角色不可混淆：

| 段 | 工具 | 作用 | 是否参与「生成」 |
|---|---|---|---|
| ① 骨架生成 | **RFdiffusion**（**非** PepDiffusion） | 扩散生成大环肽主链骨架（GGC+N+C 模板） | **是**（扩散生成） |
| ② 序列设计 | **ProteinMPNN** | 在固定骨架上设计氨基酸序列 | 否（序列 inverse folding） |
| ③ 全原子验证 | **OpenMM**（amber14-GBN2） | 侧链重建 + SG–SG 谐波约束 + 能量最小化 + 几何校验 | 否（**下游物理验证**） |

**关键澄清**：
- 骨架由 **RFdiffusion** 生成，**不是** PepDiffusion；本包不含 PepDiffusion。
- **OpenMM 是下游物理验证环节，不参与扩散生成**。它把 ProteinMPNN 给出的序列落到全原子模型上，并用谐波约束 + 最小化检查二硫键是否**物理可行**。
- 三者是**串联的三段**：RFdiffusion 出骨架 → ProteinMPNN 填序列 → OpenMM 做全原子验证。

---

## 三阶段流程

```mermaid
flowchart LR
    A["① RFdiffusion\n模板扩散<br/>输入: 7zkr (GABARAP) + GGC 模板<br/>输出: poly-Gly 大环肽骨架"]
    B["② ProteinMPNN\n序列设计<br/>输入: 骨架 PDB<br/>输出: 设计序列 (FASTA)"]
    C["③ OpenMM (amber14-GBN2)\n全原子重建 + 验证<br/>输入: 骨架 + 序列<br/>输出: 全原子 PDB + 几何/能量校验"]
    A --> B --> C
```

| 阶段 | 输入 | 工具 | 输出 |
|---|---|---|---|
| Phase 1/2 | 靶点 `7zkr`（GABARAP）、GGC+N+C 模板 | RFdiffusion | cyclic / linear 主链骨架（PDB） |
| Phase 2 | 骨架 PDB | ProteinMPNN | 设计序列（FASTA） |
| Phase 3 | 骨架 + 序列 | OpenMM | 全原子 PDB、`reconstruction_log.csv`、`verification_fullatom_*.{csv,json,md}` |

---

## 关键结果（仅列已核实数值）

> 下表**只使用已核实数字**，不得外推。所有口径与限制见每节脚注及 `docs/PHASE3_SUMMARY.md`。

### Phase 2 — 骨架与序列产出

| 指标 | cyclic | 说明 |
|---|---|---|
| 骨架数 | **20 / 20** | RFdiffusion 全部成功 |
| 序列数 | **160 / 160** | 每骨架 8 条 ProteinMPNN 设计（20×8） |
| `disulfide_plausible` | **8 / 20** 骨架 | 骨架阶段即满足二硫键可行性的骨架比例 |

### Phase 3 — 全原子二硫键验证（OpenMM amber14-GBN2）

| 批次 | 行数 | `ok` | `no_disulfide` | 成键率 | `sg_sg_post` min / 中位 / max (Å) |
|---|---|---|---|---|---|
| **cyclic** | 160 | 159 | 1 | **0.9938** | **2.006 / 2.126 / 2.487** |
| **linear（对照）** | 160 | 160 | 0 | **0 / 160**（0%） | **17.532 / 26.130 / 36.013** |

- linear 为阴性对照，分离度 **12.25×**（即 linear 的 Sγ–Sγ 距离约为 cyclic 的十余倍），证明成键判据不是无差别通过。
- cyclic 唯一失败行即 `cyclic_diffused_ggc_cyclic_7` s1（起点撞受体，最小化零步后被拒），见 `examples/structures/` 第 5 条。

### G4 几何（成键成功样本）

- Sγ–Sγ 距离：**2.005 – 2.338 Å**（中位 **2.088**）
- Cβ–Sγ–Sγ–Cβ 二面角：**87.36° – 90.57°**

---

## 能做什么 / 不能做什么

| ✅ 能做什么 | ❌ 不能做什么 |
|---|---|
| **相对筛选**：在已定义指标（如 Sγ–Sγ、二面角、成键判定）下对候选做相对排序与筛选 | **绝对结合自由能**：`dE_interaction` 是**单构象单点能差**，**不是** ΔG_bind，不能作为亲和力绝对值 |
| **二硫键可行性判定**：判断给定骨架+序列在物理上能否形成二硫键（成键/不成键） | **跨方法定量合并**：OpenMM（amber14/GB-Neck2）与 Rosetta（ref2015/cart_bonded）数字**不可比、不可合并**（ISSUES §30） |
| 提供可复现的几何与能量**记录**，供审阅与再分析 | 用 `iface_contacts` 当打分排序（与 `dE_interaction` 仅 r = −0.08，见下条） |

---

## 必须随数字引用的三条口径（不可省略）

引用本仓库任何数字时，**必须同时引用**以下三条限制，否则会误读：

1. **99.4% 成键率并非骨架天然几何**：在全部 160 行中，`sg_sg_pre` 都落在 **3.278 – 14.326 Å**（均 **> 2.5 Å**）。即 99.4% 的成键率是由 **SG–SG 谐波约束 + 5000 步最小化**产生的；骨架自身并不天然具备成键几何（`dih_pre` 仅 **66 / 160** 落在 60–120°）。
2. **`iface_contacts` 不是打分**：其与 `dE_interaction` 的相关系数仅 **r = −0.08**，二者近乎无关，**不可用于排序**。
3. **两套力场不可比**：OpenMM 与 Rosetta 的数字不可比、不可合并统计（ISSUES §30）。

---

## 快速开始

- **只想看结果**（无需 GPU）：直接打开 `results/` 与 `examples/structures/`。
- **完整复现**（需要 GPU）：见 [`QUICKSTART.md`](QUICKSTART.md)。
- 踩坑与常见错误：见 [`TROUBLESHOOTING.md`](TROUBLESHOOTING.md)。

---

## 目录结构

```
rfpeptides-release/
├── README.md                  # 本文件
├── QUICKSTART.md              # 两条上手路径（只看结果 / 完整复现）
├── TROUBLESHOOTING.md         # 8 条最影响上手的问题
├── CHANGELOG.md               # 版本记录
├── CITATION.cff               # 引用信息
├── LICENSE                    # MIT
├── THIRD_PARTY_NOTICES.md     # 上游归属
├── .gitignore
├── run_all.sh                 # 端到端驱动（占位骨架，后续补全）
├── scripts/                   # 15 个流程脚本 + fullatom_common.py（路径已参数化）
├── docs/                      # 5 份详细文档（RUNBOOK / ENVIRONMENT / ISSUES / PHASE3_SUMMARY / manifest）
├── environment/               # 环境快照（environment.yml / pip-freeze / openmm-info / system-info）
├── plans/                     # 4 份设计计划
├── results/                   # 结果文件（本段仅建目录，填充在后续子任务）
└── examples/structures/       # 6 个代表 PDB + 说明
```

> **关于 `docs/manifest.json`**：其中的 `root`、`prefix` 等字段是**事实记录**（记录本工作当时的实际路径与 conda 环境前缀），**保留不改**，以维持可追溯性；它不代表 release 包运行时的路径。

---

## 数据可用性

- **权重不随包分发**：RFdiffusion / ProteinMPNN 的预训练权重体积大（合计约 480 MB），且**再分发授权不明确**，故本包**不包含**权重。
- **自取方式**：运行 [`scripts/03_fetch_weights.sh`](scripts/03_fetch_weights.sh)，并按 `weights/CHECKSUMS.txt` 校验完整性。
- **上游 commit 锁定**：
  - RFdiffusion：`3ecb01f2423e90ed524a70a1bcf02a2a249a64ac`
  - ProteinMPNN：`8907e6671bfbfc92303b5f79c4b5e6ce47cdef57`
- 靶点结构 `7zkr`（GABARAP）来自 PDB，使用条款见 [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md)。

---

## License

- 本项目代码与文档：**MIT**（见 [`LICENSE`](LICENSE)）。
- 上游工具（RFdiffusion / ProteinMPNN / 7zkr）的归属与条款：见 [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md)。

---

## 引用

引用本工作请使用 [`CITATION.cff`](CITATION.cff)。其中同时列出了两个上游方法学文献：

- Watson et al., *Nature* 2023（RFdiffusion）
- Dauparas et al., *Science* 2022（ProteinMPNN）
