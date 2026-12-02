# RFpeptides 环境配置与 GABARAP 基线复现计划

## 1. 目标与验收标准

**目标**：在 A100/H100 + CUDA 12.x + conda 的 Linux 服务器上，从零配置 RFdiffusion + RFpeptides 环境，下载预训练权重，跑通官方 `design_macrocyclic_binder.sh`，产出 GABARAP 结合环肽骨架的 `.pdb` 与 `.trb`。

**验收标准**：

| 编号 | 验收项 | 判定方式 |
|---|---|---|
| A1 | conda 环境可激活且 GPU 可见 | `torch.cuda.is_available() == True`，打印设备名与显存 |
| A2 | 推理入口可调用 | `run_inference.py --help` 或 hydra `--help` 正常退出码 0 |
| A3 | 权重完整 | 权重文件存在 + `md5sum` 记录一致 |
| A4 | 基线跑通 | 至少 N 个 design 生成 `.pdb` + `.trb`，无 NaN/空文件 |
| A5 | 生物学合理性 | 环肽链长符合脚本设定，环状闭合，与 GABARAP 存在界面接触，无严重原子冲突 |
| A6 | 可复现 | `environment.yml`、`pip freeze`、commit SHA、命令、日志、随机种子全部落盘 |

**范围界定**：本轮只验证**骨架生成**。ProteinMPNN 序列设计与 AlphaFold2 结构验证作为可选后续阶段，不纳入本轮验收。

## 2. 服务器环境假设

| 项 | 值 |
|---|---|
| GPU | A100 或 H100，驱动 CUDA 12.x |
| 环境管理 | conda，不使用 docker |
| 网络 | 可直连 GitHub / Zenodo / files.ipd.uw.edu |
| 代码现状 | 尚未克隆 RFdiffusion / RFpeptides |
| 工作根目录 | `/home/jilinan/rfpeptides-baseline` |

## 3. 目录结构

```
rfpeptides-baseline/
├── repos/
│   ├── RFdiffusion/
│   ├── RFpeptides/
│   └── ProteinMPNN/              # 可选阶段用
├── weights/
│   ├── rfpeptides/
│   └── rfdiffusion/
├── env/
│   ├── environment.yml           # conda env export --no-builds
│   ├── pip-freeze.txt
│   └── system-info.txt
├── runs/
│   └── gabarap_baseline_YYYYmmdd/
│       ├── outputs/              # .pdb / .trb
│       ├── logs/
│       ├── command.txt
│       └── manifest.json         # 种子、参数、软件版本、校验和
├── scripts/
│   ├── 00_env_check.sh
│   ├── 01_fetch_repos.sh
│   ├── 02_create_env.sh
│   ├── 03_fetch_weights.sh
│   ├── 08_run_baseline.sh
│   └── verify_outputs.py
└── docs/
    ├── ENVIRONMENT.md
    ├── RUNBOOK.md
    └── ISSUES.md                 # 问题与解决方案记录
```

## 4. 阶段流程

```mermaid
flowchart TD
    P0[Phase 0 环境体检] --> P1[Phase 1 代码获取与版本锁定]
    P1 --> P2[Phase 2 conda 环境构建]
    P2 --> P3[Phase 3 权重下载与校验]
    P3 --> P4[Phase 4 冒烟测试 单design]
    P4 --> P5[Phase 5 基线正式运行 GABARAP]
    P5 --> P6[Phase 6 输出验证与归档]
    P6 --> P7[Phase 7 文档与交接]
    P4 -. 失败 .-> F[ISSUES.md 记录并回退]
    F --> P2
```

## 5. Phase 0：环境体检

采集以下信息，写入 `env/system-info.txt`：

```bash
nvidia-smi                          # 驱动版本、GPU 型号、显存、CUDA Version
nvcc --version 2>/dev/null || true
conda --version; conda info --envs
python3 --version; gcc --version | head -1
df -h /home/jilinan                 # 预留 >= 100 GB
free -g; nproc
git --version; wget --version | head -1
```

关键判断：
- `nvidia-smi` 右上角 `CUDA Version` 是**驱动支持上限**，不是 toolkit 版本；torch wheel 的 cu121 只需驱动满足即可。
- 若 `/home` 与 `/` 分离，仓库与权重放 `/home/jilinan`，conda env 默认在 `~/.conda`，确认其所在分区空间。
- 只允许 `conda` / `pip` 在新建的独立 env 内安装，禁止污染 base 或已有项目的 env。

## 6. Phase 1：代码获取与版本锁定

```bash
git clone https://github.com/RosettaCommons/RFdiffusion.git repos/RFdiffusion
```

**必须先做的核实动作**（RFpeptides 代码位置以官方声明为准，不要凭记忆硬编码）：
1. 读 `RFdiffusion/README.md`，确认 RFpeptides 分支/独立仓库/示例脚本 `design_macrocyclic_binder.sh` 的实际路径；
2. 读论文 Rettie et al., *Nat Chem Biol* 2025, DOI `10.1038/s41589-025-01929-w` 的 Data Availability / Code Availability 段落；
3. 确认权重托管地址（`files.ipd.uw.edu` 或 Zenodo 记录 DOI）。

落盘：

```bash
git -C repos/RFdiffusion rev-parse HEAD > env/repos-sha.txt
# 若为分支：git -C repos/RFpeptides rev-parse HEAD >> env/repos-sha.txt
```

若 RFpeptides 为 RFdiffusion 的 fork 或需覆盖式补丁，**在独立 clone 中操作**，不要就地改动主干，便于后续 diff 与升级。

## 7. Phase 2：conda 环境构建

**原则**：以仓库自带的 `env/SE3nv.yml` 为基线，再按 CUDA 12.x 做最小改动。不要从零手搓依赖。

```bash
conda env create -f repos/RFdiffusion/env/SE3nv.yml -n rfpeptides
conda activate rfpeptides
pip install -e repos/RFdiffusion/env/SE3Transformer
pip install -e repos/RFdiffusion --no-deps
```

已知兼容性约束（按症状逐个核对，不盲目升级）：

| 组件 | 建议 | 原因 |
|---|---|---|
| Python | 3.9 | 仓库原始环境 |
| PyTorch | 与仓库 yml 一致优先；若需 CUDA 12，用 cu121 wheel 并同步 dgl | 版本错配会导致 dgl/SparseTensor 编译失败 |
| numpy | `<2`（如 1.26.x） | numpy 2 破坏大量旧依赖 ABI |
| e3nn | 0.3.3 附近 | 新版 API 变更会导致 SE3Transformer 导入失败 |
| dgl | 与 torch/CUDA 匹配的 wheel 或 conda `dglteam` 频道 | 最容易失败的依赖，单独验证 |
| hydra-core / omegaconf | 精确 pin，不要 `>=` | 配置组合行为在 1.3.x 之后有变 |
| dssp | 3.x（conda `salilab::dssp`），保证 `mkdssp` 或 `dssp` 在 PATH | dssp 4 输出格式变更，旧解析代码会崩 |
| torch >= 2.6 | 避免；或统一 `torch.load(..., weights_only=False)` | 默认 `weights_only=True` 会使权重加载报错 |

依赖自检脚本（写入 `scripts/02_create_env.sh` 尾部）：

```bash
python - <<'PY'
import torch, numpy, dgl, e3nn, hydra
print("torch", torch.__version__, "cuda", torch.version.cuda, torch.cuda.is_available())
print("device", torch.cuda.get_device_name(0))
print("numpy", numpy.__version__); print("dgl", dgl.__version__); print("e3nn", e3nn.__version__)
PY
```

## 8. Phase 3：权重下载与校验

- 优先使用官方 `scripts/download_weights.sh`，用 `wget -c` 保证断点续传。
- RFpeptides 的**宏环肽专用权重**与 RFdiffusion 基础权重（`Base_ckpt`、`Complex_base_ckpt` 等）可能分属不同包，逐一明确归属并记录用途。
- 每个权重落盘后计算 `md5sum` 或 `sha256sum`，写入 `weights/CHECKSUMS.txt`，并在 `manifest.json` 中记录来源 URL 与获取时间。
- 校验手段：文件大小 > 0、`torch.load` 能成功读出 `state_dict` 且 key 数量符合预期（只读 CPU，`map_location='cpu'`）。

## 9. Phase 4：冒烟测试

先把 design 数量压到 1，确认端到端可跑，再放量。

```bash
CUDA_VISIBLE_DEVICES=0 python repos/RFdiffusion/scripts/run_inference.py \
    inference.input_pdb=<GABARAP pdb> \
    'contigmap.contigs=[...]' \
    inference.num_designs=1 \
    inference.output_prefix=runs/smoke/smoke
```

注意：
- 冒烟测试前先读 `design_macrocyclic_binder.sh` 的**真实参数**（热点残基、contig 串、环肽长度、cyclic 相关开关），不要凭猜测填写。
- 单独测一次 `CUDA_VISIBLE_DEVICES` 与 `--device` 参数是否被正确识别。
- 冒烟产物单独放 `runs/smoke/`，避免与基线混淆。

## 10. Phase 5：基线正式运行

```bash
bash repos/RFpeptides/<path>/design_macrocyclic_binder.sh 2>&1 | tee runs/gabarap_baseline/logs/run.log
```

跑之前固定并记录：
- `CUDA_VISIBLE_DEVICES`、`num_designs`、随机种子、`diffuser.T`、环肽长度范围、目标 PDB 来源与哈希；
- 脚本若硬编码输出目录，改为通过环境变量或本地副本覆盖，**保留原始脚本以备比对**；
- 命令全文写入 `runs/gabarap_baseline/command.txt`，`nvidia-smi` 与 `conda list` 快照同目录留档。

## 11. Phase 6：输出验证

编写 `scripts/verify_outputs.py`，对每个 `.pdb` 输出结构化指标，汇总为 `verification.csv` + `verification.md`：

| 指标 | 方法 | 通过阈值（参考） |
|---|---|---|
| 链组成 | 解析 chain ID 与残基数 | 受体链完整，肽链长度在设定区间内 |
| 骨架连续性 | 相邻 Cα 距离 | 全部 < 4.0 Å |
| 环状闭合 | 首尾 Cα 距离 | < 6 Å（环肽判据，按实现微调） |
| 界面接触 | 两链重原子 < 8 Å 原子对 | 接触对 > 0 且接触残基分布合理 |
| 原子冲突 | 两链重原子最小距离 | > 2.0 Å |
| 结构健康度 | 坐标有限值、键长异常、回旋半径 | 无 NaN/Inf，无极端值 |
| 元数据一致性 | `.trb` 中记录的关键参数 | 与 `command.txt` 一致 |

另外检查 `.trb` 可被 `torch.load` 读出且包含输入配置与输出路径字段。

## 12. Phase 7：文档交付

`docs/ENVIRONMENT.md`：硬件、驱动、CUDA、conda 环境导出、逐项版本表、权重清单与校验和、commit SHA。
`docs/RUNBOOK.md`：从零到出结果的完整命令序列，含每步预期输出与耗时无关的判据。
`docs/ISSUES.md`：每条问题使用固定模板 —— 症状 / 触发步骤 / 根因 / 解决方案 / 是否影响复现 / 参考链接。

## 13. 风险清单与预案

| 风险 | 概率 | 预案 |
|---|---|---|
| dgl 安装/导入失败 | 高 | 按 torch+CUDA 组合换 wheel 源；退回到仓库原始 yml 的 CUDA 版本，用 conda 自带 cudatoolkit 隔离 |
| numpy 2 引发 ABI 报错 | 中高 | 先降 `numpy<2`，再重装依赖 |
| `torch.load` weights_only 报错 | 中 | 降 torch 或对加载处显式传参，改动处留 patch 文件 |
| dssp 版本不兼容 | 中 | 装 pinned 3.x，`which dssp` 校验；必要时配置显式路径 |
| 权重下载中断/403 | 中 | `wget -c` 重试、换 Zenodo 镜像记录、校验和比对 |
| 显存不足 OOM | 中低 | 减少 design 数、缩短肽长、减小 `diffuser.T`、降低 batch |
| 仓库未提供宏环肽示例脚本 | 中 | 依据 README 与论文补充配置，先跑通非环状 binder 做对照 |
| PyRosetta 许可证限制 | 低中 | 优先使用不依赖 pyrosetta 的推理路径；必须时走学术 license 流程 |
| 输出被脚本硬编码路径覆盖 | 中 | 复制脚本到 `scripts/` 修改后运行，保留原始版本 |
| 长时间运行中断 | 中 | `nohup`/`tmux` + 分段 `num_designs`，产物增量落盘 |

## 14. 交付物清单

1. `scripts/` 下可重放的全部脚本；
2. `env/environment.yml`、`env/pip-freeze.txt`、`env/system-info.txt`、`env/repos-sha.txt`；
3. `weights/CHECKSUMS.txt`；
4. `runs/gabarap_baseline_*/outputs/` 下的 `.pdb` 与 `.trb`；
5. `runs/gabarap_baseline_*/verification.csv` 与 `verification.md`；
6. `docs/ENVIRONMENT.md`、`docs/RUNBOOK.md`、`docs/ISSUES.md`。
