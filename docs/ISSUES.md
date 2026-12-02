# 问题与解决方案记录（ISSUES）

> 覆盖环境构建、权重下载、推理运行、产物验证、ProteinMPNN 序列设计五个阶段遇到的全部阻塞性问题。
> 每条按「现象 → 根因 → 解法 → 影响范围」记录，便于同类机器复现时直接查阅。

---

## 汇总表

| # | 阶段 | 问题 | 严重度 | 状态 |
|---|---|---|---|---|
| 1 | 环境 | `env/SE3nv.yml` 的 pytorch 1.9 + cu111 不支持 sm_89 | 阻塞 | 已解决 |
| 2 | 环境 | 官方 conda 源不可达 | 阻塞 | 已解决 |
| 3 | 环境 | `data.dgl.ai` 不可达，无法装 dgl cu118/cu121 wheel | 阻塞 | 已解决 |
| 4 | 环境 | dgl 2.3.0 强制 pytorch `>=2.3.1,<2.3.2` | 约束 | 已接受 |
| 5 | 环境 | `import dgl` 报 `No module named 'torchdata.datapipes'` | 阻塞 | 已解决 |
| 6 | 环境 | `ModuleNotFoundError: No module named 'pyrsistent'` | 阻塞 | 已解决 |
| 7 | 环境 | USTC 镜像部分 pip wheel 403 | 阻塞 | 已解决 |
| 8 | 下载 | 单连接 ~8–40 KB/s，ETA 3h+ | 严重 | 已解决 |
| 9 | 下载 | `pkill -f` 匹配到自身 shell，把自己杀掉 | 操作事故 | 已规避 |
| 10 | 下载 | `Base_ckpt.pt` 只下到 18.5 MB（主动放弃） | 遗留 | 已知前提 |
| 11 | 推理 | `can't open file '.../RFdiffusion/../scripts/run_inference.py'` | 阻塞 | 已解决 |
| 12 | 推理 | 输入 PDB 相对路径 `./input_pdbs/...` 找不到 | 阻塞 | 已解决 |
| 13 | 验证 | 脚本误判 `poly_gly_backbone` 失败 | 误报 | 已修复 |
| 14 | 验证 | `.trb` 不是 torch checkpoint，`torch.load` 失败 | 认知错误 | 已纠正 |
| 15 | MPNN | `tied_positions_jsonl` 报 `JSONDecodeError: line 2 column 1` | 阻塞 | 已解决 |
| 16 | 工具 | 编辑时行号记忆错误 / 无改动重复应用 | 操作 | 已规避 |
| 17 | 工具 | `list_files` 报 `Could not find ripgrep binary` | 工具不可用 | 已绕开 |
| 18 | 模板 | 方案 A（`partial_T`）与可变长度 contig 源码级互斥 | 架构约束 | 改用方案 B |
| 19 | 模板 | 骨架无 SG 原子，二硫键只能以 CA3-CAL 作代理 | 方法学限制 | 已知限制 |
| 20 | 校验 | linear 对照沿用环闭合判据导致 0/20 全红 | 判据设计缺陷 | 已修复 |
| 21 | 全原子 | PDB 按 nm 落盘（未带 unit），几何判据全盘失真 | 静默数据损坏 | 已修复 |
| 22 | 全原子 | OpenMM 把 CYX 写成 `HETATM`，校验器只读 `ATOM` 导致残基丢失 | 静默数据损坏 | 已修复 |
| 23 | 校验 | 含氢判接触，普通 N–H···O 氢键被判成穿插 | 判据缺陷（假阳性） | 已修复 |
| 24 | 全原子 | `new_pos` 去单位后 `float()`/能量调用报 `TypeError` | 单位制混用 | 已修复 |
| 25 | 全原子 | 手加 SG–SG 共价键与 amber14 自动 1-2 例外冲突 | 力场约束 | 已解决 |
| 26 | 全原子 | `amber14` 无孤立 CYX 模板，`createSystem` 报缺 S 原子 | 力场约束 | 已按 cystine 处理 |
| 27 | 全原子 | CUDA 平台加载失败（PTX 222），默认平台静默回落 Reference | 环境 | 已显式指定 OpenCL |
| 28 | 全原子 | `dE_interaction` 被误当结合自由能 | 指标口径 | 已加限定说明 |
| 29 | 全原子 | 模板移植的侧链不是 rotamer 采样结果 | 方法学限制 | 已知限制 |
| 30 | 全原子 | 两套力场（amber14/GB-Neck2 与 ref2015/cart_bonded）数字不可比 | 方法学限制 | 已分目录隔离 |
| 31 | 全原子 | `reconstruction_log.csv` 追加写，(tag,sample) 重复行污染统计 | 统计口径 | 已去重 + `--fresh` |
| 32 | 全原子 | 单进程长批次在 ~49 个 job 处必炸 `clCreateContext (-6)` | 阻塞 | 已解决（进程级分片） |
| 33 | 全原子 | 二面角力常数过弱 + `extra_ss` 误判 + Sγ 起点非确定性（三个叠加缺陷） | 严重（假阴性） | 已修复 |

---

## 1. 仓库自带 `env/SE3nv.yml` 无法在 Ada 显卡上使用

**现象**：按官方 `env/SE3nv.yml` 安装得到 `pytorch 1.9 + cudatoolkit 11.1`，推理时会报
`no kernel image is available for execution on the device`（或直接无法解析安装）。

**根因**：

- 本机 GPU 为 **RTX 5880 Ada（compute capability 8.9 / sm_89）**，而 cu111 预编译 kernel 最高只到 sm_86；
- `cudatoolkit=11.1` 在新 conda + 新驱动下已难解析；
- 官方 conda 源在本机网络不可达。

**解法**：放弃 `SE3nv.yml`，改用 conda-forge 的 `pytorch=2.3.1=cuda120_py39*`（CUDA 12.0 构建自带 sm_89 kernel）。
CUDA 12 运行时由 conda 依赖内联提供，**不需要** 系统 CUDA toolkit，也不需要 `nvidia` 频道。

**影响**：所有依赖版本需重新对齐（见 §4）。

---

## 2. 官方 conda 源不可达

**现象**：`conda.anaconda.org`、`repo.anaconda.com` 超时/拒绝。

**解法**：全部走 NJU conda-forge 镜像，并显式使用 `--override-channels` 覆盖 `~/.condarc` 中的 USTC 配置：

```bash
FORGE=https://mirrors.nju.edu.cn/anaconda/cloud/conda-forge
conda create -y -n rfpeptides --override-channels -c "$FORGE" python=3.9 pip
```

**注意**：`~/.condarc` 里 USTC 频道会把部分请求 302 到 NJU，但也会混入 `defaults`，
因此 `--override-channels` 是必要的（同时避免依赖解析把 CPU 版 torch 选进来）。

---

## 3. `data.dgl.ai` 不可达

**现象**：官方推荐的 `pip install dgl -f https://data.dgl.ai/wheels/cu121/repo.html` 直接超时。

**解法**：改用 conda-forge 的 CUDA 构建：

```bash
conda install -y -n rfpeptides --override-channels -c "$FORGE" "dgl=2.3.0=cuda120*"
```

**代价**：引入 §4 的 pytorch 版本硬约束。

---

## 4. dgl 2.3.0 精确 pin pytorch 版本

**现象**：`conda install dgl=2.3.0=cuda120*` 时，若环境里 torch 不是 `2.3.1`，求解器会把 torch 降/升级，
或干脆无解。

**根因**：dgl 2.3.0 的依赖声明为 `pytorch >=2.3.1,<2.3.2`。

**解法**：**先**装 `pytorch=2.3.1=cuda120_py39*`，**再**装 dgl。脚本顺序固定为此，不可颠倒。

**影响**：`torch.__version__` 显示为 `2.3.1.post300`（conda-forge 的 build 标记），属正常。

---

## 5. `import dgl` 报 `No module named 'torchdata.datapipes'`

**现象**：

```
ModuleNotFoundError: No module named 'torchdata.datapipes'
```

**根因**：conda-forge 的 dgl 2.3.0 会把 `torchdata` 拉成 **0.11.0**，而 torchdata 0.11.0 已移除
`torchdata.datapipes`（改为 `torchdata.nodes`）。dgl 的 `graphbolt/base.py` 仍在用
`torchdata.datapipes.iter.IterDataPipe`。

**解法**：强制降级并钉死：

```bash
python -m pip install --no-cache-dir "torchdata==0.7.1"
```

**验证**：`python -c "import dgl; print(dgl.__version__)"` → `2.3.0`。

**注意**：后续任何 `pip install` 若触发依赖重算，都可能把 torchdata 升回 ≥0.11，需复查 `pip show torchdata`。

---

## 6. `ModuleNotFoundError: No module named 'pyrsistent'`

**现象**：运行 `run_inference.py` 时在极早期就崩：

```
File ".../rfdiffusion/inference/symmetry.py", line 2, in <module>
    from pyrsistent import pmap
ModuleNotFoundError: No module named 'pyrsistent'
```

**根因**：`pyrsistent` 只写在仓库 `env/SE3nv.yml` 的 pip 段里，而我自行安装依赖时漏掉；
`rfdiffusion/inference/symmetry.py` 是顶层 import，即使不做对称设计也会被加载。

**解法**：

```bash
pip install --no-cache-dir pyrsistent     # 0.20.0
```

并补进 [`scripts/02_create_env.sh`](../scripts/02_create_env.sh) 的 `PIP_PKGS` 数组，防止重建环境后复发。

**教训**：仓库自带 env 文件里的 **pip 段** 也要逐项核对，不能只盯 conda 段。

之后做了一次**全量导入预检**（10 个三方库 + 7 个 rfdiffusion 子模块），一次性暴露此类缺件，
避免反复「跑一次崩一次」。

---

## 7. USTC 镜像部分 pip wheel 403

**现象**：从 `mirrors.ustc.edu.cn` 拉 `torchdata==0.7.1` 等 wheel 时被 302 跳转到 tuna，随后 403。

**解法**：pip 采用「主源 + 回退源」双保险：

```bash
PIP_PRIMARY="https://pypi.org/simple"
PIP_FALLBACK="https://mirrors.aliyun.com/pypi/simple/"
$PY -m pip install -i "$PIP_PRIMARY" ... || \
$PY -m pip install -i "$PIP_FALLBACK" --trusted-host mirrors.aliyun.com ...
```

`torchdata` 单独一行安装，就是为了失败时能精确定位是它出问题而不是整批回退。

---

## 8. 权重下载极慢（8–40 KB/s）

**现象**：`files.ipd.uw.edu` 单连接实测 8–40 KB/s，483 MB 需要 3 小时以上，且中途易断。
早期用两个 `wget` 并发下 Base + Complex，13 分钟只到 18 MB / 10.8 MB。

**解法两步**：

**(a) 减少下载量**：确认本例只需要 `Complex_base_ckpt.pt`。

```python
# rfdiffusion/inference/model_runners.py:84-86
if self._conf.ppi.hotspot_res is not None and self._conf.scaffoldguided is False:
    ckpt = "Complex_base_ckpt.pt"
```

官方示例设置了 `ppi.hotspot_res`，因此稳定走 Complex 分支，`Base_ckpt.pt` 是多余流量。

**(b) 多连接分片 + 断点续传**：

```bash
aria2c -x16 -s16 -k1M -c --max-tries=0 --retry-wait=10 \
       --file-allocation=none --allow-overwrite=true --auto-file-renaming=false \
       -d "$DEST" -o "$name" "$url"
```

实测 **27 KB/s（单连接）→ 170–206 KiB/s（16 连接）**，约 **7 倍**，最终精确到 483,619,179 字节。

要点：

- `--file-allocation=none`：预分配会在这个网络下拖慢首字节；
- `--auto-file-renaming=false`：避免 `file.1`、`file.2` 这类副产物；
- 以 `stat -c%s` 字节数 **精确匹配** 作完成判据，而不是看 aria2c 的退出码。

---

## 9. `pkill -f` 误杀自身 shell

**现象**：执行

```bash
pkill -f "wget -c --tries=0.*rfpeptides-baseline"
```

命令被自己 SIGTERM 掉（终端显示 terminated）。

**根因**：`pkill -f` 匹配整条命令行，而执行它的 `bash -c "..."` 包装进程的命令行里恰好也包含这个模式。

**规避**：改为先看再杀，或用 PID 精确终止：

```bash
ps -eo pid,etime,cmd | grep '[w]get'          # 用 [w] 让 grep 自身不被匹配
ps -eo pid,etime,cmd | grep '[w]get' | awk '{print $1}' | xargs -r kill
```

---

## 10. `Base_ckpt.pt` 当前不完整（已知前提）

**现状**：`weights/rfdiffusion/Base_ckpt.pt` 仅 **18,589,167** 字节，期望 **483,616,107** 字节。

**原因**：确认本例只需 Complex 权重后，主动停止 Base 的下载以释放带宽。

**影响**：任何**不带 hotspot** 的设计（如 `design_macrocyclic_monomer.sh` 单体设计、
`design_unconditional.sh`）会自动选 `Base_ckpt.pt`，此时会因权重不完整而失败。

**恢复**：

```bash
bash scripts/03_fetch_weights.sh --all
stat -c%s weights/rfdiffusion/Base_ckpt.pt     # 需为 483616107
```

---

## 11. `run_inference.py` 路径写错

**现象**：

```
python: can't open file '/home/jilinan/rfpeptides-baseline/repos/RFdiffusion/../scripts/run_inference.py'
```

**根因**：我最初按「脚本位于仓库子目录」的直觉写了 `../scripts/run_inference.py`，
实际 `run_inference.py` 就在仓库根的 `scripts/` 下。

**解法**：改为 `./scripts/run_inference.py`（脚本先 `cd "$REPO"`）。

---

## 12. 输入 PDB 相对路径失效

**现象**：官方示例在 `examples/` 目录内执行，用 `./input_pdbs/7zkr_GABARAP.pdb`；
我从仓库根执行，导致找不到文件。

**解法**：改用绝对路径，并加存在性断言提前失败：

```bash
PDB="$REPO/examples/input_pdbs/7zkr_GABARAP.pdb"
[ -f "$PDB" ] || { echo "输入 PDB 不存在: $PDB"; exit 3; }
```

---

## 13. 验证脚本误判 `poly_gly_backbone` 失败

**现象**：首次运行 [`scripts/05_verify_outputs.py`](../scripts/05_verify_outputs.py)，
10/10 条设计只有 `poly_gly_backbone` 这一项 FAIL，其余全 PASS。

**根因**：我的断言要求**整个 PDB 的所有残基名都是 GLY**。但设计链（A）才是 poly-Gly，
受体链（B，GABARAP）保留真实序列——这是正确行为。

**解法**：改为**分链断言**：

```python
per_chain_resnames = {}
with open(pdb_path) as fh:
    for line in fh:
        if line.startswith("ATOM"):
            per_chain_resnames.setdefault(line[21], set()).add(line[17:20].strip())

design_res = per_chain_resnames.get(row["design_chain"], set())
checks.append(("design_chain_poly_gly", design_res == {"GLY"}))

recep_res = per_chain_resnames.get(row["receptor_chain"], set())
checks.append(("receptor_keeps_real_seq", len(recep_res) > 1 and recep_res != {"GLY"}))
```

修改后 15/15 全部 PASS。**教训**：验证断言要先想清楚「预期正确的形态是什么」，
而不是「最容易写的形式是什么」。

---

## 14. `.trb` 不是 torch checkpoint

**现象**：早期尝试 `torch.load("*.trb")` 报 `UnpicklingError` / `invalid load key`。

**根因**：`.trb` 是 **Python pickle** 序列化的普通 `dict`，不是 `torch.save` 的产物。
虽然 `torch.load` 底层也是 pickle，但文件头并非 torch 的 zip 容器。

**解法**：用标准库解析：

```python
import pickle
d = pickle.load(open(trb_path, "rb"))
```

实测键集合（19 个）：

```
complex_con_hal_idx0   complex_con_hal_pdb_idx   complex_con_ref_idx0   complex_con_ref_pdb_idx
con_hal_idx0           con_hal_pdb_idx           con_ref_idx0           con_ref_pdb_idx
config                 device                    inpaint_seq            inpaint_str
mask_1d                plddt                     receptor_con_hal_idx0  receptor_con_hal_pdb_idx
receptor_con_ref_idx0  receptor_con_ref_pdb_idx  sampled_mask           time
```

实测值样例（`cyclic2_0`）：

- `device = "NVIDIA RTX 5880 Ada Generation"`
- `time ≈ 28.03`
- `plddt.shape = (50, 127)`、`dtype = float32`（50 个扩散步 × 127 个残基）
- `sampled_mask = ['12-12', 'A3-117/0']`

注意：`cyclic` / `cyc_chains` **不在** `.trb` 顶层，它们记录在 `config` 里（`config` 是嵌套 dict，
键位于 `config["inference"]["cyclic"]` 等位置，不是 `OmegaConf` 对象，不能 `.inference` 直接取）。
验证脚本据此调整了取值方式。

---

## 15. `tied_positions_jsonl` 解析失败

**现象**：

```
json.decoder.JSONDecodeError: Expecting property name enclosed in double quotes: line 2 column 1 (char 22)
```

**根因**：我最初把 tied 规格写成**缩进美化后的多行 JSON 对象**并命名为 `.json`。
而 ProteinMPNN 的 [`protein_mpnn_run.py:126-133`](../repos/ProteinMPNN/protein_mpnn_run.py:126) 是
**按行读取、逐行 `json.loads`**：

```python
with open(args.tied_positions_jsonl, 'r') as f:
    for line in f:
        json_dict = json.loads(line)
        ...
```

多行 JSON 的每一行都不是完整 JSON 对象，第 2 行自然报错。

**正确格式**：**JSONL**，每行一个完整 JSON 对象，无缩进：

```json
{"diffused_binder_cyclic2_0": [{"A": [1, 12]}]}
```

**索引语义**（容易踩坑）：[`protein_mpnn_utils.py:336-362`](../repos/ProteinMPNN/protein_mpnn_utils.py:336) 中
`tied_featurize` 用的是 **链内 1-based 序号**：

```python
idx = start_idx + v_ - 1     # v_ 来自 json 里的位置列表
```

所以 `[1, n]` 表示「该链第 1 个残基与第 n 个残基绑定」，`n` 是该链残基数，**不是 PDB resseq**。
对于本项目的 12–18 残基环肽，`n` 分别为 12/14/16/17/18。

**生成代码**（从 PDB 自动数链 A 残基数）：

```python
resids, seen = [], set()
for line in open(pdb_path):
    if line.startswith("ATOM") and line[21] == "A":
        key = (int(line[22:26]), line[26].strip())
        if key not in seen:
            seen.add(key); resids.append(key)
n = len(resids)
tied = {os.path.splitext(os.path.basename(pdb_path))[0]: [{"A": [1, n]}]}
open(out_json, "w").write(json.dumps(tied) + "\n")   # 必须单行
```

**验证**：10 条骨架全部 tied 成功，每条设计序列首尾残基一致（10/10）。
脚本仍保留「若 awkward 失败则回退不 tied」的保底分支，但本轮未触发。

---

## 16. 编辑工具使用问题（操作层面）

**现象 A**：`apply_diff` 报 `No sufficiently similar match found at line: 227`。

**根因**：凭记忆写的行号与真实位置不符（实际在 173 行）。

**解法**：先 `read_file` 取得确切内容与行号，再 `apply_diff`。**不要凭记忆填行号**。

**现象 B**：`apply_diff` 报 `Search and replace content are identical`。

**根因**：重复应用了一次已生效的改动。

**解法**：确认现状后跳过，不强行重放。

---

## 17. `list_files` 工具不可用（环境问题）

**现象**：调用 `list_files` 报

```
Error listing files: {"message":"Could not find ripgrep binary"}
```

**根因**：该工具依赖 VSCode 扩展内置的 `rg` 二进制，当前环境下未找到。

**规避**：改用 `execute_command` + `ls` / `find` / `stat` / `grep` 完成同样的事。
本轮所有目录勘察、产物核对均以此方式完成，不影响任务结果。

---

## 18. 方案 A（partial diffusion）与可变长度在源码层面互斥

**背景**：GGC 模板环肽任务要求骨架长度在 16–25 之间变化，最初设想用
`diffuser.partial_T` 从现有骨架做部分扩散，以「保留模板氨基酸」。

**结论**：不可行，且不是工程难度问题，而是参数契约冲突。

证据链：

1. `contigmap.contigs='[16-25 A3-117/0]'` 的 `16-25` 并不是「每条 design 各自随机」，
   而是在构造 mask 时被采样为**一个整数**，全部 design 共用
   （[`contigs.py:207-211`](../repos/RFdiffusion/rfdiffusion/contigs.py)）。
2. `partial_T` 分支硬性断言输入 PDB 与本次 contig 长度完全一致：

   ```python
   assert xyz_27.shape[0] == L_mapped      # model_runners.py:341-346
   assert hal_idx0 == ref_idx0
   ```

   输入 PDB 固定为 115+12 残基，而 contig 每次采样出的 L 在 16–25 之间浮动，
   一旦采样到非 12 的 N 就立刻 `AssertionError`。
3. 退一步用 `contigmap.provide_seq` 指定长段序列，
   其回填是**等长布尔索引**：

   ```python
   seq_t[~mask_seq] = 21        # model_runners.py:375-383
   ```

   `mask_seq` 来源于 ref 残基坐标，长度必须与 contig 推出的输出长度一致，
   同样无法承载长度变化。

**采用的替代（方案 B）**：骨架阶段不做模板化，仍用 `16-25` 自由生成 poly-Gly；
模板身份（前 3 位 GGC、末位 C）在**序列阶段**用「残基名改写 + `fixed_positions` 冻结」实现。
这条路径不依赖任何未文档化的长度契约，`07/08/09` 三段脚本已端到端跑通。

---

## 19. 骨架无 SG 原子 ⇒ 二硫键只能用 Cα–Cα 代理

**现象**：校验报告需要 `disulfide_plausible` 列，但骨架 PDB 由 poly-Gly 生成，
找不到 `SG` 原子，`Sγ–Sγ ≈ 2.05 Å` 这条金标准无法计算。

**根因**：RFdiffusion 输出的是主链 + 虚拟 Cβ（`model_runners.py` 末端把
`argmax == 21` 的位置写成 `GLY`，见 [`run_inference.py:123-127`](../repos/RFdiffusion/scripts/run_inference.py)），
不含真实侧链；脚本 08 只把残基名改成 `CYS`，**没有补 CB/SG 原子**。

**为什么这样可以接受**：ProteinMPNN 只解析 `['N','CA','C','O']`
（[`protein_mpnn_utils.py:165`](../repos/ProteinMPNN/protein_mpnn_utils.py)），
Cβ 由 N/CA/C 几何推导（同文件 `:970`），因此「只有主链的 CYS」对 MPNN 完全合法，
不会报错也不影响打分。真正的问题只在**成键几何判定**上。

**处理方式**：用 `Cα3–CαL` 作代理指标，阈值 6.5 Å（对应 Sγ–Sγ ≈ 2.05 Å 时的
常见 Cα–Cα 间距区间 4.5–6.5 Å 的上界）。报告与代码注释均显式声明这是**代理**，
并在 `outputs/verification_template_*.md` 顶部固定写一条 caveat。

**实测**：cyclic 组 8/20 通过（CA3–CAL 5.03–6.42 Å），linear 组 0/20
（CA3–CAL 20.15–33.77 Å，符合线性拓扑预期）。

**后续补齐**：判为可行的条目需下游侧链重建（Rosetta / FoldX / PyRosetta）
生成 SG 原子后再算真实 Sγ–Sγ，才能确认二硫键成立。这一步未包含在本轮范围内。

---

## 20. linear 对照线若沿用 cyclic 判据会 0/20 全红

**现象**：首次跑 `09 --mode linear` 得到 `骨架通过 0/20`，唯一失败项是 `ring_closure_ok`，
而 `CA1–CAL` 在 23.7–36.8 Å。

**根因**：判据设计缺陷，不是产物缺陷。linear 产线刻意不加 `inference.cyclic`，
肽链 1↔L 天然开口，`CA1–CAL` 必然远大于 5.7 Å 阈值。
把环闭合当硬性失败项，等于要求对照线必须是环肽，逻辑自相矛盾。

**解法**：`verify_bundle()` 增加 `mode` 形参，`ring_closure_ok` 仅在
`mode == "cyclic"` 时计入 `failed`；`--mode linear` 下 `ring_closure_ok` 与
`disulfide_plausible` 均降级为**观测列**。修复后 linear 组 20/20 通过，
而 cyclic 组仍严格要求环闭合（`CA1–CAL` 实测 3.73–3.81 Å，稳定达标）。

**教训**：**对照组的判据必须与对照组的构造方式一致**；
写校验脚本时先明确「这个指标是硬约束还是观测值」，再决定是否进 `failed` 列表。

---

## 21. PDB 按 nm 落盘（丢掉单位），所有几何判据全盘失真

**现象**：Phase 3 首条全原子产物写出后，脚本 12 报出一组"有数据但明显荒谬"的数字：
`iface_contacts=479326`、`min_iface_dist=0.177`、`sg_sg_dist` 为空、`seq_match=False`。
没有任何异常抛出，`status` 仍是 `ok`。

**根因**：`PDBFile.writeFile(topology, positions, fh)` **只在 `positions` 带 unit 时**
才执行 nm → Å 的 ×10 换算。脚本里 `new_pos` 已被 `.value_in_unit(nanometer)` 去单位成
裸 numpy 数组（数值是 nm），写入时被原样打印 ⇒ 整个 PDB 坐标缩小 10 倍。
实测判据：文件里 `N–CA` 距离 = 0.1456（正常应为 1.46 Å）。

**解法**：写盘时把单位补回去。

```python
PDBFile.writeFile(topology, new_pos * openmm.unit.nanometer, fh)
```

**影响范围**：所有经脚本 14 写出的 PDB。缩放 10 倍的坐标会让 SG–SG 判据（≤2.5 Å）、
接触判据（4.0 Å）、clash 判据（2.0 Å）全部落在错误的量级上——**判据本身不会报错，
只会给出错误的结论**。这是本轮最危险的一个缺陷。

**教训**：**OpenMM 的单位是隐式契约**。任何 `(以 nm 计的裸数组 → 文件)` 的转换点，
都必须显式补回 unit。去单位只应该发生在纯数值计算（numpy 线性代数）内部，
一旦要跨出去（写文件、调 API），立刻把单位加回来。

---

## 22. OpenMM 把 CYX 写成 `HETATM`，只读 `ATOM` 的校验器会静默丢掉整个残基

**现象**：修好 §21 之后 `min_iface_dist` 恢复正常，但 `seq_match` 仍为 `False`、
`sg_sg_dist` 依旧为空、`iface_contacts` 偏高。

**根因**：`PDBFile.writeFile` 对**不在其内部标准残基表里的残基名**一律写成 `HETATM`。
`CYX`（半胱氨酸二硫键态）不在该表里，因此肽链第 3 位与末位的两个 Cys 全部落成
`HETATM`。脚本 12 的 `parse_pdb` 只接受 `rec == "ATOM  "`，这两个残基被整段丢弃，
导致链内残基编号错位、序列比对失败、SG 原子不存在。

**解法**：`parse_pdb` 同时接受 **"氨基酸类 HETATM"**，只排除水、离子与真正的非氨基酸配体。

```python
WATER_RES = {"HOH", "WAT", "DOD", "H2O", "TIP", "TIP3", "SOL"}
ION_RES = {"NA", "CL", "K", "MG", "CA", "ZN", "MN", "FE", "CU", "SO4", "PO4",
           "NO3", "ACT", "GOL", "EDO", "PEG"}

def _is_polymer_resname(resname):
    if resname in WATER_RES or resname in ION_RES:
        return False
    if resname in AA3_TO_1:      # 20 标准 + CYD/CYX
        return True
    # 兜底：3 字母且首字母能映射成氨基酸单字母（覆盖 SEP/TPO/CSE 等）
    return len(resname) == 3 and resname[:1] in _KNOWN_AA1
```

`_KNOWN_AA1 = set(AA3_TO_1.values()) | {"X"}`（**不要**写 `AA1_TO_3`——它只存在于
`fullatom_common.py`，脚本 12 里没有，会直接 `NameError`）。

**影响范围**：任何跨"OpenMM 写 / 纯 python 读"的边界。**同一份 PDB，Rosetta 后端写
`ATOM`、OpenMM 后端写 `HETATM`**，校验器必须两边都能读，否则两条产线的结论会系统性偏移。

**教训**：**不要用残基记录类型（`ATOM`/`HETATM`）判断"是不是肽链"**。
记录类型只反映写入工具的内部残基表，不反映化学本质。判断依据必须是残基名 + 排除表。

---

## 23. 接触统计含氢，普通氫键被判成"穿插"

**现象**：前两个问题修好后 `sg_sg_dist=2.109`（正常）、`iface_contacts=359`（偏高）、
但 `n_geometry_ok=0`、`status_geo=clash`、`min_iface_dist=1.787`。

**根因**：`contact_stats` 的文档字符串写着"调用方已过滤氢"，但实际调用方没过滤，
两侧原子列表都含氢。最近的一对是 `pep 13LEU:O ··· rec 50LEU:H = 1.787 Å`
——一个再标准不过的 N–H···O 氢键，被 `CLASH_CUTOFF=2.0` 判成原子穿插。
排除氢之后同一结构是 `min=2.709`、`contacts=49`、`clash=0`。

**解法**：`contact_stats` 内部自己过滤氢，不依赖调用方。氢原子名识别必须
**剥掉前导数字**——PDB 里 `1HB`、`2HG1`、`1HD2` 这类名字很常见，`startswith("H")` 会漏。

```python
def _is_hydrogen(atom_name):
    n = atom_name.strip()
    while n and n[0].isdigit():
        n = n[1:]
    return n.startswith("H") or n.startswith("D")
```

**影响范围**：整个 disulfide8 子集会全红，且报告里"有数据"（有接触数、有最小距离），
看起来只是"结构质量差"，极难联想到是氢原子导致的。

**教训**：**clash / 接触类判据一律只用重原子**。凡是"距离阈值 < 2.2 Å"的判据，
先问一句：这个阈值是给重原子定的还是含氢定的？两者不能混用。
另外：**函数文档里写的前提条件，必须由函数自己保证**，不要指望调用方遵守。

---

## 24. `getPositions(asNumpy=True)` 返回带单位的 Quantity，`float()` 会抛 `TypeError`

**现象**：`float(pos)` 报 `TypeError: Quantity.__float__ returned non-float (type openmm.unit.quantity.Quantity)`。

**根因**：`getPositions(asNumpy=True)` 只保证"底层是 numpy 数组"，**不剥离单位**，
返回的仍是 `Quantity`。`float()` 对带单位的标量没有定义。

**解法**：显式取值。

```python
new_pos = state.getPositions(asNumpy=True).value_in_unit(openmm.unit.nanometer)
```

**教训**：本代码库里坐标有**三种形态**——`Vec3`（PDBFixer/Modeller 用，`.x/.y/.z`）、
裸 `ndarray`（N,3）、`Quantity`（N,3）。统一走一个 `_pos_xyz(positions, idx)` 适配器，
不要在业务代码里到处 `float()` / `.x` / `[0]` 混用。

---

## 25. 手加 SG–SG 共价键与 amber14 自动生成的 1-2 例外冲突

**现象**：`createSystem` 抛 `Exception: There is already an exception for particles i and j`。

**根因**：把 SG–SG 加成 `Topology` 里的共价键后，amber14 的 `NonbondedForce` 会**自动**
为这对原子插入 1-2 例外（成键原子对不参与非键相互作用）。脚本里再手工
`addException` 就成了重复定义。

**解法**：手工加例外前先扫描已有例外。

```python
existing = {(min(i, j), max(i, j))
            for k in range(nb.getNumExceptions())
            for i, j in [nb.getExceptionParameters(k)[:2]]}
if (min(i, j), max(i, j)) not in existing:
    nb.addException(...)
```

**教训**：**力场 XML 会自动处理的项，不要手工重复添加**。改写拓扑（加/删键）等于
改变了自动例外的生成结果，所有依赖例外的下游逻辑都要重新验证。

---

## 26. `amber14` 没有孤立 CYX 模板，只有 `CCYX`（cystine）

**现象**：只把 `CYS` 改名为 `CYX` 并删掉 `HG`，`createSystem` 报
`No template found for residue N (CYX) ... missing 1 S atom`。

**根因**：amber14 的残基模板库里 CYX 只以 **cystine（`CCYX`，双硫桥二联体）** 的形式存在，
没有"单个已成键的 CYX"模板。因此必须让两个 SG 在 `Topology` 里真正成键，
模板匹配才会走 cystine 分支。

**解法**：改名 + 删 HG + **在 Topology 里加入真实的 SG–SG 共价键**，三件事缺一不可
（并注意 §25 的例外冲突）。产物里 `ss_covalent_bond` 列记录这一步是否成功。

**教训**：模板库的"残基"粒度和化学直觉不一致。遇到
`No template found for residue X`，先去力场 XML 里 `grep` 这个残基名，
看它是以单体还是以复合体的形式定义。

---

## 27. CUDA 平台加载失败（PTX 222），OpenMM 默认静默回落到 Reference

**现象**：`Platform.getPlatformByName("CUDA")` 不报错，但一 `createContext` 就抛
`CUDA_ERROR_UNSUPPORTED_PTX_VERSION (222)`。不显式指定平台时，OpenMM 默认用
`Reference`（纯 C++ 实现，比 OpenCL 慢一到两个数量级），**运行本身完全正常**。

**根因**：conda-forge 的 `openmm 8.6.0.dev` 内置 PTX 版本高于本机驱动支持的上限。

**解法**：始终显式传 Platform，并做"registered vs loadable"区分——
`Platform.getNumPlatforms()` 能看到 CUDA，不代表它能创建 Context。

```bash
python -c "
import openmm
p = openmm.Platform.getPlatformByName('OpenCL')
openmm.Context(openmm.System(), openmm.VerletIntegrator(0.001), p)
print('OpenCL loadable')"
```

本机结论：CUDA ✗（PTX 不兼容）、**OpenCL ✓**、CPU ✓、Reference ✓。
`openmm_platform` 列必须落盘，否则无法判断某个结果是 GPU 还是 CPU 算出来的。

**教训**：**"平台在列表里" ≠ "平台可用"**。唯一可信的判活方式是真正建一次 `Context`。
另外，静默回落是性能陷阱而非正确性陷阱——结果数值没错，但一批 160 条可能从 15 分钟变成 4 小时。

---

## 28. `dE_interaction` 不是结合自由能（指标口径限定）

**必读**：本项目 OpenMM 后端输出的

```
dE_interaction = E_complex − E_peptide − E_receptor
```

是**同一构象下的单点气相式能量差**（amber14-all + GB-Neck2 隐式溶剂），含义与
Rosetta 的 `dG_separated` **完全不同**，也**不是**结合自由能：

| 项 | OpenMM `dE_interaction` | Rosetta `dG_separated` |
|---|---|---|
| 本质 | 单构象能量差 | 分离前后自由能差（含 SASA 项） |
| 熵 | 无 | 有经验项 |
| 构象采样 | 无（只最小化） | `FastRelax` + repack |
| 单位 | kJ/mol（同时给 kcal/mol） | REU |
| 用途 | **同一后端内部的相对排序** | 跨设计排序（Rosetta 体系内） |

**输出纪律**：所有含该值的行必须同时带 `scoring_backend=openmm`；报告里必须写明
"provisional，不可与 Rosetta 数字并列比较"。

**教训**：**任何自定义的能量差，都要在列名或紧邻列里写清"它是什么、不是什么"**。
下游使用者（包括三个月后的自己）只会看列名。

---

## 29. 模板移植的侧链不是 rotamer 采样结果

**现象**：受体侧链来自 7zkr 晶体，RMSD 0.315–0.319 Å，看起来"很准"。

**说明**：这是**移植**（transplant），不是重新采样。晶体里存在什么 rotamer，
产物里就是什么 rotamer；晶体里缺失的侧链由 PDBFixer 按几何规则补建，
**没有做 rotamer 库搜索**。因此：

- 受体侧链的构象多样性 = 晶体里的多样性（可能只有 1 种）；
- 界面能量没有对"受体侧链可动"做任何优化；
- `graft_mode` 列区分 `transplant` 与 `transplant+full_repack`，必须一起读。

**影响**：`dE_interaction` 的绝对值偏保守（未优化的界面），但**用于同后端相对排序仍然有效**。

**教训**：区分"几何正确"与"构象优化"。移植能保证前者，不能保证后者。

---

## 30. 两套力场的数字不可比、不可合并统计

**说明**：amber14/GB-Neck2 与 ref2015/cart_bonded 的零点、单位、项定义全都不同。
同一结构在两套体系里的"能量更低"没有可比性。

**解法**：物理隔离输出目录 + 报告列。

```
outputs/fullatom_openmm_{mode}/     ← 脚本 14
outputs/fullatom_rosetta_{mode}/    ← 脚本 11
outputs/verification_fullatom_{backend}_{mode}.{csv,json,md}
```

脚本 12 的 `summarize()` 里给出 `backends` 计数字典；若一份报告里同时出现两个后端，
MD 报告会打印警告段落。**跨后端求中位数是无意义的操作**。

**教训**：**隔离要靠物理路径，不能只靠列名**。人会把两个 CSV 拼在一起，
但不会随便跨目录合并文件。

---

## 31. `reconstruction_log.csv` 追加写导致 (tag,sample) 重复行污染统计

**现象**：只跑了 1 条冒烟，脚本 12 却报 `n_rows=2`、`n_geometry_ok=2`。

**根因**：日志是**追加写**（便于断点续跑与保留历史）。同一 `(tag, sample)` 重跑一次
就多一行；调试期"一次失败 + 一次成功"是最常见的形态。

**解法**：双管齐下。

1. 脚本 12 默认按 `(tag, sample)` **去重，保留最后一条**。理由：输出 PDB 是按
   `(tag, sample)` 定名**覆盖写**的，磁盘上只有一份真实产物，与之对应的必然是最后那行。
   去重同时自然丢弃了失败那次的残留行。`--no-dedupe` 可关闭。
2. 脚本 13 提供 `--fresh`，物理清空 `outputs/fullatom_{backend}_{mode}/` 下的
   `reconstruction_log.csv` 与 `*.pdb`。带路径前缀强校验（必须落在
   `outputs/fullatom_*` 之下），防止误删。

脚本 13 的错误统计也必须带**行偏移**，否则历史 error 会一直累加、永远非 0 退出。

**教训**：**追加写 + 覆盖写产物**是一个天然的不一致组合。要么日志也覆盖写，
要么读取端必须做"以产物为准"的去重。选择后者，因为历史记录本身有价值。

---

## 32. 单进程长批次必炸：`clCreateContext (-6)` 是驱动侧上下文累积

**现象**：disulfide8 子集 64 条任务，一次跑完得到 `ok=49 err=15`。
前 49 条全部正常，**从第 50 条起每一条**都报：

```
openmm.OpenMMException: Error initializing context: clCreateContext (-6)
```

出错任务集中在 `diffused_ggc_cyclic_4`（s2–s8）与 `diffused_ggc_cyclic_8`（s1–s8）——
这不是"某些结构有问题"，而是"进程跑到第 50 个 job 就到头了"。
CL 的 `-6` 是 `CL_OUT_OF_HOST_MEMORY`。

**误判排查（全部做过，全部排除）**

| 假设 | 实验 | 结果 |
|---|---|---|
| 主机内存不足 | `free -g` → 251 GB 总 / 119 GB 可用 | 排除 |
| 文件句柄耗尽 | `ulimit -n` = 1048576 | 排除 |
| 磁盘写满 | `df -h /` → 486 G 可用 | 排除 |
| 固定 System 反复建/删 Context 泄漏 | 同一个 System 建 + `del` 70 次、400 次 | 全通过 |
| `createSystem` 反复调用泄漏 | 120 次 | 全通过，RSS 平稳 242 MB |
| 真实路径（3 Context + 最小化 + 2 次 `Modeller.delete`）泄漏 | 65 次 | 全通过，RSS 平稳 270 MB |
| pocl 编译缓存 | 检查 `~/.cache/pocl` | 不存在 |

**根因**：pocl（CPU 上的 OpenCL 实现）在**进程生命周期内**累积每个 program/kernel 的
驱动侧资源，且**不会**因 `del Context` 归还。每个 job 的原子数与拓扑都不同，
pocl 必须为新 System JIT 编译新 kernel，于是每个 job 都留下一点不可回收的残留。
累积到约第 50 个 job 就撞上驱动侧上限。

这不是内存泄漏（RSS 一直平稳），而是**驱动/编译器侧的句柄型资源泄漏**，
Python 层 `gc` 和 `del` 都管不到。

**解法：进程级分片**（不是重试，重试在同一进程内必然继续失败）

- 脚本 14 新增 `--shard-index i --shard-count N`，
  取 `jobs[i::N]`（**在 `--limit` 之后切**，语义是"这批里取第 i 片"）。
- 脚本 13 新增 `--shards N`：把一批任务拆成 N 个**独立的短进程串行执行**。
  每个进程退出即由内核回收全部驱动侧资源，下一个进程从零开始。

```bash
# 320 个 job 必须开分片；16 片 × 20 条，远低于 ~49 的阈值
bash scripts/13_run_fullatom_pipeline.sh --stage full --backend openmm --shards 16
```

分片是**串行**的，不并行——多个进程同时抢同一 GPU 的 OpenCL 上下文只会更早撞墙。
rosetta 后端无此问题，脚本 13 里固定 `shards=1`。

**验证**：同样的 16 条失败任务，在**新进程**里重跑 `16/16 ok`，`err=0`。
脚本 12 按 `(tag,sample)` 去重（§31），因此续跑可以直接追加到同一个日志。

**教训**：
1. **"前 N 条都成功、第 N+1 条起全失败"是资源累积的典型指纹**，
   不要去逐个分析失败样本的结构差异。
2. **GPU/驱动的资源上限不能用 Python 的 `del` + `gc` 解决**。
   长批次设计时就把"进程边界"当成一等公民：默认分片，而不是默认单进程。
3. 分片的关键是**每个分片都重新 import openmm、重新挑平台**，
   而不是在同一个 Context 池里轮转。

---

## 33. 三个叠加缺陷让 15/160 条环肽被误判「二硫键不成立」（修复后 159/160；后续批次实测见 PHASE3_SUMMARY §4/§5）

**现象**：cyclic 全量 160 条跑完，重建阶段 `rc=0`、`error_rows=0`，但脚本 12
校验报 `status_geo=no_ss,extra_ss` 共 15 条（9.4%），`disulfide_bonded_rate=0.9062`。
而 linear 对照组 `rc=0`、160/160 全 ok —— 只有环肽线出问题，看起来像是
"环肽几何本身不可行"。

**关键反证**：这 15 条的 `sg_sg_post` 全都在 2.068–2.540 Å（距离完全达标）、
`ss_covalent_bond=True`、`cyx_applied=True`、`n_cys_total=2`。
距离对了却判失败，说明判据和力场各自有 bug，且**两者互相掩盖**。

### 缺陷 A：二面角力常数比谐波项小三个数量级

`build_system()` 里 CB–SG–SG–CB 走的是 180° 周期势：

```python
CustomTorsionForce("0.5*k_tor*(1-cos(2*(theta-theta0_tor)))")   # kJ/mol
```

而 SG–SG 谐波约束与主链位置约束是：

```python
CustomBondForce("0.5*k_ss*(r-r0_ss)^2")      # k_ss = 1e5 kJ/mol/nm^2
CustomExternalForce(...)                      # bb_k = 1e5 kJ/mol/nm^2
```

`k_tor=100` 时二面角项在总能量里被彻底淹没，拉不动构象。实测 15 条的
post 二面角停在 **17–59°**，全部低于 60° 下限；而 ok 组的 post 二面角
是 60.0–118.8°（中位 81.4°）。**不是几何不可行，是弹簧太软。**

参数扫描（stem 2/3/11 × samples 3,5,6，共 9 条）：

| `--torsion-k` | 60–120° 内 | 实测分布 |
|---|---|---|
| 100（旧默认） | 5/9 | 17–98° |
| 1000 | 9/9 | 86–99° |
| **5000（新默认）** | **9/9** | **89–92°（收敛到理想 ±90）** |
| 20000 | 9/9 | 89.7–90.5°（过刚，几何有畸变风险） |

> **注**：上表为缺陷 A 定位阶段的小样本参数扫描（9 条），`k_tor=1000` 时分布 86–99° 属实；但**全量 64 条 G4 子集在现行默认 `k_tor=5000` 下**的实测为 Sγ–Sγ 2.005–2.338 Å、二面角 87.36–90.57°（后续批次实测见 `PHASE3_SUMMARY` §4.1/§12.6）。历史文档曾误引为「2.054–2.181 Å / 64.5–113.5°」，那是 `k_tor≈1000` 的旧批次值，勿与现行结果混引。

**解法**：`--torsion-k` 默认值 100.0 → **5000.0**（脚本 14）。

### 缺陷 B：`extra_ss` 把「设计的那一对」算成额外二硫键

脚本 12 旧判据：

```python
if out["n_ion_pairs"] > (1 if out.get("disulfide_bonded") else 0):
    flags.append("extra_ss")
```

一旦二面角不达标（缺陷 A），`disulfide_bonded=False`，阈值从 1 掉到 **0**，
于是**设计的那一对 Cys3–CysL 自己被算成"额外"**。15 条 no_ss 全部同时带
extra_ss，而它们的 `n_cys_total` 都是 2（肽上只有 Cys3/CysL），物理上
不可能存在第二对 —— 纯误报，还会误导人以为二硫键配错了位点。

**解法**：改成与设计对逐对比对，且必须用**真实 resseq**（PDB 编号可能不从 1 起）：

```python
designed = (f"{pep_chain}{pep[2]['resseq']}",
            f"{pep_chain}{pep[-1]['resseq']}")
n_designed_close = 0
for p in close_pairs:
    left, right = p.split(":")
    a_res, b_res = left.split("-")
    if (a_res, b_res) == designed or (b_res, a_res) == designed:
        n_designed_close += 1
if out["n_ion_pairs"] > n_designed_close:
    flags.append("extra_ss")
```

修完缺陷 A+B 后：**159/160**（99.38%），sg_sg 中位 2.192 Å（该值为缺陷 B 修复批次的中间读数；现行全量 `reconstruction_log.csv` ok 子集 `sg_sg_post` 中位为 **2.126 Å**，见 `PHASE3_SUMMARY` §5/§13）。

### 缺陷 C：Sγ 起点非确定性 —— 两个独立随机源，只锁一个没用

剩下 1 条 `cyclic_diffused_ggc_cyclic_8 s2` 表现诡异：`sg_sg_pre=7.543`
**与** `sg_sg_post=7.543` 完全相同（最小化完全没动它），`e_complex=598099.9 kJ/mol`，
`wall_sec=5.2s`。但单独跑这条、换 4 组参数（`--min-iters` 5000/20000 ×
`--bb-k` 1e5/1e3）**全部成功**，sg_post 2.043–2.145。

同一条命令重复 3 次，`sg_sg_pre` = **6.754 / 8.783 / 6.795** —— 输入几何本身在变。

根因在 `fix_structure()` 调用的 `PDBFixer.addMissingAtoms()`。**poly-Gly 模板
骨架上没有 SG**，Cys3/CysL 的 Sγ 正好属于"缺失重原子"，就是这一步补出来的。
而这个函数有**两个**随机源：

1. **积分器种子**（`pdbfixer.py:1281-1283`）
   ```python
   integrator = mm.LangevinIntegrator(300*K, 10/ps, 5*fs)
   if seed is not None: integrator.setRandomNumberSeed(seed)
   ```
   不传 seed 就是随机流。更糟的是新加原子间距 < 1.3 Å 时还会跑
   **10×200 步 Langevin 动力学**去"抖开"原子（`pdbfixer.py:1308-1310`），
   抖动方向完全由随机流决定。

2. **计算平台**（`pdbfixer.py:1284-1287`）
   ```python
   if self.platform is None: context = mm.Context(system, integrator)
   else:                     context = mm.Context(system, integrator, self.platform)
   ```
   不指定平台 → 走 OpenMM 默认平台 → 本机落到 **OpenCL/GPU**，浮点归约顺序
   不确定，**同样的种子也得不到同样的坐标**。另外 `_findNearestDistance` 的
   "是否 < 1.3 Å 要抖动"是离散分支，浮点噪声一翻就能让某条 job 走进/走出，
   产生**跳变式**差异（这解释了为什么 3 次里有 1 次特别离谱）。

验证（同一输入 PDB、同一 seed=20241127）：

| 平台 | 3 次重复的 Sγ–Sγ 起点 | spread |
|---|---|---|
| 默认（OpenCL） | 5.1421 / 5.1767 / 5.1622 | 0.0346 |
| **Reference** | **6.840038 ×3** | **0.000000** |
| Reference + `seed=None` | 6.767 / 9.497 | 2.730 |

**解法**（两个都要锁）：

```python
def fix_structure(pdb_path, seed=20241127, deterministic=True):
    fx = PDBFixer(filename=pdb_path)
    if deterministic:
        import openmm as _mm
        fx.platform = _mm.Platform.getPlatformByName("Reference")   # 锁平台
    ...
    fx.addMissingAtoms(seed=seed)                                   # 锁种子
```

新增 CLI：`--fix-seed`（默认 20241127）、`--fix-platform`（默认 `Reference`）；
CSV 新增 `fix_seed` / `fix_platform` 两列，产物可溯源。

修复后同一命令 3 次重复：`sg_sg_pre` 与 `dih_pre` **逐位一致**（6.84 / 134.17°）。
残余的 `sg_sg_post` 抖动只有 0.008 Å（2.084/2.083/2.076），来自主最小化走
OpenCL 的 GPU 归约，属正常浮点噪声，不影响任何判定阈值（bonded ≤ 2.5 Å）。

**影响范围**：
- 缺陷 A/B 是 Phase 3 全部 cyclic 结果的正确性问题 —— 修复前 9.4% 的假阴性。
- 缺陷 C 只影响**起点**，修复前 160 条里有 1 条因起点偶发过远（7.5 Å）
  在 5000 步内没拉回来而失败；修复后起点完全可复现。
- **linear 对照组不受影响**（不做 CYX、不加二硫键约束），所以此前
  "linear 160/160 全 ok / cyclic 只有 145/160" 的反差里，有相当一部分是
  缺陷 A+B 造成的假象，不能直接读成"环肽更难"。
  后续 linear 已按新口径（与 cyclic 同批参数）重跑：160/160 ok、0 error、
  0/160 成键、Sγ–Sγ 17.532–36.013 Å（中位 26.130），列数由 57 增至 59 与 cyclic
  双向差集为空（后续批次实测见 `PHASE3_SUMMARY` §6/§10.1）。

---

## 附：经验清单（下次同类任务直接照做）

1. **先勘察既有 conda 环境**，再决定是否新建，避免重复下载巨型依赖。
2. **核对仓库 env 文件的 pip 段**，不只 conda 段（`pyrsistent` 就是这样漏的）。
3. **跑推理前做一次全量 import 预检**，一次性暴露所有缺件。
4. **先看代码确认需要哪个权重**（`model_runners.py` 的选择逻辑），再决定下载什么，能省掉一半流量。
5. **慢速国际下载用 aria2c 多连接**，并用**字节数精确匹配**做完成判据。
6. **`pkill -f` 要防自匹配**，用 `grep '[w]get'` 或按 PID 杀。
7. **验证脚本分链断言**，别把「设计链 poly-Gly」误写成「整个结构 poly-Gly」。
8. **`.trb` 用 `pickle.load`**，不是 `torch.load`。
9. **ProteinMPNN 的 tied 规格是 JSONL 单行**，索引是链内 1-based。
10. **`apply_diff` 前先 `read_file`**，别凭记忆写行号。
11. **`fixed_positions` 只冻结、不改身份**：想让某位变成指定残基，
    必须先改输入 PDB 的残基名，再冻结；单靠 fixed_positions 只会把原残基固定住。
12. **可变长度与 `partial_T` / `provide_seq` 天然冲突**：前者要长度浮动，
    后者硬断言等长。遇到这类需求，把「模板化」下沉到序列阶段而不是骨架阶段。
13. **校验指标先分清硬约束与观测值**：对照组（如 linear）的构造方式决定哪些指标
    只能看不能卡，否则报告永远全红。
14. **`omit_AAs` 是复数、`type=list`**，命令行写 `--omit_AAs C`，不是 `--omit_AA`。
15. **只改名不补侧链是安全的**（针对 ProteinMPNN），因为 MPNN 只读 N/CA/C/O；
    但涉及成键几何判定时，缺 SG/CB 会让指标降级为代理量，必须在报告里声明。
16. **OpenMM 的单位是隐式契约**：`value_in_unit()` 去单位后只用于内部数值计算，
    一旦写文件/调 API，立刻 `* openmm.unit.nanometer` 补回去（§21）。
    自查口径：打开产物量一下 `N–CA` 是不是 1.46 Å。
17. **不要用 `ATOM`/`HETATM` 判断是不是肽链**，看残基名 + 排除表（§22）。
    OpenMM 会把 CYX/SEP/TPO 写成 `HETATM`，Rosetta 写 `ATOM`，校验器要两边都能读。
18. **clash/接触判据只用重原子**，且氢原子名要剥前导数字（`1HB`/`2HG1`）（§23）。
19. **"平台在列表里" ≠ "平台可用"**：唯一可信的判活方式是建一次 `Context`（§27）。
20. **自定义能量差必须在列名或紧邻列写清"是什么、不是什么"**（§28）。
21. **两套力场靠物理目录隔离**，不要靠列名区分（§30）。
22. **追加写日志 + 覆盖写产物**：读取端必须按产物键去重（§31）。
23. **几何判据要用独立脚本从产物文件重算**。本轮三个静默缺陷（§21/§22/§23）
    全部是脚本 12 独立复算才暴露的——重建脚本自己"看起来都正常"。
24. **长批次默认分片**：GPU/OpenCL 的上下文在单进程内会累积到硬上限（§32），
    "49 条成功、第 50 条起全炸"不是数据问题，是进程寿命问题。默认 `--shards`。
25. **失败样本分布本身就是诊断信息**：15 条失败全部集中在**最后两个** stem，
    且每个 stem 都是**从某个 sample 起连续全失败**——这种"按执行顺序截断"的形态
    指向进程级状态，而不是分子几何。
