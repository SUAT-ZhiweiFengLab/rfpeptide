# GABARAP 环肽基线产物验证报告

- 输入目录: `outputs/smoke`
- 设计数量: 1
- 全部检查通过: **1 / 1**

## 逐设计结果

| 设计 | 结果 | 环肽长度 | 受体长度 | 首尾Cα距离(Å) | 平均pLDDT | 运行(秒) |
|---|---|---|---|---|---|---|
| diffused_binder_cyclic_0 | PASS | 16 | 115 | 3.774 | 0.996 | 28.44 |

## 检查项明细

### diffused_binder_cyclic_0
- PASS `pdb_exists`
- PASS `trb_exists`
- PASS `trb_is_pickle_dict`
- PASS `trb_has_required_keys`
- PASS `ran_on_gpu`
- PASS `plddt_present`
- PASS `cyclic_enabled`
- PASS `cyc_chain_is_a`
- PASS `hotspots_configured`
- PASS `has_2_chains`
- PASS `design_len_in_range`
- PASS `receptor_len_ok`
- PASS `ring_closure_plausible`
- PASS `design_chain_poly_gly`
- PASS `receptor_keeps_real_seq`
