# O0 · 数据质控与样本流程表（33 癌种）

> 配套机器表：`O0_qc_flow.tsv`；生成脚本 `code/pancan_09_meta.py`；数据全部来自已冻结输入（`data/freeze/`）。

## 流程总览（以 COAD 为例，其余见 tsv）

```
Toil 肿瘤样本 288 → 甲基化矩阵∩表达∩纯度 配对 270 → 15,200 个甲基化∩表达基因
→ A1(肿瘤M中位≥0.3): 5,354 → +A2(ΔM≥0.2): 744 → +A4/A5: 229 → +A3(ρ≤−0.2,FDR≤0.05): 177 HMS基因
→ 模块C（n≥30完整样本）: 174 → S_c=+0.134，置换P=0.0929 → 模块D五判据: 0 补偿基因
```

## 关键执行记录（如实说明）

1. **样本门槛（方案§3）**：OV 因泛癌甲基化白名单矩阵仅含 9 个 OV 样本（配对 n=9<30）整体剔除；THCA（pass_A1A2=2）与 UVM（无表达正常参照）HMS=0，图表中标注 NA。
2. **正常对照分级（§1.4 忠实实现）**：A2 的甲基化参照只能用 TCGA 癌旁（GTEx 无甲基化数据）——甲基化矩阵内癌旁 ≥10 直接用；0<n<10 标记"低癌旁数"（CESC 3、GBM 1、SKCM 1、PAAD 4、PCPG 3、LUSC 8、READ 2、THYM 2、CHOL 9）；n=0 时按 Tier-2w 条款用肿瘤 M 下四分位作组内参照并标记"参照降级"（ACC/DLBC/LAML/LGG/MESO/SARC/TGCT/UCS/KICH/STAD）。A4 的表达参照按 Tier 表：Tier-1 癌旁、Tier-1b 癌旁+GTEx、Tier-2/LAML GTEx、UVM 不可评估。
3. **纯度（§1.5）**：CPE 为主、ABSOLUTE 为备——ESCA/STAD/DLBC/LAML 等以 GDC ABSOLUTE 值替代（曾因此出现配对=0 的执行 bug，已修复并重跑）。
4. **S_c 的不确定度**：方案冻结了 DL meta 公式但未指定 S_c 的 SE 来源；执行层采用基因层 bootstrap（2,000 次，种子 42）估计 SE 与 95%CI，meta 权重=1/SE²（与 H2 回归权重一致）。
5. **LAML**：按 §1.4 特殊标记保留在全癌种汇总（meta k=30），并做剔除敏感性（k=29：d_re=−0.004 vs 全量 −0.012，结论不变）。
6. **补偿基因**：全 33 癌种共 2 个——KIRP: NOTCH3、LGG: CA5B（模块D 五判据全过）。
