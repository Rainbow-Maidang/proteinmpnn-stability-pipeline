# ProteinMPNN Stability Redesign & Automated QC Pipeline

> 🌐 **语言切换**：[English](README.md) | **简体中文**  
> 📂 **计算蛋白与疫苗设计作品集（`Rainbow-Maidang`）**：**1. 蛋白热稳定性改造管线（当前）** · [2. 病毒表位从头支架设计](https://github.com/Rainbow-Maidang/hMPV-Epitope-Scaffold-Design) · [3. 60 聚体纳米颗粒疫苗设计](https://github.com/Rainbow-Maidang/hMPV-PreF-I53-50-Nanoparticle-Vaccine)


本项目复现了 David Baker 课题组发表于 *JACS* 2024 的经典蛋白质稳定化工作（Sumida et al., *Improving Protein Expression, Stability, and Function with ProteinMPNN*, DOI: `10.1021/jacs.3c10941`），并将整个流程工程化封装为可复用的 **Shell + Python 自动化设计与质检管线**，可直接迁移至疫苗抗原（如病毒融合蛋白）及工业酶的可溶性与热稳定性改造。

## 1. 整体工作流 (Workflow)

    原始晶体结构 (.pdb)
       │
       ▼  [ChimeraX 空间距离分析 + 文献/结构直觉微调]
    锁定关键功能位点 (如血红素结合口袋 17 个残基)
       │
       ▼  [scripts/01_run_mpnn_pipeline.sh]
    ProteinMPNN / SolubleMPNN 批量序列重设计 → 自动核对固定位点未突变 → 拆分单序列 FASTA
       │
       ▼  [ColabFold / AlphaFold2 Single-Sequence 模式]
    无进化信息 (MSA-free) 严苛折叠自洽性回测
       │
       ▼  [scripts/03_automated_qc.py]
    自动化安检门：Cα RMSD + pLDDT + 成药性扫描 (pI/净电荷/Cys/糖基化/脱酰胺) → 自动归档达标结构
       │
       ▼  [ChimeraX 3D 终审]
    活性口袋侧链碰撞检查 (Matchmaker) + 3D 表面亲疏水势体检 (MLP)

## 2. 复现结果展示 (Human Myoglobin, PDB: `3RGK`)

固定血红素（Heme）结合口袋核心 17 个残基（`A: 39, 42, 43, 45, 64, 67, 68, 71, 72, 89, 92, 93, 97, 99, 104, 107, 138`），采样温度 `T = 0.1` 生成 60 条新序列，并与野生型对照（`3RGK_native`）共同进行 AlphaFold2 单序列预测评估：

### 2.1 量化评估与企业级成药性体检 (Top 候选 vs 野生型)

| Design ID | Single-Seq pLDDT | Cα RMSD (Å) | pI | GRAVY | Net Charge (pH 7.4) | Free Cys | N-Glyc | Deamidation | QC Status |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `3RGK_native` (WT) | 43.24 | 16.815 | 7.30 | -0.503 | -0.1 | 0 | 0 | 0 | Control |
| **`myo_design_45`** | **90.53** | **0.879** | **5.52** | -0.355 | **-6.6** | **0** | **0** | **0** | **PASS** |
| `myo_design_49` | 85.75 | 1.293 | 6.02 | -0.305 | -3.6 | 0 | 0 | 0 | Near-miss |
| `myo_design_36` | 86.45 | 1.525 | 5.82 | -0.161 | -4.3 | 0 | 0 | 0 | Near-miss |

### 2.2 筛选散点图与三维结构验证

| 折叠精度筛选散点图 (`pLDDT` vs `Cα RMSD`) | 3D 口袋叠合验证 (`myo_design_45` vs `3RGK`) | 3D 表面亲疏水势体检 (`MLP`) |
| :---: | :---: | :---: |
| ![Filter Plot](results/myoglobin_filter_plot.png) | ![3D Overlay](results/chimerax_overlay.png) | ![MLP Surface](results/chimerax_mlp_surface.png) |

## 3. 核心洞察与工程反思 (Key Takeaways)

1. **为什么 1D `GRAVY` 略微上升但更不易沉淀？**
   `myo_design_45` 全序列平均疏水性 `GRAVY` 由 `-0.503` 变为 `-0.355`，但 1D 指标无法区分疏水残基位于蛋白内部核心还是暴露于表面。结合三维 **MLP 表面亲疏水图** 与理化性质分析发现：
   * 表面呈现大片亲水青色区域，疏水区仅集中在结合血红素所必需的内部凹槽口袋，无异常表面疏水斑块；
   * 野生型 `pI = 7.30`（在生理 pH 7.4 下净电荷仅 `-0.1`，极易聚集沉淀），而 `myo_design_45` 将 `pI` 优化至 `5.52`（pH 7.4 下带 `-6.6` 强负电），分子间静电排斥力显著增强，极大降低聚沉风险。
2. **可拓展性**：管线脚本已预留 `USE_SOLUBLE=1`（调用 SolubleMPNN 权重）与 `OMIT_CYS=1`（禁用半胱氨酸防止错配二硫键）参数开关，可直接用于病毒疫苗抗原的可溶性与热稳定性改造。

## 4. 快速开始 (Quick Start)

    # 1. 运行 ProteinMPNN 序列生成与自动清洗管线
    bash scripts/01_run_mpnn_pipeline.sh \
        /path/to/ProteinMPNN example_data 3RGK A \
        "39 42 43 45 64 67 68 71 72 89 92 93 97 99 104 107 138" 60 0.1 outputs_3RGK

    # 2. 对 ColabFold/AF2 输出结果执行自动化质检、筛选归档与画图
    python scripts/03_automated_qc.py \
        --ref_pdb example_data/3RGK.pdb \
        --af2_dir /path/to/af2_outputs \
        --fasta_dir outputs_3RGK/af2_split_fastas \
        --out_dir results
