# proteinmpnn-stability-pipeline
Automated ProteinMPNN stability redesign &amp; developability QC pipeline (JACS 2024 reproduction &amp; reusable workflow).
# ProteinMPNN Stability Redesign & Automated QC Pipeline

本项目复现了 David Baker 课题组发表于 *JACS* 2024 的经典蛋白质稳定化工作（Sumida et al., *Improving Protein Expression, Stability, and Function with ProteinMPNN*, DOI: `10.1021/jacs.3c10941`），并将整个流程工程化封装为可复用的 **Shell + Python 自动化设计与质检管线**，可直接迁移至疫苗抗原（如病毒融合蛋白）及工业酶的可溶性与热稳定性改造。

## 1. 整体工作流 (Workflow)

```text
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
