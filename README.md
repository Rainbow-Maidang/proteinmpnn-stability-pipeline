# ProteinMPNN Stability Redesign & Automated QC Pipeline

> 🌐 **Language**: **English** | [简体中文](README.zh-CN.md)  
> 📂 **Computational Protein & Vaccine Design Portfolio (`Rainbow-Maidang`)**: **1. Thermostability Pipeline (Current)** · [2. Epitope Scaffold Design](https://github.com/Rainbow-Maidang/hMPV-Epitope-Scaffold-Design) · [3. 60-mer Nanoparticle Vaccine](https://github.com/Rainbow-Maidang/hMPV-PreF-I53-50-Nanoparticle-Vaccine)

[![Python](https://img.shields.io/badge/Python-3.10+-blue.svg)](https://www.python.org/)
[![ProteinMPNN](https://img.shields.io/badge/ProteinMPNN-Fixed--Backbone-teal.svg)](https://github.com/dauparas/ProteinMPNN)
[![AlphaFold2](https://img.shields.io/badge/AlphaFold2-Single--Sequence-purple.svg)](https://github.com/sokrypton/ColabFold)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

This project reproduces the landmark *JACS* 2024 protein stabilization workflow from the David Baker Lab (Sumida et al., *Improving Protein Expression, Stability, and Function with ProteinMPNN*, DOI: `10.1021/jacs.3c10941`) and packages the entire process into a reusable **Shell + Python automated design & developability QC pipeline** transferable to vaccine antigens and industrial enzymes.

---

## 1. End-to-End Workflow

```text
Crystal Structure (.pdb)
   │
   ▼  [ChimeraX spatial distance analysis + structural curation]
Lock critical functional sites (e.g., 17 heme-binding pocket residues)
   │
   ▼  [scripts/01_run_mpnn_pipeline.sh]
ProteinMPNN / SolubleMPNN batch redesign → Verify 0% fixed-site drift → Split per-sequence FASTAs
   │
   ▼  [ColabFold / AlphaFold2 Single-Sequence Mode]
Strict MSA-free folding self-consistency verification
   │
   ▼  [scripts/03_automated_qc.py]
Automated QC Gate: Cα RMSD + pLDDT + Developability (pI / Net Charge / Free Cys / N-Glyc / Deamidation)
   │
   ▼  [ChimeraX 3D Final Audit]
Active-pocket sidechain clash inspection (Matchmaker) + 3D Molecular Lipophilicity Potential (MLP)
```

---

## 2. Benchmark Results (Human Myoglobin, PDB: `3RGK`)

Fixing the 17 core heme-binding pocket residues (`A: 39, 42, 43, 45, 64, 67, 68, 71, 72, 89, 92, 93, 97, 99, 104, 107, 138`), 60 novel sequences were sampled at temperature `T = 0.1` and evaluated alongside the wild-type control (`3RGK_native`) under AlphaFold2 single-sequence prediction:

### 2.1 Quantitative & Developability Scorecard (Top Candidates vs Wild-Type)

| Design ID | Single-Seq `pLDDT` | Cα `RMSD` (Å) | `pI` | `GRAVY` | Net Charge (pH 7.4) | Free Cys | N-Glyc | Deamidation | QC Status |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `3RGK_native` (WT) | `43.24` | `16.815` | `7.30` | `-0.503` | `-0.1` | `0` | `0` | `0` | Control |
| **`myo_design_45`** | **`90.53`** | **`0.879`** | **`5.52`** | `-0.355` | **`-6.6`** | **`0`** | **`0`** | **`0`** | **PASS** |
| `myo_design_49` | `85.75` | `1.293` | `6.02` | `-0.305` | `-3.6` | `0` | `0` | `0` | Near-miss |
| `myo_design_36` | `86.45` | `1.525` | `5.82` | `-0.161` | `-4.3` | `0` | `0` | `0` | Near-miss |

### 2.2 Filtering Scatter Plot & 3D Structural Verification

| Folding Accuracy (`pLDDT` vs `Cα RMSD`) | 3D Pocket Overlay (`myo_design_45` vs `3RGK`) | 3D Surface Lipophilicity (`MLP`) |
| :---: | :---: | :---: |
| ![Filter Plot](results/myoglobin_filter_plot.png) | ![3D Overlay](results/chimerax_overlay.png) | ![MLP Surface](results/chimerax_mlp_surface.png) |

---

## 3. Key Biophysical Insights

1. **Why did 1D `GRAVY` rise slightly while colloidal solubility actually improved?**
   Although `myo_design_45`'s sequence-averaged `GRAVY` shifted from `-0.503` to `-0.355`, 1D hydropathy cannot distinguish buried core packing from solvent-exposed patches. Combining 3D **MLP surface mapping** and electrostatics revealed:
   - The solvent-accessible surface is overwhelmingly hydrophilic (cyan), with hydrophobicity strictly restricted to the internal heme-binding cavity (stronger hydrophobic core driving thermostability without surface aggregation patches).
   - Wild-type `pI = 7.30` carries nearly zero net charge (`-0.1`) at physiological pH 7.4 (high precipitation risk), whereas `myo_design_45` shifts `pI` to **`5.52`** (net charge **`-6.6`** at pH 7.4), establishing strong intermolecular electrostatic repulsion.
2. **Extensibility**: Built-in `USE_SOLUBLE=1` (SolubleMPNN weights) and `OMIT_CYS=1` (forbid unpaired cysteines) flags enable drop-in transfer to viral vaccine antigens and biologics.

---

## 4. Quick Start

```bash
# 1. Run ProteinMPNN sequence redesign and automated fixed-site verification
bash scripts/01_run_mpnn_pipeline.sh \
    /path/to/ProteinMPNN example_data 3RGK A \
    "39 42 43 45 64 67 68 71 72 89 92 93 97 99 104 107 138" 60 0.1 outputs_3RGK

# 2. Run automated AF2 structural + developability QC and generate plots
python scripts/03_automated_qc.py \
    --ref_pdb example_data/3RGK.pdb \
    --af2_dir /path/to/af2_outputs \
    --fasta_dir outputs_3RGK/af2_split_fastas \
    --out_dir results
```

---

## Author

**Weng Zhitao (`Rainbow-Maidang`)** — Computational Vaccine & Protein Design Portfolio.
