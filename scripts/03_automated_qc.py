"""
自动化结构与成药性质检脚本（Automated QC）：
1. 批量将 AlphaFold2 预测结构与参考晶体结构叠合，计算 Cα RMSD 和平均 pLDDT；
2. 自动扫描成药性指标：pI、GRAVY、净电荷、游离半胱氨酸、N-糖基化、脱酰胺位点；
3. 按硬性安检标准打上 PASS_QC 标签，自动把达标蛋白的 .pdb 复制到 passed_designs/；
4. 自动输出完整评估表 qc_report.csv 和论文级筛选散点图。
"""
import argparse
import glob
import os
import re
import shutil
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from Bio.PDB import PDBParser, Superimposer
from Bio.SeqUtils.ProtParam import ProteinAnalysis


def get_ca_atoms(pdb_file, chain_id="A"):
    parser = PDBParser(QUIET=True)
    struct = parser.get_structure("p", pdb_file)
    model = next(struct.get_models())
    chain = model[chain_id] if chain_id in model else next(model.get_chains())
    return [res["CA"] for res in chain if res.id[0] == " " and "CA" in res]


def main():
    parser = argparse.ArgumentParser(description="AF2 结构评估 + 企业级成药性自动化质检")
    parser.add_argument("--ref_pdb", required=True, help="参考天然晶体 PDB 路径（如 example_data/3RGK.pdb）")
    parser.add_argument("--af2_dir", required=True, help="ColabFold/AF2 输出目录")
    parser.add_argument("--fasta_dir", required=True, help="拆分后的单条 FASTA 目录")
    parser.add_argument("--out_dir", required=True, help="质检报告与筛选图输出目录")
    parser.add_argument("--native_id", default="3RGK_native", help="野生型对照的序列 ID")
    parser.add_argument("--min_plddt", type=float, default=85.0, help="pLDDT 及格线")
    parser.add_argument("--max_rmsd", type=float, default=1.0, help="Cα RMSD 及格线 (Å)")
    parser.add_argument("--max_cys", type=int, default=0, help="允许的最大半胱氨酸数")
    args = parser.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    passed_dir = os.path.join(args.out_dir, "passed_designs")
    os.makedirs(passed_dir, exist_ok=True)

    ref_ca = get_ca_atoms(args.ref_pdb, "A")
    pdb_files = sorted(glob.glob(os.path.join(args.af2_dir, "*_unrelaxed_rank_001_*.pdb")))
    sup = Superimposer()

    rows = []
    for f in pdb_files:
        name = os.path.basename(f).split("_unrelaxed_rank_001")[0]
        pred_ca = get_ca_atoms(f)
        if len(pred_ca) != len(ref_ca):
            continue

        sup.set_atoms(ref_ca, pred_ca)
        rmsd = round(float(sup.rms), 3)
        plddt = round(float(np.mean([a.get_bfactor() for a in pred_ca])), 2)

        # 读取序列计算成药性指标
        fa_file = os.path.join(args.fasta_dir, f"{name}.fasta")
        with open(fa_file) as sf:
            seq = [l.strip() for l in sf if l.strip() and not l.startswith(">")][0]
        pa = ProteinAnalysis(seq)

        pi_val = round(pa.isoelectric_point(), 2)
        gravy_val = round(pa.gravy(), 3)
        net_chg = round(pa.charge_at_pH(7.4), 1)
        cys_n = seq.count("C")
        nglyc_n = len(re.findall(r"N[^P][ST]", seq))
        deam_n = len(re.findall(r"N[GS]", seq))

        # 自动化安检门：折叠精度达标 + 无修饰/Cys雷区 + 避开 pH 7.4 等电点沉淀区
        pass_struct = (plddt >= args.min_plddt) and (rmsd <= args.max_rmsd)
        pass_dev = (cys_n <= args.max_cys) and (nglyc_n == 0) and (deam_n == 0) and not (7.0 <= pi_val <= 7.6)
        pass_all = pass_struct and pass_dev and (name != args.native_id)

        if pass_all:
            shutil.copy(f, os.path.join(passed_dir, os.path.basename(f)))

        rows.append({
            "design_id": name, "pLDDT": plddt, "Ca_RMSD": rmsd,
            "pI": pi_val, "GRAVY": gravy_val, "NetCharge_pH7.4": net_chg,
            "Cys": cys_n, "N_Glyc": nglyc_n, "Deamidation": deam_n,
            "PASS_ALL_QC": pass_all
        })

    df = pd.DataFrame(rows).sort_values(["Ca_RMSD", "pLDDT"], ascending=[True, False])
    df.to_csv(os.path.join(args.out_dir, "qc_report.csv"), index=False)

    # 绘制筛选散点图
    passed = df[df["PASS_ALL_QC"]]
    native = df[df["design_id"] == args.native_id]
    designs = df[df["design_id"] != args.native_id]

    plt.figure(figsize=(6.5, 5), dpi=150)
    plt.scatter(designs["Ca_RMSD"], designs["pLDDT"], c="lightgray", edgecolors="gray", s=50, label="ProteinMPNN Designs")
    plt.scatter(passed["Ca_RMSD"], passed["pLDDT"], c="#1f77b4", edgecolors="navy", s=65, label=f"Passed All QC (n={len(passed)})")
    if len(native):
        plt.scatter(native["Ca_RMSD"], native["pLDDT"], c="red", marker="*", s=220, zorder=5, label=f"Native ({args.native_id})")
    plt.axvline(args.max_rmsd, color="green", linestyle="--", alpha=0.7)
    plt.axhline(args.min_plddt, color="green", linestyle="--", alpha=0.7)
    plt.xlabel("Cα RMSD to Reference (Å)", fontsize=12)
    plt.ylabel("AlphaFold2 Single-Sequence pLDDT", fontsize=12)
    plt.title("Protein Stability Redesign & Automated QC", fontsize=13)
    plt.legend()
    plt.grid(alpha=0.25)
    plt.tight_layout()
    plt.savefig(os.path.join(args.out_dir, "filter_plot.png"), dpi=300)

    print(f"=== 自动化质检完成！共评估 {len(df)} 个蛋白，全部通关 {len(passed)} 个 ===")
    print(f"达标结构已自动归档至: {passed_dir}")
    print(df.head(6).to_string(index=False))


if __name__ == "__main__":
    main()