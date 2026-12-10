"""
自动核对 ProteinMPNN 输出的所有序列：
1. 检查锁定的功能位点是否 100% 未突变；
2. 生成按 score 排序的汇总表 mpnn_summary.csv；
3. 自动拆分为单条独立 .fasta（直接适配 ColabFold 批量预测，避免只读第一条的坑）。
"""
import argparse
import os
import re
import pandas as pd


def main():
    parser = argparse.ArgumentParser(description="ProteinMPNN 输出序列质检与格式清洗")
    parser.add_argument("--fa_path", required=True, help="ProteinMPNN 输出的 .fa 文件路径")
    parser.add_argument("--pdb_name", required=True, help="蛋白名称前缀（如 3RGK）")
    parser.add_argument("--fixed_pos", required=True, help="空格分隔的固定位点编号")
    parser.add_argument("--out_dir", required=True, help="输出目录")
    args = parser.parse_args()

    fixed_list = [int(x) for x in args.fixed_pos.strip().split()]

    with open(args.fa_path) as f:
        lines = [line.strip() for line in f if line.strip()]

    native_seq = lines[1].replace("/", "")
    records = []
    failed_count = 0

    for i in range(2, len(lines), 2):
        header, seq = lines[i], lines[i + 1].replace("/", "")
        sample = int(re.search(r"sample=(\d+)", header).group(1))
        score = float(re.search(r"(?<![a-z_])score=([0-9.]+)", header).group(1))
        recovery = float(re.search(r"seq_recovery=([0-9.]+)", header).group(1))

        mismatches = [p for p in fixed_list if seq[p - 1] != native_seq[p - 1]]
        intact = len(mismatches) == 0
        if not intact:
            failed_count += 1

        records.append({
            "design_id": f"{args.pdb_name}_design_{sample:02d}",
            "score": score,
            "seq_recovery": recovery,
            "fixed_sites_intact": intact,
            "sequence": seq
        })

    df = pd.DataFrame(records).sort_values("score")
    df.to_csv(os.path.join(args.out_dir, "mpnn_summary.csv"), index=False)

    # 拆分为独立单序列 fasta（含野生型对照）
    split_dir = os.path.join(args.out_dir, "af2_split_fastas")
    os.makedirs(split_dir, exist_ok=True)
    with open(os.path.join(split_dir, f"{args.pdb_name}_native.fasta"), "w") as out:
        out.write(f">{args.pdb_name}_native\n{native_seq}\n")
    for _, row in df.iterrows():
        with open(os.path.join(split_dir, f"{row['design_id']}.fasta"), "w") as out:
            out.write(f">{row['design_id']}\n{row['sequence']}\n")

    print(f"[序列质检完成] 总设计数: {len(df)} | 固定位点违例数: {failed_count}")
    print(f"[相似度范围] {df['seq_recovery'].min()*100:.1f}% ~ {df['seq_recovery'].max()*100:.1f}%")
    print(f"[独立 FASTA 已生成] {split_dir} (共 {len(df) + 1} 个文件)")


if __name__ == "__main__":
    main()