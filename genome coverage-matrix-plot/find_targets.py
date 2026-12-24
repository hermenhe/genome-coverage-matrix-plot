import os
import argparse
import csv
from pathlib import Path
from plot_matrix import plot_matrix
from collections import defaultdict
from itertools import product
import numpy as np
import pandas as pd




def read_genome(fasta: str) -> str:
    records, seq = [], []
    with open(fasta, encoding="utf-8-sig") as f:
        for line in f:
            if line.startswith(">"):
                if seq:
                    records.append("".join(seq))
                    seq = []
            else:
                seq.append(line.strip().upper())
    if seq:
        records.append("".join(seq))
    if not records:
        raise ValueError("No sequence found in FASTA.")
    return records

def scan_genome(genome: str, window_len: int = 23):
    stats = defaultdict(lambda: {"count": 0, "nnns": set()})

    def has_quad(s):
        for i in range(len(s) - 3):
            if s[i] == s[i+1] == s[i+2] == s[i+3]:
                return True
        return False

    for record in genome:
        for i in range(len(record) - window_len + 1):
            w = record[i:i+window_len]
            nnn, core = w[:3], w[3:]
            if any(b not in "ACGT" for b in w) or has_quad(core):
                continue
            stats[core]["count"] += 1
            stats[core]["nnns"].add(nnn)
    return stats

def greedy_cover(stats: dict, exclude: set | None = None, max_seq: int = 20):
    if exclude is None:
        exclude = set()
    all_nnn = set(["".join(p) for p in product("ACGT", repeat=3)])  
    remain = all_nnn.copy()
    selected = []
    pool = {k: v for k, v in stats.items() if k not in exclude and v["nnns"]}
    while remain and pool and len(selected) < max_seq:
        best_k, best_cov, best_score = None, set(), -1
        for k, data in pool.items():
            cov = data["nnns"] & remain
            score = len(cov)
            if score > best_score or (score == best_score and score > 0 and
                                      data["count"] > pool[best_k]["count"]):
                best_k, best_cov, best_score = k, cov, score
        if best_k is None or best_score == 0:
            break
        selected.append(best_k)
        remain -= best_cov
        del pool[best_k]
    return selected, all_nnn - remain

def generate_two_sets(stats: dict):
    set1, covered1 = greedy_cover(stats)
    set2, covered2 = greedy_cover(stats, exclude=set(set1))
    return set1, set2, covered1, covered2

def write_excel(set1, set2, stats, filename="crispr_nnn20_sets.xlsx"):
    def build_df(sset, name):
        rows = []
        for seq in sset:
            data = stats[seq]
            for nnn in sorted(data["nnns"]):
                rows.append({"set": name,
                             "NNN": nnn,
                             "20mer": seq,
                             "count": data["count"],
                             "NNN-20mer": f"{nnn}-{seq}"})   
        return pd.DataFrame(rows)

    df1 = build_df(set1, "Set1")
    df2 = build_df(set2, "Set2")
    summary = []
    for name, sset in [("Set1", set1), ("Set2", set2)]:
        total_nnn = set()
        total_count = 0
        for seq in sset:
            total_count += stats[seq]["count"]
            total_nnn |= stats[seq]["nnns"]
        summary.append({"set": name, "num_seqs": len(sset),
                        "num_covered_nnn": len(total_nnn),
                        "total_windows": total_count})
    df_sum = pd.DataFrame(summary)

    with pd.ExcelWriter(filename, engine="openpyxl") as writer:
        df1.to_excel(writer, sheet_name="Set1_detail", index=False)
        df2.to_excel(writer, sheet_name="Set2_detail", index=False)
        df_sum.to_excel(writer, sheet_name="summary", index=False)


def main():
    parser = argparse.ArgumentParser(description="Scan a FASTA for 5-prime NNN-20mer coverage.")
    parser.add_argument("fasta", type=Path)
    parser.add_argument("--output", type=Path, default=Path("results"))
    parser.add_argument("--max-sequences", type=int, default=20)
    args = parser.parse_args()
    if args.max_sequences < 1:
        parser.error("--max-sequences must be positive")
    if not args.fasta.is_file():
        parser.error("FASTA file does not exist")
    args.output.mkdir(parents=True, exist_ok=True)
    stats = scan_genome(read_genome(args.fasta))
    set1, cov1 = greedy_cover(stats, max_seq=args.max_sequences)
    set2, cov2 = greedy_cover(stats, exclude=set(set1), max_seq=args.max_sequences)
    write_excel(set1, set2, stats, str(args.output / "crispr_nnn20_sets.xlsx"))
    columns = ["".join(p) for p in product("ACGT", repeat=3)]
    for index, (seqs, covered) in enumerate([(set1,cov1),(set2,cov2)], 1):
        path = args.output / f"Set{index}_matrix.csv"
        with path.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["Sequence"] + columns)
            for j, seq in enumerate(seqs, 1):
                writer.writerow([f"Seq{j}"] + [int(c in stats[seq]["nnns"]) for c in columns])
        if seqs:
            plot_matrix(path, args.output / f"Set{index}_coverage.png",
                        f"Set {index} coverage ({len(seqs)} sequences)")
        missing = sorted(set(columns) - covered)
        print(f"Set {index}: {len(seqs)} sequences, {len(covered)}/64 combinations covered")
        if missing:
            print("Missing:", ", ".join(missing))

if __name__ == "__main__":
    main()
