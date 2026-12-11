#!/usr/bin/env python3

import csv
import sys
from collections import Counter, defaultdict


def load_loci(loci_csv):
    by_chr = defaultdict(list)
    with open(loci_csv, encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            by_chr[row["chromosome"]].append({
                "locus_id": row["locus_id"],
                "start": int(row["start"]),
                "category": row["erosion_category"],
            })
    for ch in by_chr:
        by_chr[ch].sort(key=lambda x: x["start"])
    return by_chr


def load_loss_profiles(states_csv):
    lost = defaultdict(list)
    with open(states_csv, encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            if row["state"] == "Sequence loss":
                lost[row["locus_id"]].append(row["strain"])
    return {loc: tuple(sorted(st)) for loc, st in lost.items()}


def group_contiguous(loci, target_categories, loss_profiles=None):
    blocks, cur, prev_prof = [], [], None
    for x in loci:
        if x["category"] in target_categories:
            prof = loss_profiles.get(x["locus_id"], ()) if loss_profiles is not None else None
            if cur and loss_profiles is not None and prof != prev_prof:
                blocks.append(cur)
                cur = []
            cur.append(x)
            prev_prof = prof
        elif cur:
            blocks.append(cur)
            cur, prev_prof = [], None
    if cur:
        blocks.append(cur)
    return blocks


def summarize_blocks(blocks, cat_a, cat_b):
    total_a = sum(1 for b in blocks for x in b if x["category"] == cat_a)
    total_b = sum(1 for b in blocks for x in b if x["category"] == cat_b)
    coloc = [b for b in blocks if {x["category"] for x in b} == {cat_a, cat_b}]
    in_a = sum(1 for b in coloc for x in b if x["category"] == cat_a)
    in_b = sum(1 for b in coloc for x in b if x["category"] == cat_b)
    return len(blocks), len(coloc), in_a, total_a, in_b, total_b


def main():
    if len(sys.argv) < 3:
        sys.exit("Usage: python chromosomal_clustering.py <reference_loci.csv> <gene_states.csv>")

    by_chr = load_loci(sys.argv[1])
    loss_profiles = load_loss_profiles(sys.argv[2])

    cat_fixed_loss = "Species-fixed regional sequence loss"
    cat_loss_only = "Regional sequence loss-only"
    cat_mixed = "Mixed regional sequence loss and ORF modification"
    target = {cat_loss_only, cat_mixed}

    for ch, loci in sorted(by_chr.items()):
        counts = Counter(x["category"] for x in loci)
        n = len(loci)
        print(f"{ch} (n={n})")
        for cat, cnt in sorted(counts.items()):
            print(f"  {cat}\t{cnt}\t{100.0 * cnt / n:.1f}%")

    pos_blocks, seg_blocks = [], []
    for ch in sorted(by_chr):
        present = [x for x in by_chr[ch] if x["category"] != cat_fixed_loss]
        pos_blocks.extend(group_contiguous(present, target))
        seg_blocks.extend(group_contiguous(present, target, loss_profiles))

    for name, blocks in (("position_contiguous", pos_blocks), ("same_strain_segments", seg_blocks)):
        n_blk, n_col, in_a, tot_a, in_b, tot_b = summarize_blocks(blocks, cat_loss_only, cat_mixed)
        print(f"{name}\tblocks={n_blk}\tcolocalized={n_col}\tloss_only={in_a}/{tot_a} ({100.0*in_a/tot_a:.1f}%)\tmixed={in_b}/{tot_b} ({100.0*in_b/tot_b:.1f}%)")


if __name__ == "__main__":
    main()
