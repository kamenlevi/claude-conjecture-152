#!/usr/bin/env python3
"""
Step 5: Parse GENCODE v44 basic protein-coding genes (GRCh38), compute gene lengths,
identify all convergent gene pairs (+ strand gene followed by - strand gene, 3' ends facing),
and save clean genomic interval tables for downstream hotspot & mechanism tests.
"""
import gzip, re
import pandas as pd

BASE = str(__import__("pathlib").Path(__file__).resolve().parents[1])  # repository root
GTF = f"{BASE}/data/gencode/gencode.v44.basic.annotation.gtf.gz"
AUTOSOMES = {f"chr{i}" for i in range(1, 23)}

genes = []
re_gtype = re.compile(r'gene_type "([^"]+)"')
re_gname = re.compile(r'gene_name "([^"]+)"')
re_gid = re.compile(r'gene_id "([^"]+)"')

with gzip.open(GTF, "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        p = line.split("\t")
        if p[2] != "gene" or p[0] not in AUTOSOMES:
            continue
        m_t = re_gtype.search(p[8])
        if not m_t or m_t.group(1) != "protein_coding":
            continue
        gname = re_gname.search(p[8]).group(1)
        gid = re_gid.search(p[8]).group(1).split(".")[0]
        genes.append({
            "Chr": p[0], "start": int(p[3]), "end": int(p[4]),
            "strand": p[6], "gene_name": gname, "gene_id": gid,
            "length": int(p[4]) - int(p[3]) + 1,
            "three_prime": int(p[4]) if p[6] == "+" else int(p[3]),
            "five_prime": int(p[3]) if p[6] == "+" else int(p[4]),
        })

gdf = pd.DataFrame(genes).sort_values(["Chr", "start", "end"]).reset_index(drop=True)
gdf.to_csv(f"{BASE}/results/gencode_v44_protein_coding.tsv", sep="\t", index=False)
print(f"Parsed {len(gdf)} autosomal protein-coding genes.")

# Find convergent pairs (adjacent non-overlapping or slightly overlapping + followed by - within 100kb)
pairs = []
for chrom, sub in gdf.groupby("Chr"):
    sub = sub.reset_index(drop=True)
    for i in range(len(sub) - 1):
        g1 = sub.loc[i]
        g2 = sub.loc[i + 1]
        if g1["strand"] == "+" and g2["strand"] == "-":
            gap = g2["start"] - g1["end"]  # can be negative if 3' UTRs overlap
            mid = (g1["end"] + g2["start"]) // 2
            pairs.append({
                "Chr": chrom,
                "g1_name": g1["gene_name"], "g1_id": g1["gene_id"], "g1_start": g1["start"], "g1_end": g1["end"], "g1_len": g1["length"],
                "g2_name": g2["gene_name"], "g2_id": g2["gene_id"], "g2_start": g2["start"], "g2_end": g2["end"], "g2_len": g2["length"],
                "gap": gap, "mid": mid,
            })

pdf = pd.DataFrame(pairs)
pdf.to_csv(f"{BASE}/results/gencode_v44_convergent_pairs.tsv", sep="\t", index=False)
print(f"Found {len(pdf)} adjacent convergent gene pairs (gap <= 50kb: {(pdf['gap']<=50000).sum()}, gap <= 10kb: {(pdf['gap']<=10000).sum()}).")
