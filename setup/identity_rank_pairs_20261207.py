#!/usr/bin/env python3
"""Set-up 3: rank every pair of samples by how alike their germline SNPs are.

Reads, on stdin, the output of
  bcftools query -H -f '[%GT\t]\n'
on common SNPs (carried by 20-80% of samples) of a merged cohort VCF. A sample
"carries" a site when its genotype contains a 1. For each pair of samples it prints
the Jaccard similarity of the sets of sites they carry (shared / either), highest first.

Output columns: similarity, sample_id_a, specimen_a, panel_a, sample_id_b, specimen_b, panel_b
Sample names look like <sample_id>-<specimen>-<panel>-...
"""
import sys

import numpy as np

header = sys.stdin.readline().rstrip("\n").split("\t")
names = [h.split("]", 1)[1].rsplit(":GT", 1)[0] for h in header if h]
rows = []
for line in sys.stdin:
    gts = line.rstrip("\n").rstrip("\t").split("\t")
    rows.append(np.fromiter(("1" in g for g in gts), dtype=np.uint8, count=len(names)))
carried = np.vstack(rows).astype(np.float32)          # sites x samples
shared = carried.T @ carried                          # samples x samples
per_sample = np.diag(shared)
either = per_sample[:, None] + per_sample[None, :] - shared
jaccard = shared / either

ids = [n.split("-") for n in names]
out = []
for i in range(len(names)):
    for j in range(i + 1, len(names)):
        out.append((jaccard[i, j], i, j))
out.sort(key=lambda t: -t[0])
print("similarity\tsample_id_a\tspecimen_a\tpanel_a\tsample_id_b\tspecimen_b\tpanel_b")
for s, i, j in out:
    print(f"{s:.4f}\t{ids[i][0]}\t{ids[i][1]}\t{ids[i][2]}\t{ids[j][0]}\t{ids[j][1]}\t{ids[j][2]}")
sys.stderr.write(f"sites: {len(rows)}; samples: {len(names)}; pairs: {len(out)}\n")
