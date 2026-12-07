# CGP38_POPAF_chr1-22X

Scripts that make and test `CGP38_POPAF_chr1-22X_261119.vcf.gz`, the internal CGP cohort
frequency VCF used as a custom annotation in `eggd_vep` for Atlas filtering (Jira DI-4220).

- **Resource:** `project-JFbb68j4bvGxY9g3P04f3Y8Y:file-JFzJ2bQ41pfz566Qq2J7Z8Q1`
  (index `file-JFzJ2bj41pfYkkYg9G8k7QQx`), md5 `48261e78555425c24d0a8e2ac58147d0`.
- **What it holds:** every Sentieon TNhaplotyper2 call (tumour-only) in 127 CGP samples, one
  per person, chr1–22 and X, GRCh38 without `chr`. `INFO/AF` is the fraction of samples
  that carry the variant (AF 0.2 = 20% of the 127 samples), `INFO/AC` the number of samples,
  `INFO/AN` = 127 on every record.
- **Testing and sign-off:** the Confluence page `CGP38_POPAF_chr1-22X_261119.vcf.gz`
  (CUH Bioinformatics Vault, Atlas development and testing).

No sample data is kept here. Sample lists, QC tables and outputs live in the DNAnexus project
`004_261104_CGP_pop_AF_GRCh38` (`project-JFbb68j4bvGxY9g3P04f3Y8Y`).

## Layout

| Path | Step | What it does |
|---|---|---|
| `setup/vcf_record_counts_20261118.sh` | Set-up 2, 4, 5, 7 | Streams one source VCF and counts calls: total, chrY, in the capture BED, PASS, depth ≥ 99 and VAF ≥ 0.05 |
| `setup/select_cgp_samples_20261118.py` | Set-up 2, 3 | Applies the sample rules in order (controls, replicate sample IDs, QC, DNA identity, latest passing copy) and writes the 127-VCF list |
| `setup/identity_rank_pairs_20261207.py` | Set-up 3 | Ranks every pair of samples by the Jaccard similarity of the common SNPs they carry |
| `setup/identity_confirm_pairs_20261207.sh` | Set-up 3 | Confirms candidate same-person pairs from the raw VCFs (germline-like SNPs) |
| `setup/genotype_tally_20261207.sh` | Set-up 6 | Tallies the genotypes TNhaplotyper2 writes in one source VCF |
| `build/merge_cgp_vcf_af_20261119.sh` | Build | Runs inside the DNAnexus job and makes the VCF from the 127 source VCFs |
| `build/build_cgp_popaf_20261207.sh` | Build, Test 7 | Launches that job end to end; refuses to launch unless the DNAnexus copy of the merge script matches this repo |
| `tests/check_popaf_integrity_20261123.sh` | Tests 1–3 | One pass over every record: AN, genotypes, AC, AF, duplicates |
| `tests/recount_tp53_20261119.sh` | Test 2 | Counts TP53 rs1042522 carriers in the 127 source VCFs |
| `tests/hotspot_popaf_20261119.sh` | Test 6 | Looks up the HMF and TSO500 hotspot lists in the resource, with homopolymer context |
| `tests/compare_popaf_rebuild_20261207.sh` | Test 7 | Compares a fresh build with the released file |

## Rebuild

```bash
dx download project-JFbb68j4bvGxY9g3P04f3Y8Y:file-JFzGFJ84bvGz6fv5ZBY418f7   # the 127-VCF list
bash build/build_cgp_popaf_20261207.sh cgp_popaf_files_to_merge_20261119.txt <destination folder> <job name>
```

Test 7 checks that the records of a rebuild are byte-identical to the released file; the header
differs in the lines that record when and where the build ran.
