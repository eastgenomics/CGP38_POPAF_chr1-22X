# CGP38_POPAF_chr1-22X

The scripts that make `CGP38_POPAF_chr1-22X_261119.vcf.gz`, the internal CGP cohort frequency VCF
used as a custom annotation in `eggd_vep` for Atlas filtering (Jira DI-4220).

- **Resource:** `project-JFbb68j4bvGxY9g3P04f3Y8Y:file-JFzJ2bQ41pfz566Qq2J7Z8Q1`
  (index `file-JFzJ2bj41pfYkkYg9G8k7QQx`), md5 `48261e78555425c24d0a8e2ac58147d0`.
- **What it holds:** every Sentieon TNhaplotyper2 call (tumour-only) in 127 CGP samples, one per
  person, on chr1–22 and X (GRCh38, no `chr` prefix).
  - `INFO/AF` is the fraction of samples that carry the variant: AF 0.2 means 20% of the 127 samples.
  - `INFO/AC` is the number of samples that carry it.
  - `INFO/AN` is 127 on every record.
- **Testing and sign-off:** the Confluence page `CGP38_POPAF_chr1-22X_261119.vcf.gz`
  (CUH Bioinformatics Vault, Atlas development and testing). Its test scripts are attached to that page.

No sample data is kept in this repo. The sample list and QC tables are in the DNAnexus project
`004_261104_CGP_pop_AF_GRCh38` (`project-JFbb68j4bvGxY9g3P04f3Y8Y`).

## Contents

| Path | What it does |
|---|---|
| `build/merge_cgp_vcf_af_20261119.sh` | Makes the VCF. It runs inside an app-swiss-army-knife job and takes the 127 source VCFs, the sample list and the GRCh38 genome. For each sample it keeps GT only, splits multi-allelic sites, left-aligns, and sets every call to a haploid `1`. It then merges the samples (non-carriers become `0`), keeps chr1–22 and X, adds AN/AC/NS/AF, sorts, and stops unless AN = 127 on every record. Finally it writes a provenance header line, then bgzips, indexes and writes the md5. |
| `build/build_cgp_popaf_20261207.sh` | Launches that job end to end. It refuses to launch unless the DNAnexus copy of the merge script (`file-JGFz3KQ4bvGz34F9k45K2vpz`) matches `build/merge_cgp_vcf_af_20261119.sh` and the local sample list matches `file-JFzGFJ84bvGz6fv5ZBY418f7`, byte for byte. The release build ran `file-JFzGFJj4bvGjZp8G67P030Pv`, which differs from the git copy only in its header comments. |
| `setup/select_cgp_samples_20261118.py` | Chose the 127 source VCFs. It applies these rules in order: drop controls; drop sample IDs with more than one specimen; drop QC failures (mean target coverage < 150 or PCT_TARGET_BASES_250X < 0.30); drop the second copy of a person found by the DNA identity check; then keep the latest passing copy of each specimen. It writes the sample list, which is the build's input. It needs dxpy, a per-VCF counts table, the identity exclusions table and each run's MultiQC tables, all described on the Confluence page. |

## Inputs

| Input | DNAnexus file |
|---|---|
| Sample list (127 VCFs: name, project, file ID) | `project-JFbb68j4bvGxY9g3P04f3Y8Y:file-JFzGFJ84bvGz6fv5ZBY418f7` (`cgp_popaf_files_to_merge_20261119.txt`) |
| GRCh38 genome | `project-Fkb6Gkj433GVVvj73J7x8KbV:file-Gb757784XGyY3FPvkPQ74K9z` (001_Reference, GIABv3 noChr) |
| app-swiss-army-knife v5.2.1 | `app-JFZ0Kvj9F80zXJGfkFfQfg5J` (bcftools 1.21) |

## Build

```bash
dx download project-JFbb68j4bvGxY9g3P04f3Y8Y:file-JFzGFJ84bvGz6fv5ZBY418f7   # the sample list
bash build/build_cgp_popaf_20261207.sh cgp_popaf_files_to_merge_20261119.txt <destination folder> <job name>
```

The job takes about 50 minutes on `mem1_ssd1_v2_x16` and costs about $0.90. A rebuild's records
are byte-identical to the released file. Only the header lines that record when and where the build
ran differ: the bcftools dates, the temporary work directory and the job ID. Test 6 on the
Confluence page checks this.
