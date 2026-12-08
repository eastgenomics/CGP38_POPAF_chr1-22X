#!/usr/bin/env python3
"""Select the TNhaplotyper2 VCFs for the CGP38 PopAF VCF (DI-4220).

Every VCF gets a decision, a reason and the QC columns the testing page shows.

Rules, applied in order:
  1. Drop control specimens (specimen ID contains 'Q').
  2. Drop every VCF of a sample ID that has more than one specimen ID.
  3. Drop a VCF that fails QC: MEAN_TARGET_COVERAGE < MIN_MEAN_COV or
     PCT_TARGET_BASES_250X < MIN_PCT_250X (Picard HsMetrics, that run's MultiQC).
  4. Drop specimens listed in IDENTITY_FILE (same person as another included
     specimen). Skipped when the file does not exist.
  5. Keep one VCF per specimen: the passing copy from the latest run.

Report-only columns (not rules unless MAX_FREEMIX / MAX_ABS_Z are set):
  freemix (verifyBAMID), sex_check_matched, record counts from
  COUNTS_FILE and a robust z-score of the in-BED,
  DP >= 99 and VAF >= 0.05 record count.

Environment: SELECT_DATE (output name suffix), IDENTITY_FILE, COUNTS_FILE (per-VCF
counts table: project, file, vcf_name, total, chrY, in_bed, in_bed_pass,
in_bed_dp99_vaf05, in_bed_dp99_vaf05_pass, in_bed_chrY), MULTIQC_DIR (each run's
<project>_multiqc_verifybamid.txt and <project>_multiqc_sex_check_table.txt).

Writes (in the working directory):
  cgp_popaf_sample_qc_<DATE>.tsv        one row per VCF, decision and reason
  cgp_popaf_files_to_merge_<DATE>.txt   <name>\t<project>\t<file>
  cgp_popaf_qc_sweep_<DATE>.tsv         included count per QC threshold pair
"""
import csv
import os
import statistics
import sys

import dxpy

DATE = os.environ.get("SELECT_DATE", "20261118")
IDENTITY_FILE = os.environ.get("IDENTITY_FILE", "identity_exclusions_20261118.tsv")
COUNTS_FILE = os.environ.get("COUNTS_FILE", "vcf_record_counts_20261118.tsv")
MULTIQC_DIR = os.environ.get("MULTIQC_DIR", "multiqc_20261118")

PROJECTS = [  # the four UMI-masked CGP projects, oldest run first
    ("0734", "project-JFGyVy04q4YPkj39QvFF3BBj"),
    ("0786", "project-JFGyXP04J4q6PYkqFJZJZFY2"),
    ("0797", "project-JFGyXv84pVZ8YZ55gpJ2J85B"),
    ("0811", "project-JFGyY9Q4v2gzkj39QvFF3FV8"),
]
VCF_SUFFIX = "_markdup_recalibrated_tnhaplotyper2.vcf.gz"
MIN_MEAN_COV = 150
MIN_PCT_250X = 0.30
MAX_FREEMIX = None   # report only
MAX_ABS_Z = None     # report only
SWEEP_COV = [100, 150, 200]
SWEEP_PCT = [0.20, 0.30, 0.40]


def read_table(path, key):
    with open(path) as fh:
        return {r[key]: r for r in csv.DictReader(fh, delimiter="\t")}


def find_one(project, name):
    hits = list(dxpy.find_data_objects(
        classname="file", project=project, name=name, describe=True))
    if len(hits) != 1:
        sys.exit(f"Expected 1 {name} in {project}, found {len(hits)}")
    return hits[0]


def read_hsmetrics(project):
    hit = find_one(project, "multiqc_picard_HsMetrics.txt")
    with dxpy.open_dxfile(hit["id"], project=project) as fh:
        rows = list(csv.DictReader(fh.read().splitlines(), delimiter="\t"))
    return {r["Sample"]: r for r in rows}, hit["id"]


def load_records():
    counts = read_table(COUNTS_FILE, "file")
    records = []
    for order, (run, project) in enumerate(PROJECTS):
        project_name = dxpy.describe(project)["name"]
        metrics, hs_id = read_hsmetrics(project)
        vbid = read_table(f"{MULTIQC_DIR}/{project}_multiqc_verifybamid.txt", "Sample")
        sexc = read_table(f"{MULTIQC_DIR}/{project}_multiqc_sex_check_table.txt", "Sample")
        for vcf in dxpy.find_data_objects(
                classname="file", project=project, name="*" + VCF_SUFFIX,
                name_mode="glob", describe=True):
            name = vcf["describe"]["name"]
            sample = name[: -len(VCF_SUFFIX)]
            f = sample.split("-")
            if sample not in metrics:
                sys.exit(f"No HsMetrics row for {sample} in {project}")
            c = counts[vcf["id"]]
            records.append({
                "run": run, "run_order": order, "project": project,
                "project_name": project_name, "file": vcf["id"], "vcf_name": name,
                "sample": sample, "sample_id": f[0], "specimen": f[1], "panel": f[2],
                "mean_target_coverage": float(metrics[sample]["MEAN_TARGET_COVERAGE"]),
                "pct_target_bases_250x": float(metrics[sample]["PCT_TARGET_BASES_250X"]),
                "freemix": float(vbid[sample]["FREEMIX"]),
                "sex_check_matched": sexc.get(sample, {}).get("matched", "NA"),
                "records_total": int(c["total"]), "records_in_bed": int(c["in_bed"]),
                "records_in_bed_dp99_vaf05": int(c["in_bed_dp99_vaf05"]),
                "hsmetrics_file": hs_id,
            })
    vals = [r["records_in_bed_dp99_vaf05"] for r in records]
    med = statistics.median(vals)
    mad = statistics.median(abs(v - med) for v in vals) * 1.4826
    for r in records:
        r["count_robust_z"] = round((r["records_in_bed_dp99_vaf05"] - med) / mad, 2)
    return records


def select(records, min_cov, min_pct, identity):
    specimens_per_id = {}
    for r in records:
        if "Q" not in r["specimen"]:
            specimens_per_id.setdefault(r["sample_id"], set()).add(r["specimen"])
    replicate_ids = {k for k, v in specimens_per_id.items() if len(v) > 1}
    out = []
    for r in records:
        r = dict(r)
        if "Q" in r["specimen"]:
            d = ("excluded", "control specimen")
        elif r["sample_id"] in replicate_ids:
            d = ("excluded", "replicate specimens of one sample ID")
        elif r["mean_target_coverage"] < min_cov or r["pct_target_bases_250x"] < min_pct:
            d = ("excluded", f"QC fail (mean cov < {min_cov} or PCT_250X < {min_pct})")
        elif MAX_FREEMIX is not None and r["freemix"] > MAX_FREEMIX:
            d = ("excluded", f"FREEMIX > {MAX_FREEMIX}")
        elif MAX_ABS_Z is not None and abs(r["count_robust_z"]) > MAX_ABS_Z:
            d = ("excluded", f"variant-count outlier (|z| > {MAX_ABS_Z})")
        elif r["specimen"] in identity:
            d = ("excluded", f"same person as {identity[r['specimen']]} (DNA identity)")
        else:
            d = ("pass", "")
        r["decision"], r["reason"] = d
        out.append(r)
    by_specimen = {}
    for r in out:
        if r["decision"] == "pass":
            by_specimen.setdefault(r["specimen"], []).append(r)
    for copies in by_specimen.values():
        copies.sort(key=lambda r: r["run_order"], reverse=True)
        keep = copies[0]
        if sum(c["run"] == keep["run"] for c in copies) > 1:
            sys.exit(f"Specimen {keep['specimen']} has >1 passing VCF in run {keep['run']}")
        keep["decision"], keep["reason"] = "included", ""
        for dup in copies[1:]:
            dup["decision"], dup["reason"] = "excluded", f"duplicate (kept run {keep['run']} copy)"
    return out


def main():
    # 1. Specimens to drop as a second copy of a person (DNA identity check). The table is
    #    written after looking at the first selection, so on that first pass it does not exist.
    identity = {}
    if os.path.exists(IDENTITY_FILE):
        identity = {r["exclude_specimen"]: r["same_person_as"]
                    for r in csv.DictReader(open(IDENTITY_FILE), delimiter="\t")}
    print(f"identity exclusions: {len(identity)} (from {IDENTITY_FILE if identity else 'none yet'})")

    # 2. One record per masked VCF: its QC metrics (MultiQC), call counts and outlier z-score.
    records = load_records()

    # 3. Apply the rules at the chosen QC thresholds; every VCF gets a decision and a reason.
    rows = select(records, MIN_MEAN_COV, MIN_PCT_250X, identity)
    rows.sort(key=lambda r: (r["decision"], r["run"], r["sample"]))

    # 4. Write the per-VCF QC table (all VCFs) and the sample list (included VCFs only),
    #    which is the build's input.
    cols = ["decision", "reason", "run", "project_name", "project", "sample", "specimen",
            "panel", "mean_target_coverage", "pct_target_bases_250x", "freemix",
            "sex_check_matched", "records_total", "records_in_bed",
            "records_in_bed_dp99_vaf05", "count_robust_z", "vcf_name", "file", "hsmetrics_file"]
    with open(f"cgp_popaf_sample_qc_{DATE}.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    included = [r for r in rows if r["decision"] == "included"]
    with open(f"cgp_popaf_files_to_merge_{DATE}.txt", "w") as fh:
        for r in included:
            fh.write(f"{r['vcf_name']}\t{r['project']}\t{r['file']}\n")
    # 5. Re-run the selection at other QC thresholds to show how much the choice matters.
    with open(f"cgp_popaf_qc_sweep_{DATE}.tsv", "w") as fh:
        fh.write("min_mean_cov\tmin_pct_250x\tincluded\tqc_fail_vcfs\n")
        for cov in SWEEP_COV:
            for pct in SWEEP_PCT:
                s = select(records, cov, pct, identity)
                fh.write(f"{cov}\t{pct}\t{sum(r['decision'] == 'included' for r in s)}\t"
                         f"{sum(r['reason'].startswith('QC fail') for r in s)}\n")
    # 6. Summary: how many VCFs were included or excluded, and why.
    print(f"VCFs found: {len(rows)}; unique specimens: {len({r['specimen'] for r in rows})}")
    reasons = {}
    for r in rows:
        k = r["decision"] + (f": {r['reason']}" if r["reason"] else "")
        reasons[k] = reasons.get(k, 0) + 1
    for k, v in sorted(reasons.items()):
        print(f"  {v:4d}  {k}")
    print(f"VCFs to merge: {len(included)}")


if __name__ == "__main__":
    main()
