#!/usr/bin/env python3
"""
Script 17: Build the Tier A (bulk FACS-sorted alpha/beta) sample sheet with real donor IDs.

Input : data/metadata/<GSE>_runs_annotated.tsv   (written by script 16)
Output: data/metadata/samples_tierA.tsv          one row per biological sample (runs merged)
        data/metadata/donor_pairs_tierA.tsv      one row per donor x cohort, alpha/beta pairing status

Every pairing decision is written into the `pairing_evidence` column so it can be checked
against the original papers before the analysis is final. Rows marked `verify` must be
confirmed from the papers' supplementary donor tables.

Usage: python3 scripts/17_build_sample_sheet.py
"""
import csv
import re
from collections import defaultdict
from pathlib import Path

META = Path("data/metadata")


def read(gse):
    with open(META / f"{gse}_runs_annotated.tsv") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


samples = []  # list of dicts, one per biological sample (runs merged below)


def add(cohort, gsm, run, donor, cell, condition, age, sex, layout, read_len, reads, gb,
        ftp, md5, evidence, primary, tier, notes=""):
    samples.append(dict(cohort=cohort, sample=gsm, run=run, donor_id=donor, cell_type=cell,
                        condition=condition, age_years=age, sex=sex, layout=layout,
                        read_len=read_len, reads=int(reads or 0), fastq_gb=float(gb or 0),
                        fastq_ftp=ftp, fastq_md5=md5, pairing_evidence=evidence,
                        include_primary=primary, tier=tier, notes=notes))


# ---------------------------------------------------------------- GSE67543 (Blodgett 2015)
for r in read("GSE67543"):
    m = re.match(r"(adult|fetal)_(alpha|beta)_(\d+)", r["title"])
    stage, cell, n = m.groups()
    if stage == "adult":
        add("GSE67543", r["sample"], r["run"], f"BLOD_D{int(n):02d}", cell, "ND", "", "",
            r["layout"], r["read_len"], r["reads"], r["fastq_gb"], r["fastq_ftp"], r["fastq_md5"],
            "title number = donor number (as in discovery analysis)", "yes", "A_discovery",
            f"seq batch {r['read_len']}bp; already downloaded locally")
    else:
        add("GSE67543", r["sample"], r["run"], f"BLOD_fetal_{cell}_{n}", cell, "fetal", "fetal", "",
            r["layout"], r["read_len"], r["reads"], r["fastq_gb"], r["fastq_ftp"], r["fastq_md5"],
            "fetal donor pairing unknown - not assumed", "no", "C_development",
            "fetal alpha = PE100, fetal beta = SE49: cell type confounded with sequencing")

# ---------------------------------------------------------------- GSE57973 (Arda 2016)
# Title = RSq<sampleNo>_<donorAge>_<cell>. Age is NOT a donor ID. Two donors are aged 5:
# pairs inferred from consecutive sample numbers (RSq24-28 = donor A, RSq35-37 = donor B).
ARDA_5Y = {"25": "ARDA_5yA", "26": "ARDA_5yA", "35": "ARDA_5yB", "37": "ARDA_5yB"}
for r in read("GSE57973"):
    m = re.match(r"RSq(\d+)_([\d.]+)_(alpha|beta)$", r["title"])
    if not m:  # acinar, duct, EndoC cell line -> excluded
        continue
    num, age, cell = m.groups()
    if age == "5":
        donor, ev = ARDA_5Y[num], "two 5-y donors; split by consecutive RSq numbers - verify"
    else:
        donor, ev = f"ARDA_{age}y", "unique donor age in series - verify in Arda 2016 Table S1"
    group = "juvenile" if float(age) < 10 else "adult"
    add("GSE57973", r["sample"], r["run"], donor, cell, "ND", age, "", r["layout"], r["read_len"],
        r["reads"], r["fastq_gb"], r["fastq_ftp"], r["fastq_md5"], ev,
        "yes" if group == "adult" else "secondary", f"A_replication_{group}",
        f"age group {group}")

# ---------------------------------------------------------------- GSE76268 (Ackermann 2016)
for r in read("GSE76268"):
    if r["strategy"] != "RNA-Seq" or r["ch_cell type"] not in ("alpha", "beta"):
        continue  # ATAC-seq ('OTHER') and acinar excluded
    add("GSE76268", r["sample"], r["run"], r["ch_donor"], r["ch_cell type"], "ND", "", "",
        r["layout"], r["read_len"], r["reads"], r["fastq_gb"], r["fastq_ftp"], r["fastq_md5"],
        "GEO 'donor' field", "yes", "A_replication",
        "runs of the same GSM are merged" )

# ---------------------------------------------------------------- GSE50386 (Bramswig 2013)
# Its RNA-seq runs are the same data as GSE76268 (identical read counts), EXCEPT
# CITH053 alpha, which completes the CITH053 pair.
for r in read("GSE50386"):
    if r["strategy"] == "RNA-Seq" and r["title"] == "CITH053_Alpha_RNA-Seq":
        add("GSE76268", r["sample"], r["run"], "CITH053", "alpha", "ND", "", "", r["layout"],
            r["read_len"], r["reads"], r["fastq_gb"], r["fastq_ftp"], r["fastq_md5"],
            "GEO 'donor id' field (taken from GSE50386 to complete pair)", "yes",
            "A_replication", "from GSE50386; other GSE50386 RNA-seq runs duplicate GSE76268")

# ---------------------------------------------------------------- GSE106148 + GSE116559 (Vanderbilt)
def vu_donor(age, sex, cond):
    tag = f"{age}{sex[0].upper()}"
    return f"VU_{tag}" if cond == "ND" else f"VU_T1D_{tag}"


for r in read("GSE106148"):
    age = re.search(r"(\d+)", r["ch_age"]).group(1)
    cond = "T1D" if "Type I" in r["ch_disease state"] else "ND"
    add("GSE106148_116559", r["sample"], r["run"], vu_donor(age, r["ch_gender"], cond), "alpha",
        cond, age, r["ch_gender"].lower(), r["layout"], r["read_len"], r["reads"], r["fastq_gb"],
        r["fastq_ftp"], r["fastq_md5"],
        "age+sex identical to a GSE116559 beta donor - verify in Brissova 2018 / Saunders 2019"
        if cond == "ND" else "T1D, alpha only", "yes" if cond == "ND" else "disease",
        "A_replication" if cond == "ND" else "D_T1D",
        "alpha and beta sequenced in separate studies: batch = cell type")

for r in read("GSE116559"):
    age = re.search(r"(\d+)", r["ch_donor age"]).group(1)
    add("GSE106148_116559", r["sample"], r["run"], vu_donor(age, r["ch_donor sex"], "ND"), "beta",
        "ND", age, r["ch_donor sex"].lower(), r["layout"], r["read_len"], r["reads"],
        r["fastq_gb"], r["fastq_ftp"], r["fastq_md5"],
        "age+sex identical to a GSE106148 alpha donor - verify", "yes", "A_replication",
        "alpha and beta sequenced in separate studies: batch = cell type")

# ---------------------------------------------------------------- merge runs per sample
merged = {}
for s in samples:
    key = (s["cohort"], s["sample"])
    if key not in merged:
        merged[key] = dict(s, runs=[s["run"]], ftp=[s["fastq_ftp"]], md5=[s["fastq_md5"]])
    else:
        m = merged[key]
        m["runs"].append(s["run"]); m["ftp"].append(s["fastq_ftp"]); m["md5"].append(s["fastq_md5"])
        m["reads"] += s["reads"]; m["fastq_gb"] += s["fastq_gb"]

# pairing status per donor x cohort
cells = defaultdict(set)
for m in merged.values():
    cells[(m["cohort"], m["donor_id"])].add(m["cell_type"])
for m in merged.values():
    have = cells[(m["cohort"], m["donor_id"])]
    m["paired"] = "paired" if {"alpha", "beta"} <= have else "unpaired"
    if m["condition"] == "fetal":
        m["paired"] = "unknown"

cols = ["cohort", "sample", "donor_id", "cell_type", "condition", "age_years", "sex", "paired",
        "include_primary", "tier", "layout", "read_len", "n_runs", "reads_total", "fastq_gb",
        "runs", "fastq_ftp", "fastq_md5", "pairing_evidence", "notes"]
rows = sorted(merged.values(), key=lambda m: (m["cohort"], m["donor_id"], m["cell_type"]))
with open(META / "samples_tierA.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(cols)
    for m in rows:
        w.writerow([m["cohort"], m["sample"], m["donor_id"], m["cell_type"], m["condition"],
                    m["age_years"], m["sex"], m["paired"], m["include_primary"], m["tier"],
                    m["layout"], m["read_len"], len(m["runs"]), m["reads"], f"{m['fastq_gb']:.2f}",
                    ";".join(m["runs"]), "|".join(m["ftp"]), "|".join(m["md5"]),
                    m["pairing_evidence"], m["notes"]])

# donor-level table
donors = defaultdict(dict)
for m in rows:
    d = donors[(m["cohort"], m["donor_id"])]
    d[m["cell_type"]] = m["sample"]
    d.update(condition=m["condition"], age=m["age_years"], sex=m["sex"],
             evidence=m["pairing_evidence"], primary=m["include_primary"])
with open(META / "donor_pairs_tierA.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["cohort", "donor_id", "condition", "age_years", "sex", "alpha_sample",
                "beta_sample", "status", "include_primary", "pairing_evidence"])
    for (c, dn), d in sorted(donors.items()):
        st = ("paired" if "alpha" in d and "beta" in d else
              "alpha_only" if "alpha" in d else "beta_only")
        w.writerow([c, dn, d["condition"], d["age"], d["sex"], d.get("alpha", ""),
                    d.get("beta", ""), st, d["primary"], d["evidence"]])

# console summary
print(f"{len(rows)} samples from {len(samples)} runs -> {META/'samples_tierA.tsv'}")
summ = defaultdict(lambda: defaultdict(int))
for (c, dn), d in donors.items():
    st = ("paired" if "alpha" in d and "beta" in d else
          "alpha_only" if "alpha" in d else "beta_only")
    summ[c][f"{d['condition']}_{st}"] += 1
for c, v in sorted(summ.items()):
    print(f"  {c:18s} " + "  ".join(f"{k}={n}" for k, n in sorted(v.items())))
todo = sum(m["fastq_gb"] for m in rows if not (m["cohort"] == "GSE67543" and m["condition"] == "ND"))
print(f"FASTQ still to stream (all Tier A except GSE67543 adult): {todo:.0f} GB")
