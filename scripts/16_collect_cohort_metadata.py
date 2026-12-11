#!/usr/bin/env python3
"""Script 16: collect donor metadata + run info for candidate cohorts (no FASTQ download).
Usage:  python3 scripts/16_collect_cohort_metadata.py [ACCESSION ...]
Output: data/metadata/<ID>_runs_annotated.tsv and data/metadata/cohort_summary.txt
"""
import csv, io, re, sys, time, urllib.parse, urllib.request
from collections import Counter, defaultdict
from pathlib import Path

COHORTS = ["GSE67543", "GSE57973", "GSE76268", "GSE50386", "GSE106148", "GSE116559",
           "GSE124742", "GSE164875", "GSE81547", "E-MTAB-5061"]
OUT = Path("data/metadata")
FIELDS = ("run_accession,experiment_alias,sample_alias,sample_title,library_layout,"
          "library_strategy,instrument_model,read_count,base_count,fastq_ftp,fastq_bytes,fastq_md5")


def get(url):
    for k in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "trp-islet-pipeline"})
            with urllib.request.urlopen(req, timeout=120) as r:
                txt = r.read().decode("utf-8", "replace")
            time.sleep(0.4)
            return txt
        except Exception as e:
            print("   retry:", e)
            time.sleep(2 ** (k + 1))
    raise RuntimeError("failed: " + url)


def geo(gse):
    base = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + gse
    projects = sorted(set(re.findall(r"PRJNA\d+", get(base + "&targ=self&form=text&view=brief"))))
    samples, cur = {}, None
    for line in get(base + "&targ=gsm&form=text&view=brief").splitlines():
        if line.startswith("^SAMPLE"):
            cur = line.split("=", 1)[1].strip()
            samples[cur] = defaultdict(list)
        elif cur and line.startswith("!Sample_title"):
            samples[cur]["title"].append(line.split("=", 1)[1].strip())
        elif cur and line.startswith("!Sample_characteristics_ch") and ":" in line:
            k, v = line.split("=", 1)[1].split(":", 1)
            samples[cur]["ch_" + k.strip().lower()].append(v.strip())
    return {g: {k: " | ".join(v) for k, v in d.items()} for g, d in samples.items()}, projects


def arrayexpress(acc):
    txt = get("https://www.ebi.ac.uk/biostudies/files/%s/%s.sdrf.txt" % (acc, acc))
    samples, projects = {}, set()
    for r in csv.DictReader(io.StringIO(txt), delimiter="\t"):
        run = (r.get("Comment[ENA_RUN]") or "").strip()
        if run:
            samples[run] = {"ch_" + k[16:-1].lower(): (v or "").strip()
                            for k, v in r.items() if k and k.startswith("Characteristics[")}
            samples[run]["title"] = r.get("Source Name", "")
            p = (r.get("Comment[SECONDARY_ACCESSION]") or r.get("Comment[ENA_STUDY]") or "").strip()
            if p:
                projects.add(p)
    return samples, sorted(projects) or ["ERP017126"]


def ena(project):
    q = urllib.parse.urlencode({"accession": project, "result": "read_run",
                                "fields": FIELDS, "format": "tsv", "limit": 0})
    txt = get("https://www.ebi.ac.uk/ena/portal/api/filereport?" + q)
    return list(csv.DictReader(io.StringIO(txt), delimiter="\t"))


def readlen(r):
    try:
        n, b = int(r["read_count"]), int(r["base_count"])
        return str(round(b / n / (2 if r["library_layout"] == "PAIRED" else 1))) if n else ""
    except (KeyError, ValueError):
        return ""


def gb(r):
    try:
        return round(sum(int(x) for x in r["fastq_bytes"].split(";") if x) / 1e9, 2)
    except (KeyError, ValueError):
        return 0


def gsm_key(r):
    hits = re.findall(r"GSM\d+", r.get("experiment_alias", "") + " " + r.get("sample_alias", "")
                      + " " + r.get("sample_title", ""))
    return hits[0] if hits else ""


summary = []
OUT.mkdir(parents=True, exist_ok=True)
for acc in (sys.argv[1:] or COHORTS):
    print("\n=== " + acc)
    try:
        if acc.startswith("E-MTAB"):
            samples, projects = arrayexpress(acc)
            key = lambda r: r["run_accession"]
        else:
            samples, projects = geo(acc)
            key = gsm_key
        runs = [r for p in projects for r in ena(p)]
        chk = sorted({k for s in samples.values() for k in s if k.startswith("ch_")})
        with open(OUT / (acc + "_runs_annotated.tsv"), "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["cohort", "run", "sample", "title", "strategy", "layout", "instrument",
                        "reads", "read_len", "fastq_gb", "fastq_ftp", "fastq_md5"] + chk)
            for r in runs:
                s = samples.get(key(r), {})
                w.writerow([acc, r["run_accession"], key(r), s.get("title", r.get("sample_title", "")),
                            r.get("library_strategy", ""), r.get("library_layout", ""),
                            r.get("instrument_model", ""), r.get("read_count", ""), readlen(r), gb(r),
                            r.get("fastq_ftp", ""), r.get("fastq_md5", "")]
                           + [s.get(c, "") for c in chk])
        lines = ["=== %s  projects=%s  samples=%d  runs=%d  fastq_total=%.1f GB" % (
                     acc, projects, len(samples), len(runs), sum(gb(r) for r in runs)),
                 "  layout=%s" % dict(Counter(r.get("library_layout", "?") for r in runs)),
                 "  strategy=%s" % dict(Counter(r.get("library_strategy", "?") for r in runs)),
                 "  read_len=%s" % dict(Counter(readlen(r) for r in runs).most_common(4))]
        for c in chk:
            vals = Counter(s.get(c, "") for s in samples.values())
            shown = ", ".join("%s(%d)" % (v or "<blank>", n) for v, n in vals.most_common(12))
            more = " ... +%d more" % (len(vals) - 12) if len(vals) > 12 else ""
            lines.append("  %s: %s%s" % (c, shown, more))
    except Exception as e:
        lines = ["=== %s FAILED: %s" % (acc, e)]
    print("\n".join(lines))
    summary += lines + [""]

(OUT / "cohort_summary.txt").write_text("\n".join(summary))
print("\nDone -> data/metadata/cohort_summary.txt")
