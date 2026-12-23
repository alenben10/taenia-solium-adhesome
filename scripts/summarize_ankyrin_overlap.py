"""Summarize overlap and title counts in archived annotations and hit records.

The default report runs from compact CSVs without the original XML. The
optional --from-archives rebuild also counts target records before filtering
and qualifying HSPs whose reference descriptions explicitly mention ankyrin.
"""

import csv
import hashlib
import json
import re
from collections import Counter
from pathlib import Path
from statistics import median, quantiles

from analysis.deconvolve_adhesome import (
    DEFAULT_MATCH_MODE,
    PROTEIN_FAMILIES,
    FamilyMatcher,
    is_hsp_valid,
    iter_blast_hits,
    parse_pfam_domtbl,
)

DATA = Path(__file__).resolve().parents[1] / "data"
TABLE = DATA / "analysis" / "ankyrin_overlap.csv"
AUDIT = DATA / "analysis" / "ankyrin_title_audit.csv"
HITS = DATA / "raw" / "blast_xml" / "wbps18_proteome_nonself_blastp.xml"


def overlap(start, end, spans):
    """Number of inclusive positions covered by at least one envelope."""
    covered = 0
    for left, right in sorted(spans):
        left, right = max(start, left), min(end, right)
        if left <= right:
            covered += right - left + 1
            start = right + 1
    return covered


def audit_queries():
    """Reconcile title counts for the two query groups described in Note S2."""
    targets, fib_hsps, titles = Counter(), Counter(), Counter()
    with (DATA / "analysis/master_integrated_adhesome_catalog.csv").open() as handle:
        for row in csv.DictReader(handle):
            fib = json.loads(row["Family_HSP_Counts_JSON"]).get("Fibronectin", 0)
            ank = re.search(r"(?:^|;)Ank(?:_\d+)?(?:;|$)", row["Pfam_Names"])
            sarc = row["Evidence_Tier"] == "Tier2_Sarcomeric_Signaling_FNIII_Ig"
            if (fib and ank) or sarc:
                targets[row["Protein_ID"]] = 0
    checksum = hashlib.sha256()
    with HITS.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            checksum.update(block)
    metadata = json.loads(Path(f"{HITS}.manifest.json").read_text())
    if checksum.hexdigest() != metadata["output_sha256"]:
        raise ValueError("Archived hit file does not match its manifest")
    matcher = FamilyMatcher(PROTEIN_FAMILIES, match_mode=DEFAULT_MATCH_MODE)
    for hit in iter_blast_hits(HITS):
        query = hit.query_def.split()[0]
        if query not in targets:
            continue
        targets[query] += 1  # Count all reported targets before any HSP filters.
        if "Fibronectin" in matcher.match(hit.hit_def):
            n = sum(is_hsp_valid(hsp) for hsp in hit.hsps)
            fib_hsps[query] += n
            if "ankyrin" in hit.hit_def.casefold():
                titles[query] += n
    with AUDIT.open("w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(
            (
                "Protein_ID",
                "Reported_Targets",
                "Fibronectin_Labeled_HSPs",
                "Fibronectin_HSPs_With_Ankyrin_In_Title",
            )
        )
        for query in sorted(targets):
            writer.writerow((query, targets[query], fib_hsps[query], titles[query]))


def tabulate():
    with (DATA / "analysis/master_integrated_adhesome_catalog.csv").open() as handle:
        ids = {r["Protein_ID"] for r in csv.DictReader(handle)}
    domains = parse_pfam_domtbl(
        DATA / "raw/proteome_annotations/pfam_hmmsearch.domtblout",
        ids,
        domtbl_type="hmmsearch",
    )
    spans = {
        key: [
            (d.env_from, d.env_to)
            for d in hits
            if d.pfam_name == "Ank" or d.pfam_name.startswith("Ank_")
        ]
        for key, hits in domains.items()
    }
    matcher = FamilyMatcher(PROTEIN_FAMILIES, match_mode=DEFAULT_MATCH_MODE)
    counts = Counter()
    for hit in iter_blast_hits(HITS):
        query = hit.query_def.split()[0]
        if "Fibronectin" not in matcher.match(hit.hit_def):
            continue
        intervals = spans.get(query, ())
        for hsp in hit.hsps:
            if is_hsp_valid(hsp):
                start, end = hsp.query_start, hsp.query_end
                counts[end - start + 1, overlap(start, end, intervals)] += 1
    if sum(counts.values()) != 11006:
        raise ValueError("Archived inputs do not match the manuscript cohort")
    with TABLE.open("w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(("Query_span", "Ankyrin_overlap", "HSPs"))
        for key, n in sorted(counts.items()):
            writer.writerow((*key, n))


def summarize():
    with TABLE.open() as handle:
        fractions = [
            int(r["Ankyrin_overlap"]) / int(r["Query_span"])
            for r in csv.DictReader(handle)
            for _ in range(int(r["HSPs"]))
        ]
    positive = [f for f in fractions if f > 0]
    print("All labeled HSPs, overlapping HSPs:", len(fractions), len(positive))
    print(
        "Median and quartiles among overlaps:",
        median(positive),
        quantiles(positive, method="inclusive"),
    )
    for threshold in (0.25, 0.5, 0.75, 0.9, 1):
        print("At least", threshold, sum(f >= threshold for f in fractions))


if __name__ == "__main__":
    import sys

    if "--from-archives" in sys.argv:
        tabulate()
        audit_queries()
    summarize()
