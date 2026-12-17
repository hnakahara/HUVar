#!/usr/bin/env python3
"""Build the MaveDB functional-evidence table used for PS3/BS3.

Reads a MaveDB bulk dump (``mavedb-dump.<timestamp>.tar.gz`` from Zenodo, or the
extracted directory). The dump holds only published, CC0-licensed data.

Kept: score sets that are not superseded by another score set in the dump and
have at least one calibration with ACMG/AMP classifications (PS3/BS3 + evidence
strength) on its functional ranges:

* *clinical* calibrations (not research-use-only) — used by default;
* *research-use-only* (RUO) calibrations, e.g. ExCALIBR — written with ``ruo=1``
  and consulted only when the user opts in (``Config.mavedb_research_use``,
  ``--with-mavedb-research``). They are flagged research-use-only by MaveDB
  because they have not been reviewed for clinical use; the data stay CC0.

For every mapped variant (current MaveDB mapping) the score is placed in each
calibration's functional ranges (numeric ranges, or class labels read from the
score set's own class column), giving one row per (variant, calibration).

Some class-based calibrations cannot be read from the score set's columns: the
classes are not in any column (NDUFAF6, urn:mavedb:00000663-a-1) or the column
holds codes that differ from the class labels (PTEN VAMP-seq, urn:mavedb:00000013-a-1:
1.0-4.0 vs low ... wt-like). For these the per-variant result is read from the
dump's GA4GH VA-Spec file (``va/{urn}.va.ndjson``): its pathogenicity statement
names the contributing calibration and the ACMG outcome (e.g. ``PS3_strong``),
which is matched back to the calibration's functional class. A record is used
only when that calibration is the only one contributing, so the outcome is that
calibration's own. The
runtime (``criteria/functional_assays.py``) picks the calibration (primary / most
conservative; clinical before RUO) and re-derives the strength from the range's
OddsPath with the VCEP or Brnich et al. 2019 thresholds.

Outputs (``--out-dir``, default resources/shared):
  mavedb_functional.tsv.gz   gene, urn, level, key, score, cal_urn, primary,
                             criterion, mavedb_strength, oddspath, label, ruo, cal_title
       level = genomic (key chrN:pos:ref:alt, GRCh38) or protein (key NP_xxx:p.Xxx123Yyy)
       ruo   = 1 for a research-use-only calibration, else 0
  mavedb_scoresets.tsv       one row per kept score set (metadata, calibrations;
                             research_use_only lists the RUO calibrations)

Usage:
  python scripts/build_mavedb_functional.py --dump mavedb-dump.2026062418131.tar.gz
"""
from __future__ import annotations

import argparse
import csv
import gzip
import io
import json
import re
import sys
import tarfile
from pathlib import Path

_NC_CHROM = {f"NC_0000{i:02d}": f"chr{i}" for i in range(1, 23)}
_NC_CHROM.update({"NC_000023": "chrX", "NC_000024": "chrY"})
_HGVS_G_SNV = re.compile(r"^(NC_\d{6})\.\d+:g\.(\d+)([ACGT])>([ACGT])$")
_HGVS_P = re.compile(r"^(N[PM]_\d+)(?:\.\d+)?:(p\.[A-Za-z]{3}\d+(?:[A-Za-z]{3}|=))$")


def _iter_dump(dump: Path):
    """Yield (relative path, bytes-reader) for the files of the dump (tar.gz or dir)."""
    if dump.is_dir():
        # main.json first: the score/mapping files are only kept once it is read
        # (a plain sorted walk yields csv/... before main.json and kept nothing).
        files = [p for p in dump.rglob("*") if p.is_file() and not p.name.startswith("._")]
        for p in sorted(files, key=lambda p: (p.name != "main.json", str(p))):
            yield str(p.relative_to(dump)), p.open("rb")
        return
    with tarfile.open(dump, "r|gz") as tf:
        for m in tf:
            name = m.name.split("/", 1)[-1]
            if not m.isfile() or Path(name).name.startswith("._"):
                continue
            yield name, tf.extractfile(m)


def _has_acmg(cal: dict) -> bool:
    return any(f.get("acmgClassification") for f in cal.get("functionalClassifications") or [])


def _clinical(cal: dict) -> bool:
    return not cal.get("researchUseOnly") and _has_acmg(cal)


def _research_only(cal: dict) -> bool:
    """Research-use-only calibration with ACMG classes (e.g. ExCALIBR)."""
    return bool(cal.get("researchUseOnly")) and _has_acmg(cal)


def _usable_cal(cal: dict) -> bool:
    return _clinical(cal) or _research_only(cal)


def _in_range(v: float, f: dict) -> bool:
    lo, hi = (f.get("range") or [None, None])
    if lo is not None and (v < lo or (v == lo and not f.get("inclusiveLowerBound"))):
        return False
    if hi is not None and (v > hi or (v == hi and not f.get("inclusiveUpperBound"))):
        return False
    return True


def _class_column(cal: dict, rows: list[dict]) -> str | None:
    """Score column whose values are the calibration's class labels."""
    labels = {f.get("class") for f in cal["functionalClassifications"] if f.get("class")}
    if not labels or not rows:
        return None
    for col in rows[0]:
        if col.startswith("scores.") and labels & {r[col] for r in rows[:5000]}:
            return col
    return None


def _class_based(cal: dict) -> bool:
    return any(f.get("range") is None for f in cal.get("functionalClassifications") or [])


def _va_record(line: str) -> tuple[str, frozenset, str | None, str | None] | None:
    """(variant URN, contributing calibration URNs, ACMG outcome code, functional
    class code) from one line of a ``va/{urn}.va.ndjson`` file; None without an
    annotation."""
    d = json.loads(line)
    a = d.get("annotation")
    if not a:
        return None
    cals = frozenset(c.get("id") for c in a.get("contributions") or []
                     if str(c.get("id") or "").startswith("urn:mavedb:calibration-"))
    outcome = None
    func = None
    for el in a.get("hasEvidenceLines") or []:
        code = (((el.get("evidenceOutcome") or {}).get("primaryCoding")) or {}).get("code")
        if code and outcome is None:
            # "PS3_moderate", "BS3_supporting"; the default strength has no suffix
            # ("PS3" = strong, given in strengthOfEvidenceProvided); "PS3_not_met"
            # (an indeterminate class) is no ACMG outcome.
            crit, _, strength = code.partition("_")
            if not strength:
                strength = (((el.get("strengthOfEvidenceProvided") or {}).get("primaryCoding"))
                            or {}).get("code") or "strong"
            if strength.lower() != "not_met":
                outcome = f"{crit}_{strength.lower()}"
        for item in el.get("hasEvidenceItems") or []:
            f = (((item.get("classification") or {}).get("primaryCoding")) or {}).get("code")
            if f and func is None:
                func = f
    if func is None and (a.get("proposition") or {}).get("type") == \
            "ExperimentalVariantFunctionalImpactProposition":
        func = (((a.get("classification") or {}).get("primaryCoding")) or {}).get("code")
    return d.get("variant_urn"), cals, outcome, func


def _va_hit(cal: dict, outcome: str | None, func: str | None) -> dict | None:
    """The calibration's functional class for a VA outcome such as ``PS3_strong``
    (classes with the same criterion and strength, e.g. PTEN low and possibly_low,
    are merged: labels joined, the weakest OddsPath kept)."""
    fcs = cal.get("functionalClassifications") or []
    if outcome:
        crit, _, strength = outcome.partition("_")
        cand = [f for f in fcs
                if (f.get("acmgClassification") or {}).get("criterion", "").upper() == crit.upper()
                and (f.get("acmgClassification") or {}).get("evidenceStrength", "").upper()
                == strength.upper()]
    else:
        cand = [f for f in fcs if not f.get("acmgClassification")]
        if func and len(cand) > 1:
            cand = [f for f in cand if f.get("functionalClassification") == func] or cand
    if not cand:
        return None
    hit = dict(cand[0])
    if len(cand) > 1:
        hit["label"] = "/".join(f.get("label") or "" for f in cand)
        odds = [f["oddspathsRatio"] for f in cand if f.get("oddspathsRatio") is not None]
        if odds:
            crit = (hit.get("acmgClassification") or {}).get("criterion", "")
            hit["oddspathsRatio"] = min(odds) if crit.upper().startswith("PS") else max(odds)
    return hit


def _key(mapped: dict) -> tuple[str, str] | None:
    pm = mapped.get("postMapped") or {}
    if pm.get("type") != "Allele":
        return None
    for e in pm.get("expressions") or []:
        v = e.get("value") or ""
        m = _HGVS_G_SNV.match(v)
        if m and m.group(1) in _NC_CHROM:
            return "genomic", f"{_NC_CHROM[m.group(1)]}:{m.group(2)}:{m.group(3)}:{m.group(4)}"
        m = _HGVS_P.match(v)
        if m:
            return "protein", f"{m.group(1)}:{m.group(2)}"
    return None


def build(dump: Path, out_dir: Path) -> dict:
    meta = None
    wanted: dict[str, dict] = {}
    mapped: dict[str, list] = {}
    scores: dict[str, list] = {}
    need_va: set[str] = set()
    va: dict[str, list] = {}
    for name, fh in _iter_dump(dump):
        if name == "main.json":
            meta = json.load(fh)
            sets = [s for es in meta["experimentSets"] for e in es["experiments"]
                    for s in e["scoreSets"]]
            urns = {s["urn"] for s in sets}
            for s in sets:
                if not any(_usable_cal(c) for c in s.get("scoreCalibrations") or []):
                    continue
                sup = (s.get("supersedingScoreSet") or {})
                sup_urn = sup.get("urn") if isinstance(sup, dict) else sup
                if sup_urn and sup_urn in urns:
                    continue
                if len(s.get("targetGenes") or []) != 1:
                    continue
                wanted[s["urn"].replace(":", "-")] = s
                if any(_usable_cal(c) and _class_based(c) for c in s["scoreCalibrations"]):
                    need_va.add(s["urn"].replace(":", "-"))
            continue
        if meta is None:
            continue
        base = Path(name).name
        prefix = base.split(".")[0]
        if prefix not in wanted:
            continue
        if base.endswith(".mapped-variants.json"):
            mapped[prefix] = json.load(fh)
        elif base.endswith(".scores.csv"):
            scores[prefix] = list(csv.DictReader(io.StringIO(fh.read().decode("utf-8"))))
        elif base.endswith(".va.ndjson") and prefix in need_va:
            va[prefix] = [r for r in (_va_record(ln) for ln in io.TextIOWrapper(fh, "utf-8")) if r]
    if meta is None:
        raise SystemExit("main.json not found in the dump")

    out_dir.mkdir(parents=True, exist_ok=True)
    rows_out, sets_out = [], []
    for prefix, s in sorted(wanted.items()):
        t = s["targetGenes"][0]
        gene = t.get("mappedHgncName") or t.get("name") or ""
        # Clinical calibrations first, then research-use-only ones (ruo=1).
        cals = ([c for c in s["scoreCalibrations"] if _clinical(c)]
                + [c for c in s["scoreCalibrations"] if _research_only(c)])
        score_rows = scores.get(prefix) or []
        by_acc = {r["accession"]: r for r in score_rows}
        class_cols = {c["urn"]: _class_column(c, score_rows) for c in cals
                      if any(f.get("range") is None for f in c["functionalClassifications"])}
        # Class-based calibrations without a class column: per-variant results from
        # the VA-Spec file, where this calibration is the only contributor.
        va_hits: dict[str, dict] = {}
        for c in cals:
            if c["urn"] not in class_cols or class_cols[c["urn"]]:
                continue
            hits = {vu: _va_hit(c, outcome, func)
                    for vu, cal_ids, outcome, func in va.get(prefix) or []
                    if cal_ids == {c["urn"]}}
            if hits:
                va_hits[c["urn"]] = hits
        usable = [c for c in cals
                  if c["urn"] not in class_cols or class_cols[c["urn"]] or c["urn"] in va_hits]
        n = 0
        levels = set()
        for m in mapped.get(prefix) or []:
            if not m.get("current"):
                continue
            k = _key(m)
            r = by_acc.get(m.get("variantUrn"))
            if k is None or r is None:
                continue
            try:
                v = float(r["scores.score"])
            except (TypeError, ValueError):
                v = None
            levels.add(k[0])
            for c in usable:
                col = class_cols.get(c["urn"])
                hit = None
                if c["urn"] in va_hits:
                    if m.get("variantUrn") not in va_hits[c["urn"]]:
                        continue
                    hit = va_hits[c["urn"]][m["variantUrn"]]
                    col = "va"
                for f in ([] if col == "va" else c["functionalClassifications"]):
                    if col:
                        if f.get("class") and r.get(col) == f["class"]:
                            hit = f
                            break
                    elif v is not None and f.get("range") and _in_range(v, f):
                        hit = f
                        break
                if col is None and v is None:
                    continue
                a = (hit or {}).get("acmgClassification") or {}
                rows_out.append([
                    gene, s["urn"], k[0], k[1], "" if v is None else f"{v:.6g}",
                    c["urn"], "1" if c.get("primary") else "0",
                    a.get("criterion", ""), a.get("evidenceStrength", ""),
                    "" if (hit or {}).get("oddspathsRatio") is None else f"{hit['oddspathsRatio']:.6g}",
                    (hit or {}).get("label", "") or "",
                    "1" if c.get("researchUseOnly") else "0",
                    c.get("title", "") or "",
                ])
            n += 1
        pub = (s.get("primaryPublicationIdentifiers") or [{}])[0]
        authors = pub.get("authors") or []
        first = next((a["name"] for a in authors if a.get("primary")), authors[0]["name"] if authors else "")
        sets_out.append([
            gene, s["urn"], s.get("title", ""), pub.get("identifier", ""), first.split(",")[0],
            str(pub.get("publicationYear") or ""), "/".join(sorted(levels)), str(n),
            " | ".join(f"{c['urn']}{'*' if c.get('primary') else ''} {c['title']}"
                       for c in usable if not c.get("researchUseOnly")),
            " | ".join(f"{c['urn']} {c['title']}" for c in usable if c.get("researchUseOnly")),
        ])

    with gzip.open(out_dir / "mavedb_functional.tsv.gz", "wt", encoding="utf-8", newline="") as fh:
        fh.write(f"# MaveDB functional evidence (CC0); dump asOf {meta.get('asOf')}\n")
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["gene", "urn", "level", "key", "score", "cal_urn", "primary",
                    "criterion", "mavedb_strength", "oddspath", "label", "ruo", "cal_title"])
        w.writerows(rows_out)
    with (out_dir / "mavedb_scoresets.tsv").open("w", encoding="utf-8", newline="") as fh:
        fh.write(f"# MaveDB score sets with clinical and/or research-use-only calibrations; "
                 f"dump asOf {meta.get('asOf')}\n")
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["gene", "urn", "title", "publication", "first_author", "year", "level",
                    "n_mapped", "calibrations", "research_use_only"])
        w.writerows(sets_out)
    return {"asOf": meta.get("asOf"), "score_sets": len(sets_out), "rows": len(rows_out)}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--dump", type=Path, required=True,
                    help="MaveDB dump (.tar.gz) or its extracted directory")
    ap.add_argument("--out-dir", type=Path, default=Path("resources/shared"))
    a = ap.parse_args()
    info = build(a.dump, a.out_dir)
    print(f"MaveDB dump {info['asOf']}: {info['score_sets']} score sets, {info['rows']} rows "
          f"-> {a.out_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
