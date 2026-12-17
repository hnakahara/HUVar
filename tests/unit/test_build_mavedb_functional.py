"""scripts/build_mavedb_functional.py: class-based calibrations whose classes are not
in the score set's columns are read from the dump's VA-Spec file (va/{urn}.va.ndjson)."""
import csv
import gzip
import importlib.util
import json
from pathlib import Path

_SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "build_mavedb_functional.py"
_spec = importlib.util.spec_from_file_location("build_mavedb_functional", _SCRIPT)
bmf = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(bmf)

URN = "urn:mavedb:99999999-a-1"
PFX = URN.replace(":", "-")
CAL = "urn:mavedb:calibration-class"
OTHER = "urn:mavedb:calibration-other"


def _acmg(crit, strength):
    return {"criterion": crit, "evidenceStrength": strength}


def _main():
    classes = [
        {"label": "low", "class": "low", "functionalClassification": "abnormal", "range": None,
         "oddspathsRatio": 29.4, "acmgClassification": _acmg("PS3", "STRONG")},
        {"label": "possibly_low", "class": "possibly_low", "functionalClassification": "abnormal",
         "range": None, "oddspathsRatio": 29.4, "acmgClassification": _acmg("PS3", "STRONG")},
        {"label": "wt-like", "class": "wt-like", "functionalClassification": "normal", "range": None,
         "oddspathsRatio": 0.25, "acmgClassification": _acmg("BS3", "SUPPORTING")},
        {"label": "uncertain", "class": "uncertain", "functionalClassification": "not_specified",
         "range": None, "oddspathsRatio": None, "acmgClassification": None},
    ]
    s = {"urn": URN, "title": "toy", "numVariants": 5, "supersedingScoreSet": None,
         "targetGenes": [{"name": "TOY", "mappedHgncName": "TOY"}],
         "primaryPublicationIdentifiers": [],
         "scoreCalibrations": [{"urn": CAL, "title": "IGVF toy", "researchUseOnly": False,
                                "primary": True, "functionalClassifications": classes}]}
    return {"asOf": "test", "experimentSets": [{"experiments": [{"scoreSets": [s]}]}]}


def _va(n, outcome=None, strength=None, func=None, cals=(CAL,)):
    ev = {"hasEvidenceItems": [{"classification": {"primaryCoding": {"code": func}}}]}
    if outcome:
        ev["evidenceOutcome"] = {"primaryCoding": {"code": outcome}}
    if strength:
        ev["strengthOfEvidenceProvided"] = {"primaryCoding": {"code": strength}}
    ann = {"type": "Statement", "proposition": {"type": "VariantPathogenicityProposition"},
           "contributions": [{"id": c} for c in cals], "hasEvidenceLines": [ev]}
    return json.dumps({"variant_urn": f"{URN}#{n}", "annotation": ann})


def _dump(tmp_path):
    d = tmp_path / "dump"
    for sub in ("csv", "mapped", "va"):
        (d / sub).mkdir(parents=True)
    (d / "main.json").write_text(json.dumps(_main()))
    # Score column holds numeric codes, not the class labels (as PTEN VAMP-seq).
    with (d / "csv" / f"{PFX}.scores.csv").open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["accession", "hgvs_nt", "hgvs_pro", "scores.score", "scores.abundance_class"])
        for n in range(1, 6):
            w.writerow([f"{URN}#{n}", "NA", "NA", str(n / 10), "1.0"])
    mapped = [{"variantUrn": f"{URN}#{n}", "current": True,
               "postMapped": {"type": "Allele", "expressions": [
                   {"value": f"NC_000001.11:g.{1000 + n}A>G"}]}} for n in range(1, 6)]
    (d / "mapped" / f"{PFX}.mapped-variants.json").write_text(json.dumps(mapped))
    (d / "va" / f"{PFX}.va.ndjson").write_text("\n".join([
        _va(1, "PS3", "strong", "abnormal"),                 # default strength, no suffix
        _va(2, "BS3_supporting", None, "normal"),
        _va(3, "PS3_not_met", None, "indeterminate"),        # class without ACMG
        _va(4, "PS3_moderate", None, "abnormal", cals=(CAL, OTHER)),  # not this calibration's own
        json.dumps({"variant_urn": f"{URN}#5", "annotation": None}),
    ]) + "\n")
    return d


def _rows(out):
    with gzip.open(out / "mavedb_functional.tsv.gz", "rt") as fh:
        lines = [ln for ln in fh if not ln.startswith("#")]
    return {r["key"]: r for r in csv.DictReader(lines, delimiter="\t")}


def test_class_calibration_without_class_column_read_from_va(tmp_path):
    out = tmp_path / "out"
    bmf.build(_dump(tmp_path), out)
    rows = _rows(out)
    r1 = rows["chr1:1001:A:G"]
    assert (r1["criterion"], r1["mavedb_strength"], r1["primary"], r1["ruo"]) == ("PS3", "STRONG", "1", "0")
    assert r1["label"] == "low/possibly_low" and float(r1["oddspath"]) == 29.4
    r2 = rows["chr1:1002:A:G"]
    assert (r2["criterion"], r2["mavedb_strength"], r2["label"]) == ("BS3", "SUPPORTING", "wt-like")
    r3 = rows["chr1:1003:A:G"]
    assert r3["criterion"] == "" and r3["label"] == "uncertain"
    # Several contributing calibrations, or no annotation: no row for this calibration.
    assert "chr1:1004:A:G" not in rows and "chr1:1005:A:G" not in rows
    sets = (out / "mavedb_scoresets.tsv").read_text()
    assert f"{CAL}* IGVF toy" in sets


def test_va_outcome_parsing():
    rec = bmf._va_record(_va(1, "PS3", "strong", "abnormal"))
    assert rec == (f"{URN}#1", frozenset({CAL}), "PS3_strong", "abnormal")
    assert bmf._va_record(_va(3, "PS3_not_met", None, "indeterminate"))[2] is None
