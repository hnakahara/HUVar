"""Build ``resources/shared/vcep_comparator_rules.tsv`` — VCEPs that require the
PS1/PM5 comparator variant to have been classified by the VCEP itself.

Several CSpec specifications state that the previously established pathogenic
variant used for PS1 or PM5 must be classified by the panel (or with the panel's
rules) — e.g. the SCID, InSiGHT, TP53, VHL, VWD, Peroxisomal, Monogenic Diabetes,
LGMD and Antibody Deficiencies VCEPs. Some add conditions: the comparator must
have been classified pathogenic *without using PS1/PM5* (CTLA4, PIK3R1), or be
pathogenic at the protein level and not through a splicing defect (InSiGHT MMR).

The table is mined from the PS1/PM5 code texts in ``cspec_summary.json`` with the
patterns below and should be reviewed manually after each CSpec update.

Columns: gene, criterion (PS1/PM5), comparator (vcep), exclude_codes
(comparators whose eRepo met codes include these are not used), protein_level
(1 = exclude comparators classified via PVS1, i.e. splicing), pathogenic_only
(1 = Likely pathogenic comparators are not accepted), source_text.
"""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

_VCEP_RE = re.compile(
    r"(classified|curated|assessed|determined|established)[^.]{0,60}(by|using rules from|per|"
    r"according to)[^.]{0,20}(the )?([A-Za-z0-9/\- ]{0,25})(VCEP|Expert Panel|EP\b|panel)|"
    r"(VCEP|expert panel)[- ](classified|approved|curated|assertion)|"
    r"(classified|curated|established|determined)\s+(by|according to|using)\s+(the\s+)?"
    r"([A-Za-z0-9/\- ]{0,25})(VCEP|MDEP|EP)\b|"
    r"by this VCEP|by (ClinGen )?[A-Z]+ VCEP specifications|"
    r"classified according to [A-Za-z ]+ VCEP specifications|"
    # "classified pathogenic (by these guidelines)" (LDLR), "reaches a Pathogenic
    # classification using this rule specification" (RPE65, GUCY2D, AIPL1),
    # "classified using these specifications" (RS1, RPGR), "must reach a
    # pathogenic classification using these rule specifications" (KCNQ1),
    # "asserted/interpreted as pathogenic by the ClinGen DICER1 VCEP".
    r"\(by these guidelines\)|"
    r"(reach(es)?|reaching)[^.]{0,40}classification using (this|these) (rule )?specifications?|"
    r"classified using these specifications|"
    r"(evaluated|asserted|interpreted)[^.]{0,40}by the (ClinGen )?[A-Za-z0-9\- ]{0,30}VCEP",
    re.IGNORECASE,
)
# Comparators must be classified Pathogenic (Likely pathogenic not accepted).
_P_ONLY_RE = re.compile(
    r"likely pathogenic changes do not apply|classified pathogenic \(by these guidelines\)",
    re.IGNORECASE,
)
# "If the pathogenicity of [the comparator] is unknown, determine its pathogenicity
# using these specifications" (GATM): the curator may classify the comparator, so
# it is not restricted to VCEP classifications.
_CURATOR_MAY_CLASSIFY_RE = re.compile(r"determine its pathogenicity using these specifications",
                                      re.IGNORECASE)
_WITHOUT_RE = re.compile(r"without (?:using |the use of )?(?:the )?(PS1|PM5)\b(?: code)?|"
                         r"assessed independently of (PS1|PM5)", re.IGNORECASE)
_PROTEIN_RE = re.compile(r"protein level|not due to aberrant splicing|not a predicted or confirmed splice",
                         re.IGNORECASE)


_MANUAL = [
    ('CEP290', 'PS1', '', '0', '0', 'Must have one comparison variant that reaches a Pathogenic classification using this rule specification.'),
    ('CEP290', 'PM5', '', '0', '0', 'Must have one comparison variant that reaches a Pathogenic classification using this rule specification.'),
    ('DDC', 'PS1', 'PS1', '0', '0', 'Same amino acid change as a previously established (likely) pathogenic variant must reach a classification of LP without PS1 using these DDC specifications.'),
    ('DDC', 'PM5', 'PM5', '0', '0', 'determined to be pathogenic ... as determined by the DDC VCEP or curated using these DDC specifications in the absence of applying PM5 for that variant'),
    ('DDX41', 'PS1', '', '0', '0', 'The previously established pathogenic variant must be reviewed by the MM-VCEP and asserted pathogenic/likely pathogenic before this rule can be applied.'),
    ('DDX41', 'PM5', '', '0', '0', 'The previously established pathogenic variant must be reviewed by the MM-VCEP and asserted pathogenic/likely pathogenic before this rule can be applied.'),
    ('DNAH5', 'PS1', '', '0', '0', "has reached a pathogenic classification using the ClinGen Motile Ciliopathy VCEP's rule specifications (not just a previous classification in ClinVar)."),
    ('DNAH5', 'PM5', 'PM5', '0', '0', "a comparison missense variant at the same residue that has reached a pathogenic classification by this VCEP's rule specifications without using PM5."),
    ('GFAP', 'PS1', '', '0', '0', 'Previously established variant must be established as pathogenic or likely pathogenic per criteria established by this VCEP.'),
    ('PAX6', 'PS1', '', '0', '0', "the same amino acid substitution as a variant classified pathogenic by the OASD VCEP's guidelines"),
    ('PAX6', 'PM5', '', '0', '0', 'at least one variant at an amino acid residue previously curated pathogenic by the OASD VCEP'),
]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cspec", type=Path,
                    default=Path("resources/clingen/cspec_json/cspec_summary.json"))
    ap.add_argument("--out", type=Path, default=Path("resources/shared/vcep_comparator_rules.tsv"))
    a = ap.parse_args()
    data = json.loads(a.cspec.read_text(encoding="utf-8"))["data"]
    rows: dict[tuple[str, str], dict] = {}
    for spec in data:
        genes = [g["label"] for g in spec.get("genes", [])]
        for c in spec.get("codes", []):
            crit = c.get("label")
            if crit not in ("PS1", "PM5"):
                continue
            t = (c.get("text") or "").replace("\n", " ")
            if not _VCEP_RE.search(t) or _CURATOR_MAY_CLASSIFY_RE.search(t):
                continue
            excl = sorted({(a or b).upper() for a, b in _WITHOUT_RE.findall(t)})
            prot = "1" if _PROTEIN_RE.search(t) else "0"
            ponly = "1" if _P_ONLY_RE.search(t) else "0"
            for g in genes:
                r = rows.setdefault((g, crit), dict(gene=g, criterion=crit, comparator="vcep",
                                                    exclude_codes=set(), protein_level="0",
                                                    pathogenic_only="0", source_text=t[:160]))
                r["exclude_codes"] |= set(excl)
                if prot == "1":
                    r["protein_level"] = "1"
                if ponly == "1":
                    r["pathogenic_only"] = "1"
    # Specifications Released after the 2026-06-05 snapshot (cspec_api, Nov 2026)
    # are not in cspec_summary.json; their PS1 / PM5 comparator wording:
    for g, crit, excl, prot, ponly, text in _MANUAL:
        rows[(g, crit)] = dict(gene=g, criterion=crit, comparator="vcep",
                               exclude_codes=set(filter(None, excl.split(","))),
                               protein_level=prot, pathogenic_only=ponly, source_text=text)
    with a.out.open("w", encoding="utf-8") as fh:
        fh.write("gene\tcriterion\tcomparator\texclude_codes\tprotein_level\tpathogenic_only\tsource_text\n")
        for (g, crit) in sorted(rows):
            r = rows[(g, crit)]
            fh.write("\t".join([g, crit, "vcep", ",".join(sorted(r["exclude_codes"])),
                                r["protein_level"], r["pathogenic_only"],
                                r["source_text"].replace("\t", " ")]) + "\n")
    print(f"wrote {len(rows)} gene/criterion rules -> {a.out}")


if __name__ == "__main__":
    main()
