"""Per-gene PM1 hotspot regions from ClinGen VCEP specs (``pm1_hotspots.tsv``).

PM1 ("mutational hotspot / critical functional domain") is defined per gene by
each VCEP. ``scripts/build_pm1_hotspots.py`` mines those definitions into a table
of residue ranges and explicit residue positions, with the VCEP strength, plus
genes for which the VCEP declared PM1 ``not_applicable``.

The PM1 counterpart to :class:`~acmg_classifier.criteria.pp2_genes.PP2Applicability`.
"""
from __future__ import annotations

import csv
from pathlib import Path

from acmg_classifier.models.enums import CriterionStrength

_STRENGTH = {
    "supporting": CriterionStrength.SUPPORTING,
    "moderate": CriterionStrength.MODERATE,
    "strong": CriterionStrength.STRONG,
}
# Strongest first — the evaluator awards the highest strength whose region
# contains the residue.
_RANK = {
    CriterionStrength.STRONG: 3,
    CriterionStrength.MODERATE: 2,
    CriterionStrength.SUPPORTING: 1,
}


# Gene-specific PM1 conditions: (criteria that must also be met, criteria that
# must not be met). IL2RG (SCID VCEP): "Variant must also meet PM2" and "must
# not meet BS1, BS2, or BA1". Enforced post-hoc in the criterion registry.
# A token "CODE:Strong" matches only when CODE is met at Strong or above (PAH:
# "Do not apply if PP3_Strong applies").
PM1_CO_REQUIREMENTS: dict[str, tuple[tuple[str, ...], tuple[str, ...]]] = {
    "IL2RG": (("PM2",), ("BA1", "BS1", "BS2")),
    # LDLR (GN013): "Caveat: variant must also meet PM2".
    "LDLR": (("PM2",), ()),
    # KCNQ1 (GN112): "The variant must be rare (meeting PM2_Supporting)".
    "KCNQ1": (("PM2",), ()),
    # RAG1 / RAG2 / IL7R (SCID VCEP): "variant must not meet BS1, BS2, or BA1".
    "RAG1": ((), ("BA1", "BS1", "BS2")),
    "RAG2": ((), ("BA1", "BS1", "BS2")),
    "IL7R": ((), ("BA1", "BS1", "BS2")),
    # FOXN1 (GN113) / JAK3 (GN121) corrections documents: PM1 caveat "variant
    # must not meet BS1, BS2, or BA1".
    "FOXN1": ((), ("BA1", "BS1", "BS2")),
    "JAK3": ((), ("BA1", "BS1", "BS2")),
    # RASopathy VCEP v2.3.0 (PM1 / PM5 general text): "PM1 and PM5 may be used in
    # conjunction at moderate levels, however, PM1 may not be applied if PM5_Strong
    # is applied to avoid overweighting."
    **{g: ((), ("PM5:Strong",)) for g in (
        "BRAF", "HRAS", "KRAS", "LZTR1", "MAP2K1", "MAP2K2", "MRAS", "NRAS", "PPP1CB",
        "PTPN11", "RAF1", "RIT1", "RRAS2", "SHOC2", "SOS1", "SOS2")},
    # General text: SCN genes "If PM5_Strong is reached, and the variant falls
    # within a PM1 region, then do not add PM1 with PM5_Strong"; HHT VCEP (ACVRL1 /
    # ENG) "do not use PM1 with PM5_Strong. PM1 can still be combined with PM5".
    **{g: ((), ("PM5:Strong",)) for g in (
        "SCN1A", "SCN2A", "SCN3A", "SCN8A", "ACVRL1", "ENG")},
    # RPE65: "Missense variants that meet BS1 or BA1 should not be eligible".
    "RPE65": ((), ("BA1", "BS1")),
    # PAH (GN006): "Do not apply if PP3_Strong applies".
    "PAH": ((), ("PP3:Strong",)),
    # PAX6 (GN162): PM1 "Do not apply this code if the variant meets BS1"; PM5 "Do
    # not combine with PM1 - use this code preferentially".
    "PAX6": ((), ("BS1", "PM5")),
}

# PM1 downgraded to Supporting in these residue ranges when any of the listed
# criteria is met. RYR1 (MHS VCEP, GN012): N-terminal 1-552 and central
# 2101-2458 regions — "if PS1/PM5 applicable then PM1 should be used at
# supporting".
PM1_DOWNGRADE_WITH: dict[str, tuple[tuple[tuple[int, int], ...], tuple[str, ...]]] = {
    "RYR1": (((1, 552), (2101, 2458)), ("PS1", "PM5")),
}

# Criteria not used together with PM1 at Strong. FBN1 (GN022): Cys in cbEGF
# domains -> PM1_Strong; "PM5/PS1 should not be used when this argument applies".
PM1_STRONG_EXCLUDES: dict[str, tuple[str, ...]] = {
    "FBN1": ("PS1", "PM5"),
}

# Substitutions (ref, alt; 1-letter) for which PM1 is not applied. FBN1
# (GN022): "N to S substitution in the second N of the consensus sequence and G
# to A might be tolerated, PM1 should not be used in these cases". The residue
# list does not distinguish the first from the second N of the cbEGF consensus,
# so N>S is withheld at every listed Asn (conservative).
PM1_TOLERATED_SUBSTITUTIONS: dict[str, frozenset[tuple[str, str]]] = {
    "FBN1": frozenset({("N", "S"), ("G", "A")}),
}


class PM1Hotspots:
    """VCEP PM1 hotspot regions per gene, loaded once from the TSV.

    A missing file degrades to "no curated data" (every gene resolves to no
    hotspot / not not-applicable), so the evaluator falls back to its statistical
    hotspot heuristic for every gene.
    """

    def __init__(self, tsv_path: Path) -> None:
        # gene -> list of (strength, ranges:list[(a,b)], residues:frozenset[int],
        # alt_aa:frozenset[str]); alt_aa restricts the row to substitutions that
        # introduce one of these residues (empty = any substitution).
        self._by_gene: dict[str, list[tuple[CriterionStrength, list, frozenset, frozenset]]] = {}
        self._not_applicable: set[str] = set()
        # gene -> disulfide-domain ranges where a Cys-creating missense (alt=Cys)
        # earns PM1_Moderate (FBN1).
        self._cys_creating: dict[str, list[tuple[int, int]]] = {}
        self._load(tsv_path)

    def _load(self, tsv_path: Path) -> None:
        if not tsv_path.exists():
            return
        with tsv_path.open(encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                gene = (row.get("gene_symbol") or "").strip()
                if not gene:
                    continue
                strength_raw = (row.get("strength") or "").strip().lower()
                if strength_raw == "not_applicable":
                    self._not_applicable.add(gene)
                    continue
                if strength_raw == "cys_creating":
                    rngs = _parse_ranges(row.get("regions") or "")
                    if rngs:
                        self._cys_creating.setdefault(gene, []).extend(rngs)
                    continue
                strength = _STRENGTH.get(strength_raw)
                if strength is None:
                    continue
                ranges = _parse_ranges(row.get("regions") or "")
                residues = _parse_residues(row.get("residues") or "")
                if not ranges and not residues:
                    continue
                alt_aa = frozenset((row.get("alt_aa") or "").strip().upper())
                self._by_gene.setdefault(gene, []).append((strength, ranges, residues, alt_aa))

    def is_not_applicable(self, gene: str | None) -> bool:
        """True if the gene's VCEP declared PM1 not applicable (e.g. ABCA4, ATM,
        the RASopathy genes — benign variation throughout / no defined hotspot)."""
        return bool(gene) and gene in self._not_applicable

    def has_gene(self, gene: str | None) -> bool:
        """True if the gene has curated hotspot rows (so the statistical fallback
        should be skipped)."""
        return bool(gene) and gene in self._by_gene

    def lookup(
        self, gene: str | None, position: int | None, alt_aa: str | None = None,
    ) -> CriterionStrength | None:
        """Strongest PM1 strength whose hotspot contains *position*, or None.

        Rows with an ``alt_aa`` restriction (e.g. IL2RG transmembrane residues,
        PM1 only when a charged or polar residue is introduced) match only when
        the variant's alternate residue (1-letter) is in that set."""
        if not gene or position is None:
            return None
        best: CriterionStrength | None = None
        for strength, ranges, residues, alts in self._by_gene.get(gene, ()):
            if alts and (not alt_aa or alt_aa.upper() not in alts):
                continue
            if position in residues or any(a <= position <= b for a, b in ranges):
                if best is None or _RANK[strength] > _RANK[best]:
                    best = strength
        return best

    def has_cys_creating(self, gene: str | None) -> bool:
        return bool(gene) and gene in self._cys_creating

    def in_cys_creating_region(self, gene: str | None, position: int | None) -> bool:
        """True if *position* lies in a disulfide-bonded domain where a
        Cys-creating missense earns PM1_Moderate (FBN1)."""
        if not gene or position is None:
            return False
        return any(a <= position <= b for a, b in self._cys_creating.get(gene, ()))


def _parse_ranges(raw: str) -> list[tuple[int, int]]:
    out: list[tuple[int, int]] = []
    for part in raw.split(";"):
        part = part.strip()
        if not part or "-" not in part:
            continue
        a, _, b = part.partition("-")
        try:
            out.append((int(a), int(b)))
        except ValueError:
            continue
    return out


def _parse_residues(raw: str) -> frozenset[int]:
    out: set[int] = set()
    for tok in raw.split(","):
        tok = tok.strip()
        if tok:
            try:
                out.add(int(tok))
            except ValueError:
                continue
    return frozenset(out)
