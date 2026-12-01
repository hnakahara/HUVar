"""Restrict PS1/PM5 comparators to VCEP-classified variants where the VCEP requires it.

For the genes listed in ``resources/shared/vcep_comparator_rules.tsv`` (built by
``scripts/build_vcep_comparator_rules.py`` from the CSpec texts), the previously
established pathogenic variant must have been classified by the VCEP. A ClinVar
comparator is accepted only when

* it is a ClinGen expert-panel record in ClinVar (review status >= 3 stars), or
* it is classified P/LP in the eRepo snapshot
  (``resources/<assembly>/erepo_classifications_<hg>.tsv``),

and, when the VCEP adds conditions, it was not itself classified using PS1/PM5
(``exclude_codes``, checked on the eRepo met codes) and its pathogenicity is at
the protein level, i.e. it was not classified through PVS1 (``protein_level``), and, for LDLR and DICER1, only Pathogenic (not Likely
pathogenic) comparators are accepted (``pathogenic_only``).
"""
from __future__ import annotations

import csv
import re
from functools import lru_cache
from pathlib import Path
from typing import NamedTuple, Optional

from acmg_classifier.models.annotation import ClinVarRecord

# parents: [0]=criteria [1]=acmg_classifier [2]=src [3]=repo
_REPO = Path(__file__).resolve().parents[3]
_RULES = _REPO / "resources" / "shared" / "vcep_comparator_rules.tsv"


class Rule(NamedTuple):
    exclude_codes: frozenset[str]
    protein_level: bool
    pathogenic_only: bool = False


def _strip_chr(c: str) -> str:
    return c[3:] if c.lower().startswith("chr") else c


@lru_cache(maxsize=2)
def load_rules(path: Path = _RULES) -> dict[tuple[str, str], Rule]:
    out: dict[tuple[str, str], Rule] = {}
    if not path.exists():
        return out
    with path.open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if (r.get("comparator") or "").strip() != "vcep":
                continue
            out[(r["gene"].strip(), r["criterion"].strip())] = Rule(
                frozenset(c.strip() for c in (r.get("exclude_codes") or "").split(",") if c.strip()),
                (r.get("protein_level") or "0").strip() == "1",
                (r.get("pathogenic_only") or "0").strip() == "1",
            )
    return out


@lru_cache(maxsize=4)
def load_erepo(assembly: str) -> dict[str, tuple[str, frozenset[str]]]:
    """``{chrom-stripped variant key: (assertion, base met codes)}`` for the snapshot."""
    hg = "hg38" if assembly == "GRCh38" else "hg19"
    path = _REPO / "resources" / assembly / f"erepo_classifications_{hg}.tsv"
    out: dict[str, tuple[str, frozenset[str]]] = {}
    if not path.exists():
        return out
    with path.open(encoding="utf-8") as fh:
        rows = csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t")
        for r in rows:
            chrom, pos, ref, alt = r["variant_id"].split(":")
            codes = frozenset(c.split("_")[0].strip() for c in (r.get("met_codes") or "").split(",") if c.strip())
            out[f"{_strip_chr(chrom)}:{pos}:{ref}:{alt}"] = (r["assertion"], codes)
    return out


def requires_vcep_comparator(gene: Optional[str], criterion: str) -> Optional[Rule]:
    if not gene:
        return None
    return load_rules().get((gene, criterion))


def filter_comparators(
    gene: Optional[str], criterion: str, hits: list[ClinVarRecord], assembly: str,
) -> tuple[list[ClinVarRecord], Optional[str]]:
    """Return ``(accepted_hits, note)``; ``note`` is None when no VCEP rule applies."""
    rule = requires_vcep_comparator(gene, criterion)
    if rule is None:
        return hits, None
    erepo = load_erepo(assembly)
    kept: list[ClinVarRecord] = []
    for h in hits:
        key = (f"{_strip_chr(str(h.chrom))}:{h.pos}:{h.ref}:{h.alt}"
               if h.chrom is not None and h.pos is not None else None)
        rec = erepo.get(key) if key else None
        if rec is not None:
            assertion, codes = rec
            if "Pathogenic" not in assertion:
                continue  # VCEP did not classify it P/LP
            if rule.pathogenic_only and assertion.strip().lower() != "pathogenic":
                continue  # VCEP accepts Pathogenic comparators only (LDLR, DICER1)
            if rule.exclude_codes & codes:
                continue  # classified using PS1/PM5 itself
            if rule.protein_level and "PVS1" in codes:
                continue  # pathogenic through a splicing / null effect
            kept.append(h)
        elif (h.star_rating or 0) >= 3:
            if rule.pathogenic_only and (h.clinical_significance or "").strip().lower() != "pathogenic":
                continue
            kept.append(h)  # ClinVar expert-panel record not in the eRepo snapshot
    note = (f"{gene} VCEP requires a VCEP-classified comparator: "
            f"{len(kept)}/{len(hits)} ClinVar comparator(s) accepted")
    return kept, note


_P_MISSENSE = re.compile(r"^p\.\(?([A-Z][a-z]{2}\d+[A-Z][a-z]{2})\)?$")


def _protein_key(hgvs_p: Optional[str]) -> Optional[str]:
    """``Arg12Cys`` from ``NP_x:p.Arg12Cys`` / ``p.(Arg12Cys)``; None unless a
    single-residue missense change."""
    if not hgvs_p:
        return None
    m = _P_MISSENSE.match(hgvs_p.split(":")[-1].strip())
    if not m or m.group(1).endswith("Ter"):
        return None
    return m.group(1)


@lru_cache(maxsize=4)
def load_erepo_by_protein(assembly: str) -> dict[tuple[str, str], tuple[tuple[str, str, str], ...]]:
    """``{(gene, "Arg12Cys"): ((variant_id, assertion, hgvs_c), ...)}`` for the eRepo
    variants with a Pathogenic / Likely pathogenic record and no benign record,
    from the ``hgvs_p`` column of the snapshot."""
    hg = "hg38" if assembly == "GRCh38" else "hg19"
    path = _REPO / "resources" / assembly / f"erepo_classifications_{hg}.tsv"
    out: dict[tuple[str, str], list[tuple[str, str, str]]] = {}
    if not path.exists():
        return {}
    with path.open(encoding="utf-8") as fh:
        rows = csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t")
        for r in rows:
            key = _protein_key(r.get("hgvs_p"))
            calls = [a.strip() for a in (r.get("assertion") or "").split("|") if a.strip()]
            plp = [a for a in calls if "pathogenic" in a.lower()]
            # Usable when some record is P / LP and none is benign (a later VUS
            # record of another curation does not cancel the VCEP's P / LP).
            if key is None or not plp or any("benign" in a.lower() for a in calls):
                continue
            assertion = ("Pathogenic" if any(a.lower() == "pathogenic" for a in plp)
                         else "Likely pathogenic")
            out.setdefault((r["gene"], key), []).append(
                (r["variant_id"], assertion, r.get("hgvs_c") or ""))
    return {k: tuple(v) for k, v in out.items()}


def erepo_same_aa_comparators(
    gene: Optional[str], hgvs_p: Optional[str], assembly: str, exclude: Optional[str] = None,
) -> list[ClinVarRecord]:
    """eRepo P / LP variants with the same amino-acid change as ``hgvs_p`` in
    ``gene`` (a different nucleotide change), as PS1 comparators. A VCEP that
    classified such a variant usually used it for PS1 even when its ClinVar
    record has fewer than the required stars or is not yet updated (11-30
    snapshot: GCK, PAX6). ``exclude`` is the evaluated variant's key
    ``chrom:pos:ref:alt`` (with or without "chr")."""
    key = _protein_key(hgvs_p)
    if not gene or key is None:
        return []
    ex = None
    if exclude:
        c, p, r, a = exclude.split(":")
        ex = f"{_strip_chr(c)}:{p}:{r}:{a}"
    out: list[ClinVarRecord] = []
    for vid, assertion, hgvs_c in load_erepo_by_protein(assembly).get((gene, key), ()):
        chrom, pos, ref, alt = vid.split(":")
        if ex is not None and f"{_strip_chr(chrom)}:{pos}:{ref}:{alt}" == ex:
            continue
        out.append(ClinVarRecord(
            variation_id=f"eRepo:{gene}:{hgvs_c}", clinical_significance=assertion,
            review_status="reviewed by expert panel (ClinGen eRepo)", star_rating=3,
            gene_symbol=gene, hgvs_c=hgvs_c, hgvs_p=f"p.{key}",
            chrom=chrom, pos=int(pos), ref=ref, alt=alt))
    return out


_C_CODING = re.compile(r"c\.(\d+)")


@lru_cache(maxsize=1)
def erepo_plp_codons() -> dict[str, tuple[tuple[int, str], ...]]:
    """``{gene: ((codon, hgvs_c), ...)}`` for the eRepo variants with a Pathogenic /
    Likely pathogenic record and no benign record, placed at the codon of their
    first coding c. position (a canonical splice variant at c.976-1 sits at the
    codon of c.976). UTR / non-coding variants are skipped. Protein positions do
    not depend on the genome build, so the GRCh38 snapshot is read (GRCh37 when
    it is the only one present)."""
    path = None
    for asm, hg in (("GRCh38", "hg38"), ("GRCh37", "hg19")):
        cand = _REPO / "resources" / asm / f"erepo_classifications_{hg}.tsv"
        if cand.exists():
            path = cand
            break
    if path is None:
        return {}
    out: dict[str, list[tuple[int, str]]] = {}
    with path.open(encoding="utf-8") as fh:
        rows = csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t")
        for r in rows:
            calls = [a.strip() for a in (r.get("assertion") or "").split("|") if a.strip()]
            if not any("pathogenic" in a.lower() for a in calls) or any(
                    "benign" in a.lower() for a in calls):
                continue
            hgvs_c = (r.get("hgvs_c") or "").strip()
            m = _C_CODING.match(hgvs_c)
            if m is None:
                continue
            out.setdefault(r["gene"], []).append(((int(m.group(1)) + 2) // 3, hgvs_c))
    return {k: tuple(v) for k, v in out.items()}


def erepo_plp_in_codons(gene: Optional[str], lo: int, hi: int,
                        exclude_hgvs_c: Optional[str] = None) -> list[str]:
    """HGVS c. of the eRepo P / LP variants of ``gene`` placed in codons
    ``lo``-``hi`` (inclusive), excluding ``exclude_hgvs_c`` (the evaluated
    variant; a transcript prefix is ignored)."""
    if not gene:
        return []
    ex = (exclude_hgvs_c or "").split(":")[-1]
    return [c for codon, c in erepo_plp_codons().get(gene, ())
            if lo <= codon <= hi and c != ex]
