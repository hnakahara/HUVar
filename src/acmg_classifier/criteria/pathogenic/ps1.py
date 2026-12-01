"""PS1 — same amino acid change as established pathogenic variant."""
from __future__ import annotations
import re
from acmg_classifier.config import Config
from acmg_classifier.criteria.base import CriterionEvaluator
from acmg_classifier.models.annotation import AnnotationData
from acmg_classifier.models.criteria import CriteriaResult
from acmg_classifier.models.enums import ACMGCriterion, ConsequenceType, CriterionStrength
from acmg_classifier.models.variant import VariantRecord
from acmg_classifier.models.supplement import SupplementEntry


SPLICE_TAG = "[PS1 splice T2:"

# VCEP specifications with their own rule for PS1 at splice sites (CSpec text,
# retrieved June 2026): a different change at the SAME nucleotide as a P/LP splice
# variant, at the strength of the comparator (P -> PS1, LP -> PS1_Moderate where
# the VCEP grants it), without reference to Walker et al. 2023 Table 2. For these
# genes the Table 2 strengths and the ±1,2-dinucleotide comparator are not used.
# The other genes with a splice extension (36) cite Walker et al. 2023 / Table 2.
PS1_SPLICE_VCEP_RULE: frozenset[str] = frozenset({
    "ABCD1",                                      # Peroxisomal VCEP
    "ADA", "DCLRE1C", "IL7R", "JAK3", "RAG1", "RAG2",  # SCID VCEP
    "CDH23", "COCH", "GJB2", "KCNQ4", "MYO15A", "MYO6", "MYO7A", "OTOF",
    "SLC26A4", "TECTA", "USH2A",                  # Hearing Loss VCEP
    "BRCA1", "BRCA2",                             # ENIGMA
    "ATM", "PALB2",                               # HBOP VCEP (PS1 splicing tables)
    "MLH1", "MSH2", "MSH6", "PMS2",               # InSiGHT (non-canonical only)
    "APC", "PTEN", "DICER1",
})
_INTRONIC_C = re.compile(r"c\.[-*]?\d+[+-]\d+")
_CANON_HGVS = re.compile(r"c\.[-*]?\d+([+-])([12])(?![0-9])[ACGT]?")


def canonical_offset(pc) -> tuple[str, int] | None:
    """``(sign, offset)`` of a variant at a canonical ±1,2 splice position
    (from the MANE HGVS c. name), or ``None``."""
    m = _CANON_HGVS.search((pc.hgvs_c or "").split(":")[-1])
    if m:
        return m.group(1), int(m.group(2))
    return None


def _no_protein_change(h) -> bool:
    p = (h.hgvs_p or "").split(":")[-1]
    return not p or p.endswith("=") or p.endswith("=)")


_RANK = {
    CriterionStrength.SUPPORTING: 1,
    CriterionStrength.MODERATE: 2,
    CriterionStrength.STRONG: 3,
}


def _ps1_strength(hits) -> CriterionStrength:
    """PS1 strength from the comparator's ClinVar classification (ClinGen SVI).

    Strong when at least one same-change comparator is classified Pathogenic
    (or the P-containing aggregate 'Pathogenic/Likely pathogenic'); Moderate
    when every comparator is only Likely pathogenic. Without this tiering PS1
    always fired at its Strong default, over-weighting LP-only comparators.
    """
    has_pathogenic = any(
        "pathogenic" in (h.clinical_significance or "").lower()
        and (h.clinical_significance or "").lower() != "likely pathogenic"
        for h in hits
    )
    return CriterionStrength.STRONG if has_pathogenic else CriterionStrength.MODERATE


def _src(hits) -> str:
    """Evidence label of the comparator source(s): ClinVar and / or eRepo."""
    erepo = any((h.variation_id or "").startswith("eRepo:") for h in hits)
    clinvar = any(not (h.variation_id or "").startswith("eRepo:") for h in hits)
    return "ClinVar + eRepo" if erepo and clinvar else "eRepo" if erepo else "ClinVar"


def _cap(strength: CriterionStrength, ceiling: CriterionStrength | None) -> CriterionStrength:
    """Clamp a PS1 strength to the gene's VCEP ceiling (e.g. RMRP → Supporting)."""
    if ceiling is None or _RANK[strength] <= _RANK[ceiling]:
        return strength
    return ceiling


def _variant_key(h):
    """Distinct-variant key of a ClinVar comparator (genomic allele, else its
    VariationID / cDNA HGVS)."""
    if h.pos and h.ref and h.alt:
        return (h.chrom, int(h.pos), h.ref, h.alt)
    return h.variation_id or h.hgvs_c


def _aa_ref_alt(amino_acids: str | None) -> tuple[str, str] | None:
    """The 1-letter (ref, alt) from a VEP ``amino_acids`` "X/Y" missense field,
    or None when it is absent or not a single-residue substitution."""
    if not amino_acids or "/" not in amino_acids:
        return None
    ref, _, alt = amino_acids.partition("/")
    ref, alt = ref.strip(), alt.strip()
    if len(ref) == 1 and len(alt) == 1:
        return ref, alt
    return None


class PS1Evaluator(CriterionEvaluator):
    rule_numbered = True  # VCEP / ClinVar positions on MANE Select (see base)

    def __init__(self, cfg: Config) -> None:
        self._cfg = cfg
        # Per-gene PS1 spec: some VCEPs restrict the splice extension to
        # non-canonical splice nucleotides (InSiGHT MMR genes).
        from acmg_classifier.criteria.ps1_genes import PS1Spec
        self._spec = PS1Spec(cfg.disease_prevalence_tsv)
        # SCN paralogue amino-acid alignment (PS1 analogous-residue route).
        from acmg_classifier.criteria.ps1_paralog import PS1ParalogMap
        self._paralog_map = PS1ParalogMap(cfg.ps1_paralog_map_tsv)

    @property
    def _min_stars(self) -> int:
        v = getattr(self._cfg, "ps1_min_stars", 2)
        return v if isinstance(v, int) and v >= 0 else 2

    def evaluate(
        self,
        variant: VariantRecord,
        annotation: AnnotationData,
        supplement: list[SupplementEntry] | None = None,
    ) -> CriteriaResult:
        # PS1 has two routes:
        #  * Missense -> the amino-acid rule: a DIFFERENT nucleotide change
        #    producing the SAME amino-acid substitution as a known pathogenic
        #    variant (matched on hgvs_p).
        #  * Splice / intronic -> the ClinGen SVI splicing extension: these have
        #    no protein change, so the amino-acid rule can never fire. Instead a
        #    DIFFERENT nucleotide change at the SAME splice-site position is
        #    recognised as having the same predicted splicing effect (matched on
        #    genomic position).
        pc = annotation.primary_consequence
        if pc is None:
            return CriteriaResult.not_met(ACMGCriterion.PS1, "No primary consequence")

        # VCEP gate: a VCEP that declined PS1 for the gene withholds it (CDH1).
        if self._spec.is_not_applicable(pc.gene_symbol):
            return CriteriaResult.not_met(
                ACMGCriterion.PS1, f"{pc.gene_symbol}: VCEP designates PS1 not applicable"
            )

        if pc.consequence == ConsequenceType.MISSENSE:
            # VCEPs whose PS1 (amino-acid rule) needs splicing ruled out for the
            # variant under curation (general "VCEP Specifications" text).
            from acmg_classifier.criteria.pm5_conditions import PS1_SPLICE
            gate = PS1_SPLICE.get(pc.gene_symbol or "")
            sp = annotation.splice
            if (gate and sp and sp.is_available and sp.max_delta is not None
                    and sp.tool in ("spliceai", "openspliceai")):
                cut, mode = gate
                ok = sp.max_delta < cut if mode == "max" else sp.max_delta <= cut
                if not ok:
                    return CriteriaResult.not_met(
                        ACMGCriterion.PS1,
                        f"{pc.gene_symbol} VCEP: candidate predicted to affect splicing "
                        f"({sp.tool} max_delta={sp.max_delta:.2f}, cutoff {cut:g}); "
                        "PS1 (same amino-acid change) not applied",
                    )
            return self._evaluate_missense(variant, pc)
        if pc.consequence in (
            ConsequenceType.SPLICE_ACCEPTOR,
            ConsequenceType.SPLICE_DONOR,
            ConsequenceType.SPLICE_REGION,
            ConsequenceType.INTRON,
            ConsequenceType.SYNONYMOUS,
        ):
            return self._evaluate_splice(variant, pc)
        return CriteriaResult.not_met(ACMGCriterion.PS1, "Not a missense or splice variant")

    def _comparator_splice(self, h) -> float | None:
        """Precomputed SpliceAI max delta of a ClinVar comparator, or None (no
        SpliceAI files / another splice tool / no coordinates)."""
        if not getattr(self, "_splice_lookup_ready", False):
            self._splice_lookup_ready = True
            self._splice_lookup = None
            try:
                from acmg_classifier.models.enums import SpliceTool
                if getattr(self._cfg, "splice_tool", None) == SpliceTool.SPLICEAI:
                    from acmg_classifier.local_db.splice.spliceai_predictor import (
                        SpliceAIPredictor,
                    )
                    pred = SpliceAIPredictor(self._cfg.spliceai_vcf,
                                             self._cfg.spliceai_indel_vcf)
                    self._splice_lookup = pred if pred.is_available() else None
            except Exception:  # noqa: BLE001 — optional resource
                self._splice_lookup = None
        if self._splice_lookup is None or not (
                getattr(h, "chrom", None) and getattr(h, "pos", None)
                and getattr(h, "ref", None) and getattr(h, "alt", None)):
            return None
        try:
            v = VariantRecord(chrom=h.chrom, pos=int(h.pos), ref=h.ref, alt=h.alt,
                              assembly=self._cfg.assembly)
            sc = self._splice_lookup.predict(v)
            return sc.max_delta if sc.is_available else None
        except Exception:  # noqa: BLE001
            return None

    def _evaluate_missense(self, variant: VariantRecord, pc) -> CriteriaResult:
        # Same amino-acid change at the same codon via a DIFFERENT nucleotide.
        # Exclude the variant itself by genomic coordinate so it cannot "match
        # itself". Config.ps1_min_stars (default 2): the prior assertion must be a multi-submitter or expert-reviewed record.
        from acmg_classifier.local_db.clinvar_sqlite import query_same_aa_change
        hits = query_same_aa_change(
            self._cfg.clinvar_sqlite,
            pc.gene_symbol,
            pc.hgvs_p,
            exclude_chrom=variant.chrom,
            exclude_pos=variant.pos,
            exclude_ref=variant.ref,
            exclude_alt=variant.alt,
            min_stars=self._min_stars,
        )
        # eRepo (VCEP-classified) P / LP variants with the same amino-acid change
        # that ClinVar does not return at the required stars.
        from acmg_classifier.criteria.vcep_comparators import erepo_same_aa_comparators
        def _allele(h):
            return (str(h.chrom).removeprefix("chr"), int(h.pos), h.ref, h.alt) \
                if h.chrom is not None and h.pos else None
        seen = {_allele(h) for h in hits}
        hits = list(hits) + [
            h for h in erepo_same_aa_comparators(
                pc.gene_symbol, pc.hgvs_p, variant.assembly.value,
                exclude=f"{variant.chrom}:{variant.pos}:{variant.ref}:{variant.alt}")
            if _allele(h) not in seen]
        from acmg_classifier.criteria.vcep_comparators import filter_comparators
        hits, vcep_note = filter_comparators(
            pc.gene_symbol, "PS1", hits, variant.assembly.value,
        )
        # VCEPs that require the comparison variant not to cause a splicing defect.
        from acmg_classifier.criteria.pm5_conditions import PS1_COMPARATOR_SPLICE_MAX
        comp_max = PS1_COMPARATOR_SPLICE_MAX.get(pc.gene_symbol or "")
        if hits and comp_max is not None:
            kept, dropped, unknown = [], 0, 0
            for h in hits:
                sc = self._comparator_splice(h)
                if sc is None:
                    unknown += 1
                elif sc > comp_max:
                    dropped += 1
                    continue
                kept.append(h)
            parts = []
            if dropped:
                parts.append(f"{dropped} comparator(s) excluded: SpliceAI > {comp_max:g}")
            if unknown:
                parts.append(f"comparator splice not assessed for {unknown}")
            if parts:
                vcep_note = "; ".join(x for x in (vcep_note, "; ".join(parts)) if x)
            hits = kept
        if hits:
            ids = ", ".join(h.variation_id or "" for h in hits[:3])
            note = f" [{vcep_note}]" if vcep_note else ""
            # VCEPs where several LP comparators add up ("1 pathogenic or 2 likely
            # pathogenic variants" -> Strong: LGMD genes, F8/F9, ACADVL).
            from acmg_classifier.criteria.comparator_tiers import (
                PS1_RULES, count_distinct, tier_strength,
            )
            rule = PS1_RULES.get(pc.gene_symbol or "")
            if rule is not None:
                n_p, n_lp = count_distinct(hits, _variant_key)
                tiered, text = tier_strength(rule, n_p, n_lp)
                if tiered is not None:
                    strength = _cap(tiered, self._spec.max_strength(pc.gene_symbol))
                    return CriteriaResult.met(
                        ACMGCriterion.PS1, strength,
                        f"{_src(hits)} same AA (different nucleotide), {text}: {ids}{note}")
            strength = _cap(_ps1_strength(hits), self._spec.max_strength(pc.gene_symbol))
            evidence = (
                f"{_src(hits)} same AA (different nucleotide), comparator {strength.value}: "
                f"{ids}{note}"
            )
            return CriteriaResult.met(ACMGCriterion.PS1, strength, evidence)

        # Paralogue (analogous-residue) route: a VCEP may grant PS1 from the same
        # amino-acid change at the ANALOGOUS residue of a sibling gene — RASopathy
        # groups (HRAS/KRAS/NRAS/MRAS/RIT1/RRAS2, BRAF/RAF1, MAP2K1/MAP2K2,
        # SOS1/SOS2) and HBA2/HBA1. Only consulted when the same-gene rule did not
        # fire. HBA2/HBA1 share their residue numbering; the RASopathy groups do
        # not (MAP2K2 = MAP2K1 + 4 in the kinase core, SOS1 p.Met269 = SOS2
        # p.Met267, HRAS p.Gly12 = MRAS p.Gly22 = RIT1 p.Gly30, BRAF p.Asp594 =
        # RAF1 p.Asp486), so a group present in the alignment table is translated
        # through it (a residue aligned to a gap has no analogue).
        siblings = self._spec.paralog_group(pc.gene_symbol)
        if siblings:
            # No self-exclusion / codon-proximity guard for paralogues: the hit is
            # in a DIFFERENT gene (different chromosome), so it can never be the
            # variant itself and the same-codon proximity rule does not apply.
            para = []
            aligned = self._paralog_map.has_gene(pc.gene_symbol)
            sib_aa = _aa_ref_alt(pc.amino_acids)
            for sib in siblings:
                if aligned and self._paralog_map.has_gene(sib):
                    spos = self._paralog_map.analogs(
                        pc.gene_symbol, pc.protein_position).get(sib)
                    if spos is None or not sib_aa:
                        continue
                    from acmg_classifier.local_db.clinvar_sqlite import (
                        query_paralog_aa_change,
                    )
                    para.extend(query_paralog_aa_change(
                        self._cfg.clinvar_sqlite, sib, f"{sib_aa[0]}{spos}{sib_aa[1]}",
                        min_stars=self._min_stars,
                    ))
                    continue
                para.extend(query_same_aa_change(
                    self._cfg.clinvar_sqlite, sib, pc.hgvs_p, min_stars=self._min_stars,
                ))
            if para:
                fixed = self._spec.paralog_strength(pc.gene_symbol)
                strength = fixed if fixed is not None else _cap(
                    _ps1_strength(para), self._spec.max_strength(pc.gene_symbol)
                )
                evidence = (
                    f"ClinVar same AA in paralogue gene ({', '.join(siblings)}), "
                    f"{strength.value}: {', '.join(h.variation_id or '' for h in para[:3])}"
                )
                return CriteriaResult.met(ACMGCriterion.PS1, strength, evidence)

        # Paralogue alignment route: the same amino-acid change at the ANALOGOUS
        # residue of a paralogue, translated via the alignment table.
        #  * SCN1A/2A/3A/8A (GN067-070): >=2 paralogue Pathogenic → PS1_Strong;
        #    a single P/LP → PS1_Supporting.
        #  * KCNQ1 (GN112): a Pathogenic KCNQ2 same-AA variant → PS1_Moderate
        #    (fixed; LP-only does not qualify). The fixed strength is taken from
        #    ps1_paralog_strength.
        aa = _aa_ref_alt(pc.amino_acids)
        if aa and not siblings and self._paralog_map.has_gene(pc.gene_symbol):
            from acmg_classifier.local_db.clinvar_sqlite import query_paralog_aa_change
            ref, alt = aa
            analogs = self._paralog_map.analogs(pc.gene_symbol, pc.protein_position)
            path_genes: set[str] = set()
            any_plp: list = []
            for sib, spos in analogs.items():
                hits = query_paralog_aa_change(
                    self._cfg.clinvar_sqlite, sib, f"{ref}{spos}{alt}", min_stars=self._min_stars,
                )
                for h in hits:
                    any_plp.append(h)
                    sig = (h.clinical_significance or "").lower()
                    if "pathogenic" in sig and sig != "likely pathogenic":
                        path_genes.add(sib)
            fixed = self._spec.paralog_strength(pc.gene_symbol)
            strength = None
            if fixed is not None:
                # KCNQ1: requires a Pathogenic paralogue hit (not LP-only).
                if path_genes:
                    strength = fixed
            elif any_plp:
                strength = (CriterionStrength.STRONG if len(path_genes) >= 2
                            else CriterionStrength.SUPPORTING)
            if strength is not None:
                strength = _cap(strength, self._spec.max_strength(pc.gene_symbol))
                ids = ", ".join(h.variation_id or "" for h in any_plp[:3])
                return CriteriaResult.met(
                    ACMGCriterion.PS1, strength,
                    f"ClinVar same AA at analogous paralogue residue "
                    f"({len(path_genes)} paralogue P / {len(any_plp)} P-LP), "
                    f"{strength.value}: {ids}",
                )

        return CriteriaResult.not_met(
            ACMGCriterion.PS1,
            f"No ClinVar >={self._min_stars} star same-AA hit (excluding self)"
            + (f" [{vcep_note}]" if vcep_note else ""),
        )

    def _evaluate_splice(self, variant: VariantRecord, pc) -> CriteriaResult:
        # PS1's splice extension is opt-in per VCEP. Genes whose PS1 is the
        # original missense-only ACMG rule (no splice extension — e.g. GAA, the
        # HCM genes) must NOT receive PS1 for a splice/intronic variant.
        mode = self._spec.splice_mode(pc.gene_symbol)
        if not mode:
            return CriteriaResult.not_met(
                ACMGCriterion.PS1,
                f"{pc.gene_symbol}: PS1 is missense-only (no splice extension)",
            )
        # A "noncanonical" extension excludes canonical ±1/±2 sites
        # (SPLICE_DONOR / SPLICE_ACCEPTOR) — those are PVS1 territory.
        if mode == "noncanonical" and pc.consequence in (
            ConsequenceType.SPLICE_ACCEPTOR,
            ConsequenceType.SPLICE_DONOR,
        ):
            return CriteriaResult.not_met(
                ACMGCriterion.PS1,
                f"{pc.gene_symbol}: PS1 splice limited to non-canonical sites "
                "(canonical ±1/±2 is PVS1)",
            )

        from acmg_classifier.criteria.ps1_splice_motif import MOTIF_GENES
        if pc.gene_symbol in MOTIF_GENES:
            return self._evaluate_splice_motif(variant, pc)

        # Comparators (ClinGen SVI splicing, Walker et al. 2023, Table 2):
        #  * a different nucleotide change at the SAME position as a P/LP variant;
        #  * for a variant at a canonical ±1,2 position, also a P/LP variant at the
        #    other base of the same ±1,2 dinucleotide.
        # Comparators elsewhere in the splice motif are not used. The strength
        # depends on PVS1 / PP3 of the variant and is set by the registry
        # (``apply_ps1_splice_table2``) once those are final; here a provisional
        # Strong (Pathogenic comparator) / Moderate (LP only) is returned with a
        # machine-readable tag.
        from acmg_classifier.local_db.clinvar_sqlite import (
            query_same_splice_site, query_splice_dinucleotide_partner,
        )
        hits = query_same_splice_site(
            self._cfg.clinvar_sqlite,
            pc.gene_symbol,
            variant.chrom, variant.pos, variant.ref, variant.alt,
            min_stars=self._min_stars,
        )
        if pc.consequence == ConsequenceType.SYNONYMOUS:
            # Exonic variant: only comparators that act through splicing (no
            # amino-acid change) predict the same splicing event.
            hits = [h for h in hits if _no_protein_change(h)]
        canon = canonical_offset(pc)
        vcep_rule = pc.gene_symbol in PS1_SPLICE_VCEP_RULE
        if (not vcep_rule and canon is not None
                and len(variant.ref) == 1 and len(variant.alt) == 1):
            seen = {h.variation_id for h in hits}
            hits += [h for h in query_splice_dinucleotide_partner(
                self._cfg.clinvar_sqlite, pc.gene_symbol, variant.chrom, variant.pos,
                canon[0], canon[1], min_stars=self._min_stars,
            ) if h.variation_id not in seen]
        from acmg_classifier.criteria.vcep_comparators import filter_comparators
        hits, vcep_note = filter_comparators(
            pc.gene_symbol, "PS1", hits, variant.assembly.value,
        )
        if not hits:
            return CriteriaResult.not_met(
                ACMGCriterion.PS1,
                f"No ClinVar >={self._min_stars} star same-splice-site P/LP hit"
                + (f" [{vcep_note}]" if vcep_note else ""),
            )
        provisional = _ps1_strength(hits)
        comp = "P" if provisional == CriterionStrength.STRONG else "LP"
        is_canon = canon is not None or pc.consequence in (
            ConsequenceType.SPLICE_DONOR, ConsequenceType.SPLICE_ACCEPTOR)
        site = "vcep" if vcep_rule else ("canonical" if is_canon else "noncanonical")
        strength = _cap(provisional, self._spec.max_strength(pc.gene_symbol))
        evidence = (
            f"ClinVar same splice-site position (different nucleotide"
            f"{'; same ±1,2 dinucleotide' if canon is not None and not vcep_rule else ''}"
            f"{'; VCEP splice rule' if vcep_rule else ''}), "
            f"comparator {comp}: " + ", ".join(h.variation_id or "" for h in hits[:3])
            + f" {SPLICE_TAG}{site}:{comp}]"
            + (f" [{vcep_note}]" if vcep_note else "")
        )
        return CriteriaResult.met(ACMGCriterion.PS1, strength, evidence)

    def _evaluate_splice_motif(self, variant: VariantRecord, pc) -> CriteriaResult:
        """BMPR2: PS1_Moderate (Pathogenic) / PS1_Supporting (Likely pathogenic)
        for a variant in the same splice donor/acceptor motif as the comparator
        (see :mod:`acmg_classifier.criteria.ps1_splice_motif`)."""
        from acmg_classifier.criteria.ps1_splice_motif import motif_of, same_transcript
        from acmg_classifier.local_db.clinvar_sqlite import query_plp_window
        if pc.consequence == ConsequenceType.MISSENSE:
            return CriteriaResult.not_met(ACMGCriterion.PS1, "Not a splice variant")
        motif = motif_of(pc.hgvs_c, pc.transcript_id)
        if motif is None:
            return CriteriaResult.not_met(
                ACMGCriterion.PS1,
                f"{pc.gene_symbol}: not in a splice donor (last 3 exonic bases, +3..+6) or "
                "acceptor (first exonic base, -20..-3) motif",
            )
        hits = []
        for h in query_plp_window(self._cfg.clinvar_sqlite, pc.gene_symbol, variant.chrom,
                                  variant.pos, min_stars=self._min_stars):
            if (str(h.pos), h.ref, h.alt) == (str(variant.pos), variant.ref, variant.alt):
                continue
            if not same_transcript(h.hgvs_c, pc.transcript_id):
                continue
            if motif_of(h.hgvs_c, pc.transcript_id) != motif:
                continue
            if not _INTRONIC_C.search((h.hgvs_c or "").split(":")[-1]) and not _no_protein_change(h):
                continue  # exonic comparator acting through the protein
            hits.append(h)
        from acmg_classifier.criteria.vcep_comparators import filter_comparators
        hits, vcep_note = filter_comparators(pc.gene_symbol, "PS1", hits, variant.assembly.value)
        kind = "donor" if motif[0] == "D" else "acceptor"
        if not hits:
            return CriteriaResult.not_met(
                ACMGCriterion.PS1,
                f"No ClinVar >={self._min_stars} star P/LP variant in the same splice {kind} motif"
                + (f" [{vcep_note}]" if vcep_note else ""),
            )
        strength = (CriterionStrength.MODERATE
                    if _ps1_strength(hits) == CriterionStrength.STRONG
                    else CriterionStrength.SUPPORTING)
        comp = "P" if strength == CriterionStrength.MODERATE else "LP"
        return CriteriaResult.met(
            ACMGCriterion.PS1, strength,
            f"{pc.gene_symbol} VCEP: same splice {kind} motif as a ClinVar {comp} variant "
            f"(P -> PS1_Moderate, LP -> PS1_Supporting): "
            + ", ".join(f"{h.variation_id} {(h.hgvs_c or '').split(':')[-1]}" for h in hits[:3])
            + f" {SPLICE_TAG}vcep:{comp}]",
        )

