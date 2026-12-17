"""
PS3 -- well-established functional studies show a damaging effect.

Evidence sources (in priority order):
1. Curator-supplied supplement (user curation or the eRepo supplement) — any strength.
   PS3 applied by a ClinGen expert panel to the variant in ClinVar (>=3 stars) is NOT
   imported (unlike PS4 / PP1 / BS2): functional evidence must come from the curator
   or from the assay data below, not from the panel's own code for the variant.
2a. Variant-level codes from the VCEPs' functional-evidence files (TP53 Table S3,
   OTC yeast complementation, GALT activity table, PAH, IDUA Appendix 3;
   criteria/functional_assays.py, policy ``vcep_table``).
2b. TP53 missense variants absent from Table S3, opt-in (--with-tp53-functional; NCI
   TP53 Database terms are non-commercial): the TP53 VCEP functional flowchart on
   systematic assay data (Kato / Giacomelli / Kotler / Kawaguchi;
   criteria/tp53_functional.py). When such data exist for the variant, text mining
   is not used.
2c. Calibrated functional assays (criteria/functional_assays.py): ENIGMA Table 9 for
   BRCA1/2, otherwise MaveDB clinical calibrations (Brnich 2019 OddsPath strengths,
   per-gene VCEP rules). Used for TP53 when the NCI data are off or lack the variant.
   When the variant was assessed (PS3, BS3 or indeterminate), text mining is not used.
3. Text mining of ClinVar submissions describing a damaging wet-lab assay,
   including the narrative of expert-panel submissions. ACMG codes are removed from
   the texts first, so a cited "PS3" never counts by itself: the evidence is the
   study the text describes. A sentence reporting a normal, wild-type-like or
   conflicting result is not counted. Evidence is counted by DISTINCT PMIDs cited in
   the functional sentences themselves, guideline papers excluded (so several
   submissions citing the same study count once) and is capped at Supporting:
   the assay validation required by Brnich et al. 2019 (positive/negative
   controls, OddsPath) cannot be assessed from submission text. Benchmark mode
   (exclude_self_expert_panel) drops the PMIDs mined from expert-panel narratives.
   A text-mined PS3 is suppressed when BS3 is met (registry,
   _apply_bs3_text_ps3_exclusion).
"""
from __future__ import annotations
from acmg_classifier.config import Config
from acmg_classifier.criteria.base import CriterionEvaluator
from acmg_classifier.models.annotation import AnnotationData
from acmg_classifier.models.criteria import CriteriaResult
from acmg_classifier.models.enums import ACMGCriterion, CriterionStrength
from acmg_classifier.models.variant import VariantRecord
from acmg_classifier.models.supplement import SupplementEntry


# Genes whose VCEP does not permit a text-mined PS3 from ClinVar:
#   * no PS3 code in the VCEP spec at all — PALB2, PDHA1, POLG;
#   * PS3 explicitly "not applicable ... for in vitro assays" (only a rare,
#     case-by-case variant-specific animal model qualifies, which a curator must
#     assert via the manual supplement) — CAPN3, ANO5.
# A manual supplement PS3 still applies (it takes precedence below); only the
# free-text ClinVar fallback is suppressed for these genes.
#   * DDX41 (GN159): PS3 "Do not use" (mechanism of tumorigenesis unknown).
_PS3_NOT_APPLICABLE = frozenset({"PALB2", "PDHA1", "POLG", "CAPN3", "ANO5", "DDX41",
                                 "NF1"})  # NF1 GN109: PS3 folded into PVS1_RNA

# Genes whose VCEP caps PS3 at Supporting — the text-mined fallback must not reach
# Moderate (n>=3) for them. Transcribed from the cspec PS3 strength descriptors.
_PS3_MAX_SUPPORTING = frozenset({
    "ABCD1", "AIPL1", "ETHE1", "F8", "F9", "GALT", "GAMT", "GATM", "HBA2",
    "HBB", "RPE65", "RPGR", "SERPINC1", "SLC19A3", "VHL",
    "CEP290",   # GN226: PS3 at Supporting only
})


def _functional_strength(n: int) -> CriterionStrength | None:
    # Text-mined functional evidence is limited to Supporting regardless of the
    # number of publications (Brnich 2019 validation cannot be read from text).
    return CriterionStrength.SUPPORTING if n >= 1 else None


def tp53_functional_result(tp53, pc, criterion: ACMGCriterion) -> CriteriaResult | None:
    """PS3 or BS3 for a TP53 missense variant from the VCEP functional flowchart.
    Returns None when no systematic assay data exist for the variant (the caller
    falls back to its generic path); a not-met result when data exist but the
    flowchart does not give this criterion."""
    from acmg_classifier.criteria.tp53_functional import SRC_TP53_FUNCTIONAL
    aa = tp53.aa_change(pc.amino_acids, pc.protein_position, pc.hgvs_p)
    assays = tp53.lookup(aa)
    if assays is None:
        return None
    d = tp53.decide(assays)
    if d is not None and d[0] == criterion:
        return CriteriaResult.met(
            criterion, d[1], f"{SRC_TP53_FUNCTIONAL} {aa}: {d[2]} ({assays.describe()})")
    return CriteriaResult.not_met(
        criterion, f"{SRC_TP53_FUNCTIONAL} {aa}: {criterion.value} not met by the VCEP "
                   f"functional flowchart ({assays.describe()})")


class PS3Evaluator(CriterionEvaluator):
    def __init__(self, cfg: Config) -> None:
        self._cfg = cfg
        from acmg_classifier.criteria.tp53_functional import TP53Functional
        # Opt-in (non-commercial data terms): Config.use_tp53_functional.
        self._tp53 = TP53Functional(
            cfg.tp53_functional_tsv if getattr(cfg, "use_tp53_functional", False) is True else None)
        from acmg_classifier.criteria.functional_assays import FunctionalAssays
        self._functional = FunctionalAssays(cfg)

    def evaluate(
        self,
        variant: VariantRecord,
        annotation: AnnotationData,
        supplement: list[SupplementEntry] | None = None,
    ) -> CriteriaResult:
        from acmg_classifier.criteria.curated_sources import (
            SRC_TEXT_MINING, from_supplement,
        )
        # 1. Curator-supplied evidence. The expert panel's own PS3 for the
        #    variant in ClinVar is not imported (see the module docstring).
        r = from_supplement(ACMGCriterion.PS3, supplement)
        if r is not None:
            return r

        # Gene gate: some VCEPs do not allow a text-mined PS3 at all (no PS3 code,
        # or PS3 not applicable for in vitro assays). Withhold the free-text
        # fallback for those genes (a manual supplement above still applies).
        pc = annotation.primary_consequence
        gene = pc.gene_symbol if pc else None
        # 2a. VCEP variant-level table first; 2b. TP53 NCI flowchart; 2c. MaveDB.
        fa = self._functional.vcep_call(variant, annotation)
        if fa is None and gene == "TP53" and pc is not None and self._tp53:
            r = tp53_functional_result(self._tp53, pc, ACMGCriterion.PS3)
            if r is not None:
                return r
        if fa is None:
            fa = self._functional.call(variant, annotation)
        if fa is not None:
            if fa.criterion == ACMGCriterion.PS3 and gene not in _PS3_NOT_APPLICABLE:
                st = fa.strength
                if gene in _PS3_MAX_SUPPORTING and st != CriterionStrength.SUPPORTING:
                    st = CriterionStrength.SUPPORTING
                    fa.evidence += f" (capped at Supporting: {gene} VCEP)"
                return CriteriaResult.met(ACMGCriterion.PS3, st, fa.evidence)
            return CriteriaResult.not_met(ACMGCriterion.PS3, fa.evidence)
        if gene in _PS3_NOT_APPLICABLE:
            return CriteriaResult.not_met(
                ACMGCriterion.PS3,
                f"{gene}: VCEP does not permit a ClinVar-text PS3 (no PS3 / in vitro N/A)",
            )

        # 3. Text mining: distinct PMIDs cited in the SCV sentences that describe
        #    a damaging functional assay (Supporting cap).
        from acmg_classifier.local_db.clinvar_sqlite import (
            query_functional_evidence, query_functional_pmids,
        )
        include_ep = getattr(self._cfg, "exclude_self_expert_panel", False) is not True
        pmids = query_functional_pmids(
            self._cfg.clinvar_sqlite, variant.chrom, variant.pos, variant.ref, variant.alt,
            include_expert_panel=include_ep,
        )
        if pmids is None:  # old ClinVar build without PMIDs -> SCV count
            n = query_functional_evidence(
                self._cfg.clinvar_sqlite, variant.chrom, variant.pos, variant.ref, variant.alt,
            )
            unit = "ClinVar SCV(s)"
        else:
            n = len(pmids)
            unit = "distinct cited publication(s)" + (f" (PMID {', '.join(sorted(pmids)[:5])})" if pmids else "")
        strength = _functional_strength(n)
        if strength is None:
            return CriteriaResult.not_met(
                ACMGCriterion.PS3, "No ClinVar submission citing a damaging functional study"
            )
        return CriteriaResult.met(
            ACMGCriterion.PS3,
            strength,
            evidence=f"{SRC_TEXT_MINING} {n} {unit} report a damaging functional study "
                     "(capped at Supporting)",
        )
