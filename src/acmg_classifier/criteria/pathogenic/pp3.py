"""PP3 -- computational evidence of deleterious effect (Bergquist 2024 thresholds)."""
from __future__ import annotations
from acmg_classifier.config import Config
from acmg_classifier.criteria.base import CriterionEvaluator
from acmg_classifier.models.annotation import AnnotationData
from acmg_classifier.models.criteria import CriteriaResult
from acmg_classifier.models.enums import (
    ACMGCriterion, ConsequenceType, CriterionStrength, InSilicoTool,
)
from acmg_classifier.models.variant import VariantRecord
from acmg_classifier.models.supplement import SupplementEntry


def _alphamissense_pp3(score: float) -> CriterionStrength | None:
    """Map AlphaMissense (Cheng et al. 2023) to PP3 strength.

    Thresholds follow Bergquist et al. 2024 Table 2, which calibrated each
    in-silico tool to ACMG strength tiers via OddsPath. We return None below
    the Supporting cutoff so callers can distinguish "no evidence" from
    "explicitly benign-leaning" (the BP4 evaluator handles the latter side)."""
    if score >= 0.990:
        return CriterionStrength.STRONG
    if score >= 0.972:
        return CriterionStrength.THREE_POINT
    if score >= 0.906:
        return CriterionStrength.MODERATE
    if score >= 0.792:
        return CriterionStrength.SUPPORTING
    return None


# REVEL genome-wide PP3 thresholds — Bergquist et al. 2024 Table 2 (same source
# and tier scheme as AlphaMissense/ESM1b above, including the ThreePoint (+3)
# tier). REVEL reaches Strong for pathogenicity but has no Very Strong tier.
# Overridden per-gene when a VCEP states its own cutoff (revel_genes.py).
_REVEL_PP3_DEFAULT: dict[CriterionStrength, float] = {
    CriterionStrength.STRONG: 0.932,
    CriterionStrength.THREE_POINT: 0.879,
    CriterionStrength.MODERATE: 0.773,
    CriterionStrength.SUPPORTING: 0.644,
}


def _revel_pp3(score: float, tiers: dict[CriterionStrength, float] | None) -> CriterionStrength | None:
    """Highest PP3 strength whose ``REVEL >= cutoff`` holds.

    ``tiers`` is the gene's VCEP cutoff map when one exists, else None → the
    Pejaver defaults. A VCEP that only grants Supporting carries just that tier,
    so the gene is capped at Supporting (no promotion on a high score)."""
    table = tiers if tiers else _REVEL_PP3_DEFAULT
    for strength, cutoff in sorted(table.items(), key=lambda kv: kv[1], reverse=True):
        if score >= cutoff:
            return strength
    return None


def _esm1b_pp3(llr: float) -> CriterionStrength | None:
    """Bergquist 2024 Table 2 ESM1b PP3 thresholds.

    LLR convention (Brandes et al., Nat Genet 2023): more negative LLR
    indicates more pathogenic. Comparisons use <= because the threshold is
    a *minimum* magnitude on the negative side."""
    if llr <= -24.0:
        return CriterionStrength.STRONG
    if llr <= -14.0:
        return CriterionStrength.THREE_POINT
    if llr <= -12.2:
        return CriterionStrength.MODERATE
    if llr <= -10.7:
        return CriterionStrength.SUPPORTING
    return None


# FuncVEP-CTI PP3 thresholds — Kayaalp et al. (Nat Genet 2026) supplementary
# calibration table, which gives the CTI cutoff for each ACMG point on both
# sides (+1..+4 for PP3, -1..-4 for BP4; see bp4.py). Higher CTI ⇒ more
# pathogenic. The same table's single Damaging/Neutral cutoff (0.4196,
# FUNCVEP_CTI_BINARY) is reported for reference only and awards no evidence.
FUNCVEP_CTI_BINARY = 0.419606448

_FUNCVEP_PP3: dict[CriterionStrength, float] = {
    CriterionStrength.STRONG: 0.9109,        # +4
    CriterionStrength.THREE_POINT: 0.8583,   # +3
    CriterionStrength.MODERATE: 0.8023,      # +2
    CriterionStrength.SUPPORTING: 0.6903,    # +1
}


def _funcvep_pp3(score: float) -> CriterionStrength | None:
    """Highest PP3 strength whose ``FuncVEP-CTI >= cutoff`` holds.

    FuncVEP has no Very Strong tier; the strongest PP3 it reaches is Strong
    (+4) at CTI >= 0.9109. Below the Supporting cutoff we return None so the
    caller can distinguish "no evidence" from benign-leaning (BP4's side)."""
    for strength, cutoff in sorted(_FUNCVEP_PP3.items(), key=lambda kv: kv[1], reverse=True):
        if score >= cutoff:
            return strength
    return None


def _squirls_pp3(score: float) -> CriterionStrength | None:
    """SQUIRLS (Danis 2021) splice-pathogenicity threshold.

    Only ≥ 0.50 → Supporting. SQUIRLS lacks a published OddsPath calibration
    for ACMG Moderate/Strong, so only one conservative tier is applied."""
    if score >= 0.50:
        return CriterionStrength.SUPPORTING
    return None


# MMSplice DISABLED (dependency conflict). Retained, commented out, for later:
# def _mmsplice_pp3(delta_logit_psi: float) -> CriterionStrength | None:
#     """MMSplice (Cheng et al., Genome Biology 2019) splice-effect threshold.
#
#     delta_logit_psi is on a logit scale; |delta_logit_psi| > 2 is a strong
#     splice effect per the MMSplice paper. We judge by absolute value because
#     both strong exclusion (negative) and strong inclusion shifts (positive)
#     are aberrant splicing. No published OddsPath calibration to ACMG tiers
#     exists, so only the conservative Supporting tier is awarded."""
#     if abs(delta_logit_psi) >= 2.0:
#         return CriterionStrength.SUPPORTING
#     return None


def _spliceai_pp3(max_delta: float, cutoff: float = 0.20, strict: bool = False) -> CriterionStrength | None:
    """SpliceAI (Jaganathan 2019) PP3 cutoff.

    Walker 2023 (ClinGen SVI Splicing Subgroup, PMID 37352859): a SpliceAI
    max delta >= 0.20 supports PP3 at the *Supporting* level; stronger weight
    requires RNA evidence (PVS1 / PS3), not the predictor alone. VCEPs may set a
    gene-specific cutoff (``cutoff``; ``strict`` for a ">" rule)."""
    if max_delta > cutoff if strict else max_delta >= cutoff:
        return CriterionStrength.SUPPORTING
    return None


def _openspliceai_pp3(max_delta: float, cutoff: float = 0.20, strict: bool = False) -> CriterionStrength | None:
    """OpenSpliceAI (Chao 2025) PP3 cutoff: same 0-1 delta scale as SpliceAI,
    so the same (gene-specific) cutoff applies, at Supporting (Walker 2023)."""
    return _spliceai_pp3(max_delta, cutoff, strict)


# Gene-specific SpliceAI cutoffs for splice-based PP3 from the VCEP CSpec
# texts (default 0.20, Walker 2023): (cutoff, strict ">" instead of ">=").
_PP3_SPLICE_CUTOFF: dict[str, tuple[float, bool]] = {
    **{g: (0.50, False) for g in (
        "ABCD1", "ACADVL", "ACTA1", "ANO5", "CAPN3", "DNM2", "DYSF", "MTM1", "NEB",
        "RYR1", "SGCA", "SGCB", "SGCD", "SGCG", "SERPINC1", "VWF", "GP1BA",
        "GP1BB", "GP9")},
    "GAA": (0.50, True), "PAH": (0.50, True),          # "> 0.5"
    "VHL": (0.50, True),                                 # "Splice AI (>0.5)"
    "PTEN": (0.50, False),   # general text: "SpliceAI: scores 0.5-1 ... evidence of pathogenic"
    "RUNX1": (0.38, False),                              # ">= 0.38"
    "HBB": (0.30, True), "HBA2": (0.30, True),           # "> 0.3"
    "DDC": (0.50, False),   # DDC PVS1 tree (a): PP3 ">= 0.5"; 0.2-0.5 inconclusive
    "NF1": (0.60, False),   # NF1 GN109: "any one of delta scores >= 0.6" (or gain+loss, below)
}

# Second SpliceAI arm of a VCEP splice PP3: a gain delta AND a loss delta both at
# or above the value (NF1 GN109: "Δscore Donor (or Acceptor) Gain >=0.4 and
# Δscore Donor (or Acceptor) Loss >=0.4 OR any one of Δscores >=0.6").
_PP3_SPLICE_GAIN_AND_LOSS: dict[str, float] = {"NF1": 0.40}


def _gain_and_loss(gene: str | None, sp) -> bool:
    cut = _PP3_SPLICE_GAIN_AND_LOSS.get(gene or "")
    return (cut is not None and sp is not None
            and getattr(sp, "gain_max", None) is not None
            and getattr(sp, "loss_max", None) is not None
            and sp.gain_max >= cut and sp.loss_max >= cut)


def _gain_loss_note(gene: str | None, sp) -> str:
    return (f" (gain {sp.gain_max:.2f} and loss {sp.loss_max:.2f} >= "
            f"{_PP3_SPLICE_GAIN_AND_LOSS[gene]:g})")


# SpliceAI score at/above which the splice-based PP3 is Moderate instead of
# Supporting (ABCA4 VCEP: PP3_Moderate "for variant with a SpliceAI score of greater
# than or equal to 0.8").
_PP3_SPLICE_MODERATE: dict[str, float] = {"ABCA4": 0.80}


def _splice_tier(gene: str | None, max_delta: float | None,
                 strength: CriterionStrength | None) -> CriterionStrength | None:
    cut = _PP3_SPLICE_MODERATE.get(gene or "")
    if (strength == CriterionStrength.SUPPORTING and cut is not None
            and max_delta is not None and max_delta >= cut):
        return CriterionStrength.MODERATE
    return strength


# Nucleotides (MANE c. change prefix) at which a VCEP bars PP3. CDH1 general text:
# "PP3 code also does not apply to the last nucleotide of exon 3 (c.387G)".
_PP3_EXCLUDE_C: dict[str, tuple[str, ...]] = {"CDH1": ("c.387G>",)}


def _pp3_excluded(gene: str | None, hgvs_c: str | None) -> bool:
    if not hgvs_c or gene not in _PP3_EXCLUDE_C:
        return False
    c = hgvs_c.split(":", 1)[1] if ":" in hgvs_c else hgvs_c
    return c.startswith(_PP3_EXCLUDE_C[gene])


def _splice_cutoff(gene: str | None) -> tuple[float, bool]:
    return _PP3_SPLICE_CUTOFF.get(gene or "", (0.20, False))


_RANK = {CriterionStrength.SUPPORTING: 1, CriterionStrength.MODERATE: 2,
         CriterionStrength.THREE_POINT: 3, CriterionStrength.STRONG: 4,
         CriterionStrength.VERY_STRONG: 5}


class PP3Evaluator(CriterionEvaluator):
    def __init__(self, cfg: Config) -> None:
        self._cfg = cfg
        # Gene-specific REVEL cutoffs (only consulted when insilico_tool=revel).
        from acmg_classifier.criteria.revel_genes import RevelSpec
        self._revel_spec = RevelSpec(cfg.disease_prevalence_tsv)
        # Per-gene auxiliary BayesDel/CADD/2-of-3 rules (opt-in, licence-gated to
        # REVEL/AlphaMissense — see insilico_genes.combo_active). TP53 uses the
        # VCEP's precomputed PP3/BP4 code table (aGVGD baked in).
        from acmg_classifier.criteria.insilico_genes import InSilicoGeneSpec, TP53Codes
        self._insilico_spec = InSilicoGeneSpec(TP53Codes(cfg.tp53_codes_tsv))
        # Per-gene VCEP PP3 scope (pp3_scope in disease_prevalence.tsv).
        from acmg_classifier.criteria.bp_genes import BPApplicability
        self._scope_spec = BPApplicability(cfg.disease_prevalence_tsv)

    def evaluate(
        self,
        variant: VariantRecord,
        annotation: AnnotationData,
        supplement: list[SupplementEntry] | None = None,
    ) -> CriteriaResult:
        pc = annotation.primary_consequence
        scope = self._scope_spec.pp3_scope(pc.gene_symbol) if pc is not None else ""
        if scope == "not_applicable":
            return CriteriaResult.not_met(
                ACMGCriterion.PP3, f"{pc.gene_symbol}: PP3 not applicable per VCEP")
        is_missense = pc is not None and pc.consequence == ConsequenceType.MISSENSE
        if is_missense and scope == "no_missense":
            return CriteriaResult.not_met(
                ACMGCriterion.PP3,
                f"{pc.gene_symbol}: PP3 not applied to missense variants per VCEP "
                "(synonymous/intronic splice impact only)")
        if is_missense and scope == "splice_only":
            # Protein-level predictors are not used; only the splice route counts.
            none = CriteriaResult.not_met(
                ACMGCriterion.PP3,
                f"{pc.gene_symbol}: protein-level predictors not used for PP3 per VCEP")
            return self._with_missense_splice(pc, annotation, none)
        result = self._evaluate(variant, annotation, supplement)
        if pc is not None and pc.consequence == ConsequenceType.MISSENSE:
            result = self._with_missense_splice(pc, annotation, result)
        if pc is not None and pc.consequence == ConsequenceType.MISSENSE:
            from acmg_classifier.criteria.insilico_genes import vcep_predictor_note
            note = vcep_predictor_note(pc.gene_symbol, self._cfg, self._insilico_spec,
                                       self._revel_spec, "PP3")
            if note:
                result.evidence = f"{result.evidence} {note}".strip()
        return result

    def _with_missense_splice(self, pc, annotation: AnnotationData,
                              protein: CriteriaResult) -> CriteriaResult:
        """A missense variant can also act through splicing (Walker 2023).

        When the splice predictor (SpliceAI / OpenSpliceAI) reaches the gene's
        cutoff, PP3 is based on the splice prediction (Supporting), whatever the
        protein-level predictor gives — the splice prediction takes precedence,
        as in the ENIGMA BRCA1/2 flowchart and on the BP4 side. The two are never
        combined; the protein-level call is kept in the evidence text.
        ``Config.pp3_missense_priority = "strongest"`` (ACMG_PP3_MISSENSE_PRIORITY)
        restores the former rule: the stronger of the two calls."""
        sp = annotation.splice
        if not (sp and sp.is_available and sp.max_delta is not None
                and sp.tool in ("spliceai", "openspliceai")):
            return protein
        cut, strict = _splice_cutoff(pc.gene_symbol)
        self.note(splice_pp3_cutoff=f"{'>' if strict else '>='}{cut:g}")
        if _spliceai_pp3(sp.max_delta, cut, strict) is None \
                and not _gain_and_loss(pc.gene_symbol, sp):
            return protein
        strongest = getattr(self._cfg, "pp3_missense_priority", "splice") == "strongest"
        if strongest and protein.triggered and \
                _RANK.get(protein.strength, 0) >= _RANK[CriterionStrength.SUPPORTING]:
            return protein
        label = "SpliceAI" if sp.tool == "spliceai" else "OpenSpliceAI"
        cut_note = (f" [{pc.gene_symbol} VCEP cutoff {'>' if strict else '>='}{cut:g}]"
                    if pc.gene_symbol in _PP3_SPLICE_CUTOFF else "")
        if _spliceai_pp3(sp.max_delta, cut, strict) is None:
            cut_note += _gain_loss_note(pc.gene_symbol, sp)
        prec = (" (splice prediction takes precedence over the protein-level call)"
                if protein.triggered else "")
        tier = _splice_tier(pc.gene_symbol, sp.max_delta, CriterionStrength.SUPPORTING)
        return CriteriaResult.met(
            ACMGCriterion.PP3, tier,
            f"{label} max_delta={sp.max_delta:.3f}{cut_note} ({tier.value}) — missense "
            f"with predicted splice impact{prec}; protein-level: {protein.evidence}",
        )

    def _evaluate(
        self,
        variant: VariantRecord,
        annotation: AnnotationData,
        supplement: list[SupplementEntry] | None = None,
    ) -> CriteriaResult:
        pc = annotation.primary_consequence
        if pc is None:
            return CriteriaResult.not_met(ACMGCriterion.PP3, "No consequence")
        rc_excl = annotation.rule_consequence or pc
        if _pp3_excluded(pc.gene_symbol, rc_excl.hgvs_c):
            return CriteriaResult.not_met(
                ACMGCriterion.PP3,
                f"{pc.gene_symbol}: PP3 not applied at {rc_excl.hgvs_c} per VCEP",
            )

        # Missense branch: the variant changes the amino acid but might also
        # affect splicing. ClinGen SVI splicing-WG says we should award PP3
        # for predicted splice impact even on missense variants because the
        # mechanism (loss of normal protein via aberrant splicing) is
        # independent of the protein-level damage signal.
        if pc.consequence == ConsequenceType.MISSENSE:
            # Per-gene auxiliary rule (BayesDel / REVEL∧CADD / 2-of-3). When
            # active it is AUTHORITATIVE for the gene and replaces the single-tool
            # dispatch below — so e.g. CTLA4 cannot meet PP3 on REVEL alone when
            # its VCEP requires REVEL∧CADD agreement. A None outcome means the
            # rule does not govern this consequence → fall through to the default.
            from acmg_classifier.criteria.insilico_genes import build_scores, combo_active
            from acmg_classifier.criteria.insilico_values import missense_tool_values
            gene = pc.gene_symbol
            self.note(**missense_tool_values(self._cfg, annotation, gene, self._revel_spec, "pp3"))
            if combo_active(self._insilico_spec, gene, self._cfg):
                outcome = self._insilico_spec.pp3(gene, build_scores(annotation, pc))
                if outcome is not None:
                    self.note(insilico_tool=f"{gene} VCEP predictor rule (see PP3 evidence)")
                    strength, note = outcome
                    if strength:
                        return CriteriaResult.met(ACMGCriterion.PP3, strength, note)
                    return CriteriaResult.not_met(ACMGCriterion.PP3, note)

            # Protein-level missense predictor: the user picks exactly ONE in
            # cfg.insilico_tool to avoid combining tools that share training
            # data (which would inflate evidence). ESM1b is preferred when
            # licence-compatible because it is fully open-source.
            if self._cfg.insilico_tool == InSilicoTool.REVEL:
                rv = annotation.revel
                if rv and rv.score is not None:
                    rule = self._revel_spec.get(pc.gene_symbol)
                    tiers = rule.pp3 if (rule and rule.pp3) else None
                    strength = _revel_pp3(rv.score, tiers)
                    if strength:
                        src = f" [{pc.gene_symbol} VCEP cutoff]" if tiers else ""
                        return CriteriaResult.met(
                            ACMGCriterion.PP3, strength,
                            f"REVEL={rv.score:.3f} ({strength.value}){src}",
                        )
                    return CriteriaResult.not_met(
                        ACMGCriterion.PP3,
                        f"REVEL={rv.score:.3f} (indeterminate or benign)",
                    )
                return CriteriaResult.not_met(ACMGCriterion.PP3, "No in-silico score available")

            if self._cfg.insilico_tool == InSilicoTool.ESM1B:
                es = annotation.esm1b
                if es and es.llr is not None:
                    strength = _esm1b_pp3(es.llr)
                    if strength:
                        return CriteriaResult.met(
                            ACMGCriterion.PP3, strength,
                            f"ESM1b LLR={es.llr:.3f} ({strength.value})",
                        )
                    # We distinguish "score present but not pathogenic" from
                    # "no score at all" — the former is informative for BP4
                    # and goes into the evidence trail.
                    return CriteriaResult.not_met(
                        ACMGCriterion.PP3,
                        f"ESM1b LLR={es.llr:.3f} (indeterminate or benign)",
                    )
                return CriteriaResult.not_met(ACMGCriterion.PP3, "No in-silico score available")

            if self._cfg.insilico_tool == InSilicoTool.FUNCVEP:
                fv = annotation.funcvep
                if fv and fv.score is not None:
                    strength = _funcvep_pp3(fv.score)
                    if strength:
                        return CriteriaResult.met(
                            ACMGCriterion.PP3, strength,
                            f"FuncVEP-CTI={fv.score:.4f} ({strength.value})",
                        )
                    return CriteriaResult.not_met(
                        ACMGCriterion.PP3,
                        f"FuncVEP-CTI={fv.score:.4f} (indeterminate or benign)",
                    )
                if fv and fv.match == "ambiguous":
                    return CriteriaResult.not_met(
                        ACMGCriterion.PP3,
                        "FuncVEP-CTI: conflicting scores for overlapping genes at this "
                        "position and none matches the evaluated gene",
                    )
                return CriteriaResult.not_met(ACMGCriterion.PP3, "No in-silico score available")

            am = annotation.alphamissense
            if am and am.score is not None:
                strength = _alphamissense_pp3(am.score)
                if strength:
                    return CriteriaResult.met(
                        ACMGCriterion.PP3, strength,
                        f"AlphaMissense={am.score:.3f} ({strength.value})",
                    )
                return CriteriaResult.not_met(
                    ACMGCriterion.PP3,
                    f"AlphaMissense={am.score:.3f} (indeterminate or benign)",
                )
            return CriteriaResult.not_met(ACMGCriterion.PP3, "No in-silico score available")

        # Splice-impacting non-missense classes: synonymous, intronic, and
        # the soft "splice_region" zone are evaluated by the splice
        # predictor alone — there is no protein change to score otherwise.
        # A "splice_donor/acceptor_variant" whose HGVS (3') change does not touch
        # +/-1,2 (left-aligned indel in a repeat) is not a canonical splice
        # variant: PVS1 does not apply, and its splicing effect is scored here.
        from acmg_classifier.pvs1.decision_tree import intronic_beyond_canonical
        noncanonical_splice = (
            pc.consequence in (ConsequenceType.SPLICE_DONOR, ConsequenceType.SPLICE_ACCEPTOR)
            and intronic_beyond_canonical(pc.hgvs_c)
        )
        if noncanonical_splice or pc.consequence in (
            ConsequenceType.SPLICE_REGION,
            ConsequenceType.INTRON,
            ConsequenceType.SYNONYMOUS,
        ):
            # Gene auxiliary CADD path for synonymous/indel (e.g. ABCA4). Only a
            # *met* outcome short-circuits — a non-met must not suppress the
            # splice-based PP3 the VCEP also allows, so we fall through otherwise.
            from acmg_classifier.criteria.insilico_genes import build_scores, combo_active
            if combo_active(self._insilico_spec, pc.gene_symbol, self._cfg):
                outcome = self._insilico_spec.pp3(pc.gene_symbol, build_scores(annotation, pc))
                if outcome is not None and outcome[0] is not None:
                    return CriteriaResult.met(ACMGCriterion.PP3, outcome[0], outcome[1])

            sp = annotation.splice
            # No splice predictor (e.g. default --splice-tool none) → say so
            # explicitly rather than implying a score was computed and rejected.
            if not (sp and sp.is_available):
                return CriteriaResult.not_met(
                    ACMGCriterion.PP3, "No splice prediction (splice evaluation disabled)",
                )
            cut, strict = _splice_cutoff(pc.gene_symbol)
            if sp.tool in ("spliceai", "openspliceai"):
                self.note(splice_pp3_cutoff=f"{'>' if strict else '>='}{cut:g}")
            cut_note = f" [{pc.gene_symbol} VCEP cutoff {'>' if strict else '>='}{cut:g}]" if pc.gene_symbol in _PP3_SPLICE_CUTOFF else ""
            if sp.tool == "spliceai" and sp.max_delta is not None:
                strength = _spliceai_pp3(sp.max_delta, cut, strict)
                score_str = f"SpliceAI max_delta={sp.max_delta:.3f}{cut_note}"
            elif sp.tool == "openspliceai" and sp.max_delta is not None:
                strength = _openspliceai_pp3(sp.max_delta, cut, strict)
                score_str = f"OpenSpliceAI max_delta={sp.max_delta:.3f}{cut_note}"
            elif sp.tool == "squirls" and sp.raw_score is not None:
                strength = _squirls_pp3(sp.raw_score)
                # Suffix the score string so reviewers see the calibration
                # caveat inline alongside the trigger evidence.
                score_str = f"SQUIRLS={sp.raw_score:.3f}"
            # MMSplice DISABLED — retained, commented out, for later:
            # elif sp.tool == "mmsplice" and sp.raw_score is not None:
            #     strength = _mmsplice_pp3(sp.raw_score)
            #     score_str = f"MMSplice delta_logit_psi={sp.raw_score:.3f}"
            else:
                return CriteriaResult.not_met(ACMGCriterion.PP3, "Splice score unavailable")

            if strength is None and sp.tool in ("spliceai", "openspliceai") \
                    and _gain_and_loss(pc.gene_symbol, sp):
                strength = CriterionStrength.SUPPORTING
                score_str += _gain_loss_note(pc.gene_symbol, sp)
            if strength and sp.tool in ("spliceai", "openspliceai"):
                strength = _splice_tier(pc.gene_symbol, sp.max_delta, strength)
            if strength:
                return CriteriaResult.met(
                    ACMGCriterion.PP3, strength,
                    f"{score_str} ({strength.value})",
                )
            return CriteriaResult.not_met(ACMGCriterion.PP3, "Splice score not pathogenic")

        # In-frame indels: only a per-gene VCEP rule scores them (TP53 single
        # amino-acid deletions from the VCEP BayesDel spreadsheet).
        if pc.consequence in (ConsequenceType.INFRAME_DELETION, ConsequenceType.INFRAME_INSERTION):
            from acmg_classifier.criteria.insilico_genes import build_scores, combo_active
            if combo_active(self._insilico_spec, pc.gene_symbol, self._cfg):
                outcome = self._insilico_spec.pp3(pc.gene_symbol, build_scores(annotation, pc))
                if outcome is not None:
                    strength, note = outcome
                    if strength:
                        return CriteriaResult.met(ACMGCriterion.PP3, strength, note)
                    return CriteriaResult.not_met(ACMGCriterion.PP3, note)

        # UTR variants: only a per-gene VCEP rule scores them (CEP290: "For a
        # variant in an untranslated region use CADD, requires a score of >= 20.0").
        if pc.consequence in (ConsequenceType.FIVE_PRIME_UTR, ConsequenceType.THREE_PRIME_UTR):
            from acmg_classifier.criteria.insilico_genes import build_scores, combo_active
            if combo_active(self._insilico_spec, pc.gene_symbol, self._cfg):
                outcome = self._insilico_spec.pp3(pc.gene_symbol, build_scores(annotation, pc))
                if outcome is not None:
                    strength, note = outcome
                    if strength:
                        return CriteriaResult.met(ACMGCriterion.PP3, strength, note)
                    return CriteriaResult.not_met(ACMGCriterion.PP3, note)

        # Everything else (UTR, intergenic, etc.) is out of scope for PP3.
        return CriteriaResult.not_met(ACMGCriterion.PP3, "Consequence not applicable for PP3")
