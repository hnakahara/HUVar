"""Registry that instantiates and runs all criterion evaluators."""
from __future__ import annotations

from acmg_classifier.config import Config
from acmg_classifier.criteria.base import CriterionEvaluator
from acmg_classifier.models.annotation import AnnotationData
from acmg_classifier.models.criteria import CriteriaResult
from acmg_classifier.models.enums import ACMGCriterion, CriterionStrength
from acmg_classifier.models.variant import VariantRecord
from acmg_classifier.models.supplement import SupplementEntry

# Allele-frequency criteria are mutually exclusive (ClinGen SVI): a variant
# gets at most ONE. Ordered by frequency-evidence strength — BA1 (>5%,
# stand-alone benign) outranks BS1 (benign) which outranks PM2 (rare,
# pathogenic-supporting).
_AF_EXCLUSIVE_PRIORITY = (ACMGCriterion.BA1, ACMGCriterion.BS1, ACMGCriterion.PM2)


def _apply_af_mutual_exclusion(results: list[CriteriaResult]) -> None:
    """Enforce BA1 > BS1 > PM2 mutual exclusivity, in place.

    The highest-priority triggered allele-frequency criterion wins; any
    lower-priority triggered ones are suppressed (retained in the audit trail,
    contributing 0 points) so the same allele-frequency observation is never
    double-counted or counted in both the benign and pathogenic directions.
    """
    active = next(
        (
            c
            for c in _AF_EXCLUSIVE_PRIORITY
            if any(
                r.criterion == c and r.triggered and not r.suppressed
                for r in results
            )
        ),
        None,
    )
    if active is None:
        return
    losers = set(_AF_EXCLUSIVE_PRIORITY[_AF_EXCLUSIVE_PRIORITY.index(active) + 1:])
    for r in results:
        if r.criterion in losers and r.triggered and not r.suppressed:
            r.suppressed = True
            r.evidence = (r.evidence + f" [suppressed: {active.value} active]").strip()


class CriteriaRegistry:
    """Loads and runs all automated criterion evaluators for a given config."""

    def __init__(self, cfg: Config) -> None:
        self._cfg = cfg
        self._evaluators: list[CriterionEvaluator] = self._build_evaluators()
        # Per-evaluator wall time (seconds), collected only when enable_timing()
        # was called (classify --profile); None keeps the hot loop untouched.
        self._timing: dict[str, float] | None = None
        # Gene-specific PP2 co-requirements (e.g. BMPR2 needs PM2 + PP3).
        from acmg_classifier.criteria.pp2_genes import PP2Applicability
        self._pp2 = PP2Applicability(cfg.disease_prevalence_tsv)
        # Gene-specific PM5 exclusions (e.g. RUNX1: not with PM1; DICER1: not
        # with PM1/PS1; RASopathy/Cardiomyopathy genes: not with PM1).
        from acmg_classifier.criteria.pm5_genes import PM5Spec
        self._pm5 = PM5Spec(cfg.disease_prevalence_tsv)
        from acmg_classifier.criteria.pm4_regions import PM4Regions
        self._pm4_regions = PM4Regions(cfg.pm4_regions_tsv)

    def _build_evaluators(self) -> list[CriterionEvaluator]:
        # Local imports avoid an import cycle: each evaluator module imports
        # config/models, and config in turn references the criteria layer for
        # default thresholds during validation. Deferring imports here also
        # makes the registry cheap to import in tests that stub specific
        # evaluators.
        from acmg_classifier.criteria.pathogenic.pvs1 import PVS1Evaluator
        from acmg_classifier.criteria.pathogenic.ps1 import PS1Evaluator
        from acmg_classifier.criteria.pathogenic.ps3 import PS3Evaluator
        from acmg_classifier.criteria.pathogenic.ps4 import PS4Evaluator
        from acmg_classifier.criteria.pathogenic.pm1 import PM1Evaluator
        from acmg_classifier.criteria.pathogenic.pm2 import PM2Evaluator
        from acmg_classifier.criteria.pathogenic.pm4 import PM4Evaluator
        from acmg_classifier.criteria.pathogenic.pm5 import PM5Evaluator
        from acmg_classifier.criteria.pathogenic.pp1 import PP1Evaluator
        from acmg_classifier.criteria.pathogenic.pp2 import PP2Evaluator
        from acmg_classifier.criteria.pathogenic.pp3 import PP3Evaluator
        # PP5 (reputable-source) intentionally NOT registered — deprecated by
        # ClinGen SVI (Biesecker & Harrison, Genet Med 2018;20:1687-1688). See pp5.py.
        from acmg_classifier.criteria.pathogenic.manual import ManualPathogenicEvaluator
        from acmg_classifier.criteria.benign.ba1 import BA1Evaluator
        from acmg_classifier.criteria.benign.bs1 import BS1Evaluator
        from acmg_classifier.criteria.benign.bs2 import BS2Evaluator
        from acmg_classifier.criteria.benign.bp1 import BP1Evaluator
        from acmg_classifier.criteria.benign.bp3 import BP3Evaluator
        from acmg_classifier.criteria.benign.bp4 import BP4Evaluator
        from acmg_classifier.criteria.benign.bp7 import BP7Evaluator
        from acmg_classifier.criteria.benign.manual import ManualBenignEvaluator

        return [
            PVS1Evaluator(self._cfg),
            PS1Evaluator(self._cfg),
            PS3Evaluator(self._cfg),
            PS4Evaluator(self._cfg),
            PM1Evaluator(self._cfg),
            PM2Evaluator(self._cfg),
            PM4Evaluator(self._cfg),
            PM5Evaluator(self._cfg),
            PP1Evaluator(self._cfg),
            PP2Evaluator(self._cfg),
            PP3Evaluator(self._cfg),
            ManualPathogenicEvaluator(self._cfg),
            BA1Evaluator(self._cfg),
            BS1Evaluator(self._cfg),
            BS2Evaluator(self._cfg),
            BP1Evaluator(self._cfg),
            BP3Evaluator(self._cfg),
            BP4Evaluator(self._cfg),
            BP7Evaluator(self._cfg),
            ManualBenignEvaluator(self._cfg),
        ]

    def enable_timing(self) -> None:
        """Start accumulating per-evaluator wall time (see :meth:`timings`)."""
        self._timing = {}

    def timings(self) -> dict[str, float]:
        """Accumulated seconds per evaluator class (plus ``combination rules``
        for the post-hoc suppression passes), largest first."""
        return dict(sorted((self._timing or {}).items(), key=lambda kv: -kv[1]))

    def evaluate_all(
        self,
        variant: VariantRecord,
        annotation: AnnotationData,
        supplement: list[SupplementEntry] | None = None,
    ) -> list[CriteriaResult]:
        """Run every registered evaluator and apply post-hoc suppression rules.

        Evaluators are independent (each criterion is evaluated in isolation)
        but ACMG/ClinGen forbid certain combinations from being counted
        together. Those interactions are resolved here, after all results are
        collected, rather than inside individual evaluators — otherwise each
        evaluator would need to inspect every other evaluator's output.
        """
        results: list[CriteriaResult] = []
        rule_annotation = annotation.rule_view()
        # Evaluated on a non-default transcript: say which numbering a met
        # rule-numbered criterion (PM1/PS1/PM5) refers to, e.g. "residue 168".
        rc = annotation.rule_consequence
        rule_tag = (f" [{rc.transcript_id} (MANE Select) numbering]"
                    if rule_annotation is not annotation and rc is not None
                    and rc is not annotation.primary_consequence else "")
        timing = self._timing
        if timing is not None:
            from time import perf_counter
        for evaluator in self._evaluators:
            ann = rule_annotation if evaluator.rule_numbered else annotation
            evaluator.__dict__["_notes"] = {}
            if timing is not None:
                t0 = perf_counter()
                result = evaluator.evaluate(variant, ann, supplement)
                name = type(evaluator).__name__
                timing[name] = timing.get(name, 0.0) + perf_counter() - t0
            else:
                result = evaluator.evaluate(variant, ann, supplement)
            notes = evaluator.__dict__.get("_notes")
            if notes:
                for r in (result if isinstance(result, list) else [result]):
                    r.values = {**notes, **r.values}
            if rule_tag and evaluator.rule_numbered:
                for r in (result if isinstance(result, list) else [result]):
                    if r.triggered:
                        r.evidence = (r.evidence or "") + rule_tag
            # ManualPathogenicEvaluator / ManualBenignEvaluator may emit
            # multiple results (one per supplement row), so accept either a
            # single CriteriaResult or a list.
            if isinstance(result, list):
                results.extend(result)
            else:
                results.append(result)

        if timing is not None:
            t_rules = perf_counter()
        # Fold manual curator evidence in BEFORE the combination rules below,
        # so PVS1↔PP3 / AF-exclusion / PP2 / PM5 operate on the final,
        # curator-adjusted evidence set. This is what lets a manual entry
        # override (or, in manual-only mode, fully replace) the tool's calls
        # for ANY criterion — not just the historically supplement-aware ones.
        self._apply_supplement_override(results, supplement)

        # A text-mined PS3 never stands against a BS3 from a curator or an assay.
        _apply_bs3_text_ps3_exclusion(results)

        # TP53 VCEP caveats for the protein-level functional codes (run before the
        # PVS1<->PP3 pass, which would otherwise hide a splice-based PP3).
        _apply_tp53_functional_caveats(results, annotation)

        # PS4 vs PM3 (Reviewer 1): for genes without a VCEP specification, PS4 is
        # not counted when PM3 is met, so the same probands are not counted as
        # both case-control/proband evidence and in-trans evidence. VCEP genes
        # follow their specification (the curator applies them accordingly).
        _apply_ps4_pm3_exclusion(results, annotation, self._cfg)

        # PVS1 ↔ PP3 mutual exclusion (Walker 2023, ClinGen SVI splicing WG):
        # PVS1 already encodes null-variant/splice-disruption evidence at
        # Very Strong, which subsumes in-silico splicing/missense evidence
        # captured by PP3. Letting both fire would double-count the same
        # mechanistic claim, so PP3 is suppressed (kept in the audit trail but
        # contributes 0 points to the Bayesian sum).
        pvs1_triggered = any(
            r.criterion == ACMGCriterion.PVS1 and r.triggered for r in results
        )
        if pvs1_triggered:
            for r in results:
                if r.criterion == ACMGCriterion.PP3 and r.triggered:
                    r.suppressed = True
                    r.evidence = (r.evidence + " [suppressed: PVS1 active]").strip()

        # PP2 gene-specific co-requirements (e.g. BMPR2 / GN125: "PM2_supporting
        # and PP3 must be met"). When a VCEP makes PP2 conditional on other
        # criteria, suppress PP2 unless every required criterion is itself
        # triggered (and not suppressed) for this variant. Run after the PVS1↔PP3
        # pass so a PP3 already suppressed there counts as not-met here.
        self._apply_pp2_co_requirements(results, annotation)

        # Gene-specific PM5 exclusions (RUNX1: not with PM1; DICER1: not with
        # PM1/PS1). Suppress PM5 when an excluded criterion fired for the gene.
        self._apply_pm5_exclusions(results, annotation)
        _apply_pm5_requires_pp3(results, annotation)
        self._apply_pm5_ptc_requires_pvs1(results, annotation)
        self._apply_pm4_exclusions(results, annotation)
        apply_ps1_splice_table2(results)

        # BA1 / BS1 / PM2 are mutually exclusive frequency criteria — keep only
        # the highest-priority one (see _apply_af_mutual_exclusion).
        _apply_af_mutual_exclusion(results)
        _apply_scid_pm5(results)

        # Gene-specific PM1 co-requirements (IL2RG: PM2 must be met and BA1/BS1/BS2
        # must not be). Run last so the frequency criteria are final.
        _apply_pm1_co_requirements(results, annotation)
        _apply_pp3_pm1_cap(results, annotation)
        _apply_combination_caps(results, annotation)
        _apply_bs1_bs2_exclusion(results, annotation)
        _apply_bp7_bp4_exclusion(results, annotation)

        if timing is not None:
            timing["combination rules"] = (timing.get("combination rules", 0.0)
                                           + perf_counter() - t_rules)
        return results

    def _apply_supplement_override(
        self,
        results: list[CriteriaResult],
        supplement: list[SupplementEntry] | None,
    ) -> None:
        """Fold manual curator evidence into the automated results, in place.

        Modes (cfg.supplement_mode):
          - MERGE: keep the tool's calls, but for every criterion the curator
            supplied force it triggered at the curator's strength (override on
            a strength clash, add when the tool left it not-met).
          - MANUAL_ONLY: for variants the curator DID supply entries for,
            discard all automated evidence — every criterion is not-met unless
            the curator supplied it. Variants with NO supplement entries fall
            back to the tool's automated calls (handled by the early return
            below: an empty supplement is a no-op in either mode).

        Each criterion appears exactly once in `results` (automated evaluators
        emit one each; the Manual* evaluators cover PS2/PM3/PM6/PP4 and
        BS3/BS4/BP2/BP5), so matching by criterion is unambiguous. Criteria the
        curator names that have no result row (e.g. PP5/BP6, which have no
        evaluator) are appended.
        """
        from acmg_classifier.models.enums import CriterionStrength, SupplementMode

        # First curator row per criterion wins (rows are expected unique per
        # (variant, criterion)); matches the manual.py "entries[0]" convention.
        # One entry per criterion. When several rows name the same criterion
        # (e.g. the user's own curation concatenated with the eRepo supplement),
        # the user's curation takes priority over the eRepo, independent of row
        # order, and a warning is logged so the duplicate is visible.
        _prio = {"user": 0, "supplement": 0, "erepo": 1}
        sup_by_crit: dict[ACMGCriterion, SupplementEntry] = {}
        for e in (supplement or []):
            cur = sup_by_crit.get(e.criterion)
            if cur is None:
                sup_by_crit[e.criterion] = e
                continue
            import structlog
            structlog.get_logger().warning(
                "supplement_duplicate_criterion", variant=e.variant_id,
                criterion=e.criterion.value, kept=cur.source, other=e.source)
            if _prio.get(e.source, 0) < _prio.get(cur.source, 0):
                sup_by_crit[e.criterion] = e

        mode = self._cfg.supplement_mode
        # No curator input for this variant → keep the tool's automated calls
        # unchanged, in BOTH modes. This is what lets manual-only classify only
        # the variants the curator listed and fall back to the tool elsewhere.
        if not sup_by_crit:
            return

        seen: set[ACMGCriterion] = set()
        for r in results:
            seen.add(r.criterion)
            entry = sup_by_crit.get(r.criterion)
            if entry is not None:
                was_triggered = r.triggered
                old_strength = r.strength
                r.triggered = True
                r.strength = entry.strength
                r.suppressed = False
                if was_triggered and old_strength != entry.strength:
                    r.evidence = (
                        f"[manual override {old_strength.value}→{entry.strength.value}] "
                        f"{entry.evidence}"
                    )
                else:
                    r.evidence = f"[manual] {entry.evidence}"
            elif mode == SupplementMode.MANUAL_ONLY:
                # No curator entry → drop any automated evidence for this row.
                r.triggered = False
                r.strength = CriterionStrength.NOT_MET
                r.suppressed = False
                r.evidence = "Manual-only mode: no curator entry"

        # Curator-named criteria with no automated evaluator (PP5/BP6): add them.
        for crit, entry in sup_by_crit.items():
            if crit not in seen:
                results.append(
                    CriteriaResult.met(crit, entry.strength, f"[manual] {entry.evidence}")
                )

    def _apply_pm5_exclusions(
        self, results: list[CriteriaResult], annotation: AnnotationData
    ) -> None:
        pc = annotation.primary_consequence
        gene = pc.gene_symbol if pc else None
        excluded = self._pm5.excludes(gene)
        if not excluded:
            return
        active = {r.criterion for r in results if r.triggered and not r.suppressed}
        clash = [c for c in excluded if c in active]
        if not clash:
            return
        with_ = "+".join(c.value for c in clash)
        for r in results:
            if r.criterion == ACMGCriterion.PM5 and r.triggered and not r.suppressed:
                r.suppressed = True
                r.evidence = (r.evidence + f" [suppressed: PM5 not with {with_}]").strip()

    def _apply_pm5_ptc_requires_pvs1(
        self, results: list[CriteriaResult], annotation: AnnotationData
    ) -> None:
        """ENIGMA (BRCA1/BRCA2): PM5_PTC justifies additional weight only for PTC
        variants annotated as PVS1. Suppress a PTC-based PM5 when PVS1 is not met
        (at any strength) for the variant."""
        from acmg_classifier.criteria.pm5_ptc import (
            is_cdh1_canonical_splice, is_ptc_variant, requires_pvs1,
        )
        pc = annotation.primary_consequence
        # CDH1 canonical splice PM5_Supporting: only at sites where PVS1 is met
        # at Strong or higher (the in-frame PVS1_Moderate sites do not get it).
        if is_cdh1_canonical_splice(pc):
            strong = any(
                r.criterion == ACMGCriterion.PVS1 and r.triggered and not r.suppressed
                and r.strength in (CriterionStrength.VERY_STRONG, CriterionStrength.STRONG)
                for r in results)
            if not strong:
                for r in results:
                    if (r.criterion == ACMGCriterion.PM5 and r.triggered and not r.suppressed
                            and (r.evidence or "").startswith("PM5_PTC")):
                        r.suppressed = True
                        r.evidence = (r.evidence + " [suppressed: CDH1 splice PM5 "
                                      "requires PVS1_Strong or higher]").strip()
            return
        if pc is None or not requires_pvs1(pc.gene_symbol) or not is_ptc_variant(pc):
            return
        if any(r.criterion == ACMGCriterion.PVS1 and r.triggered and not r.suppressed
               for r in results):
            return
        for r in results:
            if (r.criterion == ACMGCriterion.PM5 and r.triggered and not r.suppressed
                    and (r.evidence or "").startswith("PM5_PTC")):
                r.suppressed = True
                r.evidence = (r.evidence + " [suppressed: PM5_PTC requires PVS1 "
                              "(ENIGMA)]").strip()

    def _apply_pm4_exclusions(
        self, results: list[CriteriaResult], annotation: AnnotationData
    ) -> None:
        """Suppress PM4 when it is mutually exclusive with another triggered
        criterion. For all genes, PM4 is not applied together with PVS1 at any
        strength (ClinGen SVI PVS1 recommendation, Abou Tayoun et al. 2018: avoids
        double-counting PVS1_Moderate and PM4). Gene-specific exclusions from the
        VCEP specifications (KCNQ1/CTLA4/PIK3R1: also PP3) are applied as well."""
        pc = annotation.primary_consequence
        gene = pc.gene_symbol if pc else None
        if any(r.criterion == ACMGCriterion.PVS1 and r.triggered and not r.suppressed
               for r in results):
            for r in results:
                if r.criterion == ACMGCriterion.PM4 and r.triggered and not r.suppressed:
                    r.suppressed = True
                    r.evidence = (r.evidence + " [suppressed: PM4 not with PVS1 "
                                  "(ClinGen SVI PVS1 recommendation)]").strip()
        active = {
            r.criterion.value for r in results if r.triggered and not r.suppressed
        }
        # Co-requirements (LDLR / RS1: "Variant must also meet PM2").
        requires = getattr(self._pm4_regions, "requires", None)
        missing = [c for c in (requires(gene) if requires else ()) if c not in active]
        if missing:
            for r in results:
                if r.criterion == ACMGCriterion.PM4 and r.triggered and not r.suppressed:
                    r.suppressed = True
                    r.evidence = (r.evidence + f" [suppressed: {gene} VCEP PM4 requires "
                                  f"{'+'.join(missing)}]").strip()
        excluded = self._pm4_regions.excludes(gene)
        if not excluded:
            return
        clash = [c for c in excluded if c in active]
        if not clash:
            return
        with_ = "+".join(clash)
        for r in results:
            if r.criterion == ACMGCriterion.PM4 and r.triggered and not r.suppressed:
                r.suppressed = True
                r.evidence = (r.evidence + f" [suppressed: PM4 not with {with_}]").strip()

    def _apply_pp2_co_requirements(
        self, results: list[CriteriaResult], annotation: AnnotationData
    ) -> None:
        pc = annotation.primary_consequence
        gene = pc.gene_symbol if pc else None
        required = self._pp2.requires(gene)
        if not required:
            return
        active = {r.criterion for r in results if r.triggered and not r.suppressed}
        missing = [c for c in required if c not in active]
        if not missing:
            return
        need = "+".join(c.value for c in required)
        for r in results:
            if r.criterion == ACMGCriterion.PP2 and r.triggered and not r.suppressed:
                r.suppressed = True
                r.evidence = (r.evidence + f" [suppressed: PP2 requires {need}]").strip()


def _apply_pm5_requires_pp3(results: list[CriteriaResult], annotation: AnnotationData) -> None:
    """InSiGHT MMR genes ("Only use PM5 if PP3 is supporting for the missense
    change") and RPGR / RS1 ("must meet PP3"): suppress a missense PM5 when PP3
    is not met (PTC-based PM5 is not affected)."""
    from acmg_classifier.criteria.pm5_conditions import REQUIRES_PP3
    pc = annotation.primary_consequence
    if pc is None or pc.gene_symbol not in REQUIRES_PP3:
        return
    if any(r.criterion == ACMGCriterion.PP3 and r.triggered for r in results):
        return
    for r in results:
        if (r.criterion == ACMGCriterion.PM5 and r.triggered and not r.suppressed
                and not (r.evidence or "").startswith("PM5_PTC")):
            r.suppressed = True
            r.evidence = (r.evidence + f" [suppressed: {pc.gene_symbol} VCEP requires "
                          "PP3 for PM5]").strip()


def _apply_pm1_co_requirements(results: list[CriteriaResult], annotation: AnnotationData) -> None:
    """Gene-specific PM1 conditions from the VCEP specifications.

    * ``PM1_CO_REQUIREMENTS``: every required criterion must be triggered and no
      excluded criterion may be triggered (``CODE:Strong`` = met at Strong or
      above), otherwise PM1 is suppressed.
    * ``PM1_DOWNGRADE_WITH``: PM1 is reduced to Supporting in the listed residue
      ranges when one of the listed criteria is met (RYR1 with PS1/PM5).
    * ``PM1_STRONG_EXCLUDES``: criteria suppressed when PM1 is met at Strong
      (FBN1: PS1/PM5)."""
    from acmg_classifier.criteria.pm1_hotspots import (
        PM1_CO_REQUIREMENTS, PM1_DOWNGRADE_WITH, PM1_STRONG_EXCLUDES,
    )
    from acmg_classifier.models.enums import CriterionStrength

    # PM1 regions are numbered on MANE Select (see AnnotationData.rule_consequence).
    pc = annotation.rule_consequence
    gene = pc.gene_symbol if pc else None
    strong = {CriterionStrength.STRONG, CriterionStrength.VERY_STRONG}

    def _active(token: str) -> bool:
        code, _, level = token.partition(":")
        for r in results:
            if r.criterion.value == code and r.triggered and not r.suppressed:
                if not level or r.strength in strong:
                    return True
        return False

    def _pm1() -> CriteriaResult | None:
        return next((r for r in results if r.criterion == ACMGCriterion.PM1
                     and r.triggered and not r.suppressed), None)

    rule = PM1_CO_REQUIREMENTS.get(gene)
    if rule:
        required, excluded = rule
        missing = [c for c in required if not _active(c)]
        clash = [c.replace(":", "_") for c in excluded if _active(c)]
        if missing or clash:
            why = []
            if missing:
                why.append("requires " + "+".join(missing))
            if clash:
                why.append("not with " + "/".join(clash))
            pm1 = _pm1()
            if pm1 is not None:
                pm1.suppressed = True
                pm1.evidence = (pm1.evidence + f" [suppressed: PM1 {'; '.join(why)}]").strip()

    down = PM1_DOWNGRADE_WITH.get(gene)
    pm1 = _pm1()
    if down and pm1 is not None and pm1.strength == CriterionStrength.MODERATE:
        ranges, codes = down
        pos = pc.protein_position if pc else None
        hit = [c for c in codes if _active(c)]
        if pos is not None and hit and any(a <= pos <= b for a, b in ranges):
            pm1.strength = CriterionStrength.SUPPORTING
            pm1.evidence = (pm1.evidence + f" [Moderate->Supporting: with {'/'.join(hit)}]").strip()

    excl = PM1_STRONG_EXCLUDES.get(gene)
    pm1 = _pm1()
    if excl and pm1 is not None and pm1.strength in strong:
        for r in results:
            if r.criterion.value in excl and r.triggered and not r.suppressed:
                r.suppressed = True
                r.evidence = (r.evidence + f" [suppressed: {r.criterion.value} not with "
                              "PM1_Strong]").strip()


# VCEPs that cap PP3 and its combination with PM1 (Pejaver 2022 recommendation,
# stated in the specification): gene -> PP3 ceiling (None = no PP3 ceiling).
#   * SCN1A/1B/2A/3A/8A (GN067-070, GN076): "Strength should be capped at
#     Moderate, and limit the combination of PP3 and PM1 to reach no higher than
#     strong".
#   * PAH (GN006): "PP3 + PM1 should not exceed Strong".
_PP3_PM1_CAP: dict[str, "CriterionStrength | None"] = {}


def _init_pp3_pm1_cap() -> None:
    from acmg_classifier.models.enums import CriterionStrength
    _PP3_PM1_CAP.update({g: CriterionStrength.MODERATE
                         for g in ("SCN1A", "SCN1B", "SCN2A", "SCN3A", "SCN8A")})
    _PP3_PM1_CAP["PAH"] = None
    # General text: OTC "the total strength of PP3 + PM1 can be used at a maximum
    # strength level of Strong (+4 points)"; CYP1B1 "The combination of PP3 and
    # PM1 should not be higher than 4 points".
    _PP3_PM1_CAP["OTC"] = None
    _PP3_PM1_CAP["CYP1B1"] = None


def _apply_pp3_pm1_cap(results: list[CriteriaResult], annotation: AnnotationData) -> None:
    """Cap PP3 (SCN genes: Moderate) and the PP3 + PM1 total at Strong (4 points)
    for the VCEPs that state it; PM1 is reduced (or withheld) to fit."""
    from acmg_classifier.models.enums import CriterionStrength as S
    if not _PP3_PM1_CAP:
        _init_pp3_pm1_cap()
    pc = annotation.rule_consequence or annotation.primary_consequence
    gene = pc.gene_symbol if pc else None
    if gene not in _PP3_PM1_CAP:
        return
    points = {S.SUPPORTING: 1, S.MODERATE: 2, S.THREE_POINT: 3, S.STRONG: 4,
              S.VERY_STRONG: 8}
    by_points = {1: S.SUPPORTING, 2: S.MODERATE, 3: S.THREE_POINT}

    def _met(code):
        return next((r for r in results if r.criterion == code and r.triggered
                     and not r.suppressed), None)

    pp3 = _met(ACMGCriterion.PP3)
    if pp3 is None:
        return
    ceiling = _PP3_PM1_CAP[gene]
    if ceiling is not None and points.get(pp3.strength, 0) > points[ceiling]:
        pp3.evidence = (pp3.evidence + f" [{pp3.strength.value}->{ceiling.value}: "
                        f"{gene} VCEP caps PP3 at {ceiling.value}]").strip()
        pp3.strength = ceiling
    pm1 = _met(ACMGCriterion.PM1)
    if pm1 is None:
        return
    room = 4 - points.get(pp3.strength, 0)
    if points.get(pm1.strength, 0) <= room:
        return
    if room <= 0:
        pm1.suppressed = True
        pm1.evidence = (pm1.evidence + f" [suppressed: {gene} VCEP — PP3 + PM1 must not "
                        "exceed Strong]").strip()
    else:
        new = by_points[room]
        pm1.evidence = (pm1.evidence + f" [{pm1.strength.value}->{new.value}: {gene} VCEP "
                        "— PP3 + PM1 must not exceed Strong]").strip()
        pm1.strength = new


# Combined-weight ceilings from the general "VCEP Specifications" text of the CSpec
# pages: gene -> [(criteria in the order they are reduced, max points, wording)].
#   * CYP1B1: "the combination of PP3, PM1 and PM5 should not be higher than 5
#     points, and the combination of PP3, PM1 and PS1 should not be higher than 6
#     points" (PP3 + PM1 <= 4 is applied first, in _apply_pp3_pm1_cap).
#   * MYOC: "The combination of PP3 and PM5 should not be higher than 5 points, and
#     the combination of PP3 and PS1 should not be higher than 6 points".
#   * F8 / F9: "Combined weight of codes PM1 and PM5 applied for a single variant
#     can only equal strong".
#   * TP53: "If both PS1 and PM5 are met, apply the strongest weight possible for
#     each rule code not to exceed a combined strength of strong (4 points)".
# The specifications do not say which criterion gives way; the comparator-count
# criterion (PM5) or the predictor (PP3) is reduced before PS1 / PM1.
_COMBINATION_CAPS: dict[str, tuple[tuple[tuple[str, ...], int, str], ...]] = {
    "CYP1B1": ((("PM5", "PM1", "PP3"), 5, "PP3 + PM1 + PM5 <= 5 points"),
               (("PP3", "PM1", "PS1"), 6, "PP3 + PM1 + PS1 <= 6 points")),
    "MYOC": ((("PM5", "PP3"), 5, "PP3 + PM5 <= 5 points"),
             (("PP3", "PS1"), 6, "PP3 + PS1 <= 6 points")),
    "F8": ((("PM5", "PM1"), 4, "PM1 + PM5 <= Strong"),),
    "F9": ((("PM5", "PM1"), 4, "PM1 + PM5 <= Strong"),),
    "TP53": ((("PM5", "PS1"), 4, "PS1 + PM5 <= Strong"),),
    # DNAH5 (GN134): "PM1 can be combined with PM5 and/or PP3, however, their
    # combined strength is limited to strong" ("a variant cannot meet PM1 in
    # combination with PP3_Strong").
    "DNAH5": ((("PM5", "PM1", "PP3"), 4, "PM1 + PM5 + PP3 <= Strong"),),
}


def _apply_combination_caps(results: list[CriteriaResult], annotation: AnnotationData) -> None:
    from acmg_classifier.models.enums import CriterionStrength as S
    pc = annotation.rule_consequence or annotation.primary_consequence
    rules = _COMBINATION_CAPS.get(pc.gene_symbol if pc else None)
    if not rules:
        return
    gene = pc.gene_symbol
    points = {S.SUPPORTING: 1, S.MODERATE: 2, S.THREE_POINT: 3, S.STRONG: 4,
              S.VERY_STRONG: 8}
    by_points = {1: S.SUPPORTING, 2: S.MODERATE, 3: S.THREE_POINT, 4: S.STRONG}
    for order, cap, wording in rules:
        met = {}
        for r in results:
            if r.criterion.value in order and r.triggered and not r.suppressed:
                met[r.criterion.value] = r
        if len(met) < 2:
            continue
        excess = sum(points.get(r.strength, 0) for r in met.values()) - cap
        for code in order:
            if excess <= 0:
                break
            r = met.get(code)
            if r is None:
                continue
            have = points.get(r.strength, 0)
            new = max(0, have - excess)
            excess -= have - new
            if new == 0:
                r.suppressed = True
                r.evidence = (r.evidence + f" [suppressed: {gene} VCEP — {wording}]").strip()
            else:
                r.evidence = (r.evidence + f" [{r.strength.value}->{by_points[new].value}: "
                              f"{gene} VCEP — {wording}]").strip()
                r.strength = by_points[new]


# ABCA4 (BP7 general text): "BP4 is not used in combination with this rule code".
_BP7_NOT_WITH_BP4 = frozenset({"ABCA4"})


def _apply_bp7_bp4_exclusion(results: list[CriteriaResult], annotation: AnnotationData) -> None:
    pc = annotation.primary_consequence
    if pc is None or pc.gene_symbol not in _BP7_NOT_WITH_BP4:
        return
    if not any(r.criterion == ACMGCriterion.BP7 and r.triggered and not r.suppressed
               for r in results):
        return
    for r in results:
        if r.criterion == ACMGCriterion.BP4 and r.triggered and not r.suppressed:
            r.suppressed = True
            r.evidence = (r.evidence + f" [suppressed: {pc.gene_symbol} VCEP — BP4 is not "
                          "used in combination with BP7]").strip()


# SLC6A8 (CCDS VCEP): "BS1 and BS2 should not be co-applied based on the number of
# homo- or hemizygotes present in gnomAD".
_BS1_BS2_EXCLUSIVE = frozenset({"SLC6A8"})


def _apply_bs1_bs2_exclusion(results: list[CriteriaResult], annotation: AnnotationData) -> None:
    pc = annotation.primary_consequence
    if pc is None or pc.gene_symbol not in _BS1_BS2_EXCLUSIVE:
        return
    if not any(r.criterion == ACMGCriterion.BS1 and r.triggered and not r.suppressed
               for r in results):
        return
    for r in results:
        if (r.criterion == ACMGCriterion.BS2 and r.triggered and not r.suppressed
                and (r.evidence or "").startswith("gnomAD")):
            r.suppressed = True
            r.evidence += (f" [suppressed: {pc.gene_symbol} VCEP — BS2 from gnomAD counts "
                           "is not co-applied with BS1]")


def _apply_bs3_text_ps3_exclusion(results: list[CriteriaResult]) -> None:
    """PS3 mined from ClinVar texts is suppressed when BS3 is met. BS3 only comes from
    curated evidence or calibrated assay data, which outrank a text match that cannot
    tell how the study was validated. PS3 from a curator or from assay data is kept."""
    from acmg_classifier.criteria.curated_sources import SRC_TEXT_MINING

    if not any(r.criterion == ACMGCriterion.BS3 and r.triggered and not r.suppressed
               for r in results):
        return
    for r in results:
        if (r.criterion == ACMGCriterion.PS3 and r.triggered and not r.suppressed
                and (r.evidence or "").startswith(SRC_TEXT_MINING)):
            r.suppressed = True
            r.evidence += " [suppressed: BS3 met; text-mined PS3 is not applied against it]"


def _apply_tp53_functional_caveats(results: list[CriteriaResult], annotation: AnnotationData) -> None:
    """TP53 VCEP: PS3/BS3 from protein-level assays (Kato, Giacomelli...) are not
    applied when PP3 is based on SpliceAI; PS3 is not applied with PVS1 at full
    strength and is downgraded to Moderate with PVS1_Strong. Only results from the
    systematic TP53 functional data are touched (curated entries are left as given)."""
    from acmg_classifier.criteria.tp53_functional import SRC_TP53_FUNCTIONAL
    from acmg_classifier.criteria.functional_assays import SRC_MAVEDB, SRC_VCEP_TABLE
    from acmg_classifier.models.enums import CriterionStrength

    pc = annotation.primary_consequence
    if pc is None or pc.gene_symbol != "TP53":
        return
    func = [r for r in results if r.criterion in (ACMGCriterion.PS3, ACMGCriterion.BS3)
            and r.triggered and not r.suppressed
            and (r.evidence or "").startswith((SRC_TP53_FUNCTIONAL, SRC_MAVEDB, SRC_VCEP_TABLE))]
    if not func:
        return
    splice_pp3 = any(r.criterion == ACMGCriterion.PP3 and r.triggered
                     and "splice impact" in (r.evidence or "") for r in results)
    pvs1 = next((r for r in results if r.criterion == ACMGCriterion.PVS1
                 and r.triggered and not r.suppressed), None)
    for r in func:
        if splice_pp3:
            r.suppressed = True
            r.evidence += " [suppressed: TP53 VCEP — not with SpliceAI-based PP3]"
        elif r.criterion == ACMGCriterion.PS3 and pvs1 is not None:
            if pvs1.strength == CriterionStrength.VERY_STRONG:
                r.suppressed = True
                r.evidence += " [suppressed: TP53 VCEP — not with PVS1]"
            elif pvs1.strength == CriterionStrength.STRONG and r.strength == CriterionStrength.STRONG:
                r.strength = CriterionStrength.MODERATE
                r.evidence += " [downgraded to Moderate: TP53 VCEP — PVS1_Strong]"


def _apply_ps4_pm3_exclusion(results: list[CriteriaResult], annotation: AnnotationData, cfg) -> None:
    """Non-VCEP genes: when PM3 and PS4 are both met, keep PM3 and suppress PS4,
    stating the reason in the PS4 evidence."""
    from acmg_classifier.classification.gene_validity import _vcep_genes

    pc = annotation.primary_consequence
    gene = pc.gene_symbol if pc else None
    if gene and gene in _vcep_genes(getattr(cfg, "disease_prevalence_tsv", None)):
        return
    active = {r.criterion for r in results if r.triggered and not r.suppressed}
    if ACMGCriterion.PM3 not in active or ACMGCriterion.PS4 not in active:
        return
    for r in results:
        if r.criterion == ACMGCriterion.PS4 and r.triggered and not r.suppressed:
            r.suppressed = True
            r.evidence = ((r.evidence or "") + " [suppressed: PS4 not applied because PM3 is met "
                          "(in-trans evidence takes priority; avoids counting the same probands twice; "
                          "gene without a VCEP specification)]").strip()


def apply_ps1_splice_table2(results: list[CriteriaResult]) -> None:
    """PS1 for splicing (ClinGen SVI, Walker et al. 2023, Table 2).

    The strength depends on where the variant lies and on its baseline code:

    * outside the ±1,2 positions (baseline PP3): same-nucleotide comparator
      P → PS1, LP → PS1_Moderate; PS1 is not applied without PP3;
    * at ±1,2 (or another variant with PVS1) with PVS1 (Very Strong): comparator in
      the same ±1,2 dinucleotide P → PS1_Supporting, LP → not applicable;
    * with PVS1_Strong / _Moderate / _Supporting: P → PS1, LP → not applicable;
    * a canonical variant without PVS1 does not get PS1.

    Comparators elsewhere in the splice motif are not used by HUVar. Genes whose
    VCEP specifies its own splice rule (``ps1.PS1_SPLICE_VCEP_RULE``) are left
    as evaluated (same nucleotide; P -> PS1, LP -> PS1_Moderate)."""
    from acmg_classifier.criteria.pathogenic.ps1 import SPLICE_TAG
    from acmg_classifier.models.enums import CriterionStrength as S

    ps1 = next((r for r in results if r.criterion == ACMGCriterion.PS1 and r.triggered
                and not r.suppressed and SPLICE_TAG in (r.evidence or "")), None)
    if ps1 is None:
        return
    tag = ps1.evidence.split(SPLICE_TAG, 1)[1].split("]", 1)[0]
    site, _, comp = tag.partition(":")
    if site == "vcep":
        return  # the VCEP's own splice rule (same nucleotide, comparator strength)
    pvs1 = next((r for r in results if r.criterion == ACMGCriterion.PVS1 and r.triggered
                 and not r.suppressed), None)
    pp3 = any(r.criterion == ACMGCriterion.PP3 and r.triggered for r in results)

    def _drop(why: str) -> None:
        ps1.suppressed = True
        ps1.evidence = (ps1.evidence + f" [suppressed: Walker 2023 Table 2 — {why}]").strip()

    if pvs1 is not None or site == "canonical":
        if pvs1 is None:
            _drop("canonical ±1,2 variant without PVS1")
        elif comp != "P":
            _drop("likely pathogenic comparator with PVS1: not applicable")
        elif pvs1.strength == S.VERY_STRONG:
            if ps1.strength != S.SUPPORTING:
                ps1.strength = S.SUPPORTING
                ps1.evidence += " [Walker 2023 Table 2: PS1_Supporting with PVS1]"
        else:
            ps1.evidence += f" [Walker 2023 Table 2: PS1 with PVS1_{pvs1.strength.value}]"
        return
    if not pp3:
        _drop("PS1 for splicing outside ±1,2 requires PP3")


_SCID_DOWN = {CriterionStrength.STRONG: CriterionStrength.MODERATE,
              CriterionStrength.MODERATE: CriterionStrength.SUPPORTING}


def _apply_scid_pm5(results: list[CriteriaResult]) -> None:
    """SCID VCEP PM5 point table (nonsense variants): "The VUA must ... meet
    PM2_Supporting"; "PM5_Strong should be downgraded to PM5_Moderate if PVS1 is
    applied at any strength"; "PM5_Moderate ... downgraded to PM5_Supporting if
    PVS1_VeryStrong is applied"."""
    from acmg_classifier.criteria.pm5_ptc import SCID_EVIDENCE_PREFIX
    by = {r.criterion: r for r in results}
    pm5 = by.get(ACMGCriterion.PM5)
    if (pm5 is None or not pm5.triggered or pm5.suppressed
            or not (pm5.evidence or "").startswith(SCID_EVIDENCE_PREFIX)):
        return
    pm2 = by.get(ACMGCriterion.PM2)
    if pm2 is None or not pm2.triggered or pm2.suppressed:
        pm5.suppressed = True
        pm5.evidence = (pm5.evidence + " [suppressed: SCID point table requires PM2]").strip()
        return
    pvs1 = by.get(ACMGCriterion.PVS1)
    if pvs1 is None or not pvs1.triggered or pvs1.suppressed:
        return
    if pm5.strength == CriterionStrength.STRONG or (
            pm5.strength == CriterionStrength.MODERATE
            and pvs1.strength == CriterionStrength.VERY_STRONG):
        new = _SCID_DOWN[pm5.strength]
        pm5.evidence = (pm5.evidence + f" [downgraded {pm5.strength.value} -> {new.value} "
                        f"with PVS1 ({pvs1.strength.value}), SCID VCEP]")
        pm5.strength = new
