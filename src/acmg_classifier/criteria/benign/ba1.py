"""BA1 -- allele frequency >5% in gnomAD (stand-alone benign)."""
from __future__ import annotations
from acmg_classifier.config import Config
from acmg_classifier.criteria.base import CriterionEvaluator
from acmg_classifier.models.annotation import AnnotationData
from acmg_classifier.models.criteria import CriteriaResult
from acmg_classifier.models.enums import ACMGCriterion
from acmg_classifier.models.variant import VariantRecord
from acmg_classifier.models.supplement import SupplementEntry
from acmg_classifier.criteria.allele_frequency import DiseaseThresholds, variant_listed


class BA1Evaluator(CriterionEvaluator):
    """BA1 cutoff is disease-specific (Whiffin/Ware: min(0.05, 10 x maxAF)),
    falling back to the ACMG 2015 stand-alone benign 5% when no per-gene
    parameters are available."""

    def __init__(self, cfg: Config) -> None:
        self._cfg = cfg
        self._thresholds = DiseaseThresholds(cfg.disease_prevalence_tsv)
        # gnomAD coverage for the ENIGMA BRCA1/2 read-depth condition; optional.
        from acmg_classifier.local_db.coverage_db import CoverageDB
        try:
            self._coverage = CoverageDB(getattr(cfg, "gnomad_coverage_db", None))
        except Exception:  # noqa: BLE001 - no coverage DB -> gate skipped
            self._coverage = None

    def evaluate(
        self,
        variant: VariantRecord,
        annotation: AnnotationData,
        supplement: list[SupplementEntry] | None = None,
    ) -> CriteriaResult:
        # Absent or filter-failed gnomAD records cannot establish BA1 — we
        # need a *high* observed frequency, which requires a valid record.
        gd = annotation.gnomad
        if gd is None or not gd.filter_pass:
            return CriteriaResult.not_met(ACMGCriterion.BA1, "No valid gnomAD record")

        pc = annotation.primary_consequence
        gene = pc.gene_symbol if pc else ""
        gt = self._thresholds.get(gene)
        threshold = gt.ba1

        # Variant-level BA1 exclusion: VCEP "BS1 exception" variants (LGMD
        # common pathogenic / hypomorphic / founder alleles) are barred from
        # BA1 as well as BS1, whatever their population frequency.
        # The VCEP lists are written in MANE Select numbering (rule_consequence).
        rc = annotation.rule_consequence
        hit = variant_listed(gt.ba1_exclude, rc.hgvs_c if rc else None, rc.hgvs_p if rc else None)
        if hit:
            return CriteriaResult.not_met(
                ACMGCriterion.BA1,
                f"{gene}: VCEP excludes BA1/BS1 for {hit} "
                "(common pathogenic / hypomorphic / founder allele)",
            )

        # Homozygote/hemizygote-count OR-clause (SLC6A8, OTC: BA1 if >=10 hom or
        # hemizygotes regardless of frequency). Evaluated first since it is an
        # independent path to BA1.
        if gt.ba1_hom_count is not None:
            n_hh = (gd.nhomalt or 0) + (gd.nhemi or 0)
            if n_hh >= gt.ba1_hom_count:
                return CriteriaResult.met(
                    ACMGCriterion.BA1,
                    evidence=(f"{n_hh} gnomAD homo/hemizygotes >= {gt.ba1_hom_count} "
                              f"for {gene or 'default'} (BA1 count rule)"),
                )

        # Same prefer-FAF95 logic as PM2/PS4: FAF gives the most conservative
        # estimate; only fall back to the POINT popmax AF if FAF is unavailable.
        # The fallback is flagged in the metric label because the point AF lacks
        # the 95% CI sparse-data correction and can over-fire.
        faf = gd.faf95_popmax
        metric = "gnomAD FAF95_popmax"
        if faf is None:
            faf = gd.popmax_af if gd.popmax_af is not None else (gd.af or 0.0)
            metric = "gnomAD popmax AF (FAF95 unavailable)"

        # Non-cancer subset (ENIGMA BRCA1/2): judge BA1 on the non-cancer subset's
        # popmax FAF95 (recomputed at build time from the per-group non-cancer
        # AC/AN). Fall back to the overall FAF95 (noting it) when the companion
        # non-cancer value is unavailable.
        if gt.af_subset == "non_cancer":
            if gd.faf95_non_cancer is not None:
                faf = gd.faf95_non_cancer
                metric = "gnomAD FAF95 (non-cancer)"
            else:
                metric += " [non-cancer subset unavailable → overall]"

        # X-linked genes whose VCEP defines the cutoff "in males" (RPGR, RS1,
        # ABCD1, SLC6A8, OTC): compare against the male (XY) allele frequency.
        # Fall back to the overall FAF when AF_XY is unavailable (e.g. a gnomAD
        # DB built before the af_xy column).
        if gt.af_basis == "males" and gd.af_xy is not None:
            faf = gd.af_xy
            metric = "gnomAD AF_XY (males)"

        # Point-estimate basis: a few VCEPs define BA1/BS1 on the grpmax/popmax
        # POINT allele frequency (not FAF95). Honour that for af_basis="popmax"
        # genes unless globally disabled (Config.popmax_af_basis=False → FAF95).
        if (gt.af_basis == "popmax" and self._cfg.popmax_af_basis
                and gd.popmax_af is not None):
            faf = gd.popmax_af
            metric = "gnomAD popmax AF (point)"

        # "99.99% CI" (CDH1, F8 / F9 VCEPs): the filtering AF at 99.99% confidence,
        # from the GrpMax population's allele count / number. Without those counts
        # the gnomAD FAF95 (or the point AF) stays in use, and the metric says so.
        if gt.af_basis == "faf9999":
            from acmg_classifier.criteria.allele_frequency import filtering_af
            f9999 = filtering_af(gd.ac_grpmax, gd.an_grpmax)
            if f9999 is not None:
                faf = f9999
                metric = "gnomAD GrpMax filtering AF (99.99% CI)"
            else:
                metric += " [99.99% CI not computable: GrpMax AC/AN unavailable]"

        # No FAF95 (gnomAD computes it only when the grpmax group has more than one
        # observation): the ClinGen/VCEP frequency rules are defined on FAF95 in
        # populations with >1 observation, so a single-observation point AF must
        # not establish BA1. Only the explicit point-AF / male-AF bases above
        # replace FAF95.
        if gd.filter_flag:
            # gnomAD v4.1 joint record that failed QC in one dataset only.
            metric += f" [joint FILTER={gd.filter_flag}: passed in the other dataset]"
        self.note(af_metric=metric, af_value=f"{faf:.3g}", ba1_cutoff=f"{threshold:.3g}")
        if metric.startswith("gnomAD popmax AF (FAF95 unavailable)"):
            return CriteriaResult.not_met(
                ACMGCriterion.BA1,
                f"gnomAD FAF95 unavailable (single observation; popmax AF={faf:.3g}); "
                f"BA1 not applied",
            )

        # 3 significant figures rather than 4 fixed decimals — disease-specific
        # BA1 cutoffs can be ~1e-3/1e-5, which ".4f" rounds misleadingly. The
        # comparison uses full float precision regardless of this display.
        if faf >= threshold:
            from acmg_classifier.criteria.allele_frequency import min_alleles_block
            few = min_alleles_block(gene, gd)
            if not few:
                from acmg_classifier.criteria.allele_frequency import depth_block
                few = depth_block(self._coverage, gene, variant)
            if few:
                return CriteriaResult.not_met(
                    ACMGCriterion.BA1,
                    f"{metric}={faf:.3g} >= BA1 threshold {threshold:.3g} but {few}",
                )
            return CriteriaResult.met(
                ACMGCriterion.BA1,
                evidence=f"{metric}={faf:.3g} >= BA1 threshold {threshold:.3g} for {gene or 'default'}",
            )
        return CriteriaResult.not_met(
            ACMGCriterion.BA1,
            f"{metric}={faf:.3g} < BA1 threshold {threshold:.3g}",
        )
