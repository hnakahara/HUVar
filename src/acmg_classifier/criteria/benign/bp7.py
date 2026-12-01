"""BP7 -- synonymous/deep-intronic variant with no predicted splice impact (Walker 2023 expansion)."""
from __future__ import annotations
from acmg_classifier.config import Config
from acmg_classifier.criteria.base import CriterionEvaluator
from acmg_classifier.models.annotation import AnnotationData
from acmg_classifier.models.criteria import CriteriaResult
from acmg_classifier.models.enums import ACMGCriterion, ConsequenceType, CriterionStrength
from acmg_classifier.models.variant import VariantRecord
from acmg_classifier.models.supplement import SupplementEntry

# Walker 2023 splice-impact safe-distance thresholds. Variants closer to
# the splice site are inside the canonical donor/acceptor consensus and
# cannot satisfy BP7 even with a low splice-tool score. The asymmetric
# cutoffs (+7 vs -21) reflect biology: branch points and polypyrimidine
# tracts extend much further upstream of the acceptor than downstream of
# the donor.
_DEEP_INTRONIC_DONOR_MIN = 7       # >= +7  (downstream of donor)
_DEEP_INTRONIC_ACCEPTOR_MAX = -21  # <= -21 (upstream of acceptor)
# Canonical splice dinucleotides are +/-1,2; the "noncanonical" VCEP range admits
# any intronic position beyond them, i.e. |distance| >= 3.
_NONCANONICAL_MIN_ABS = 3


def _intronic_eligible(pc, mode: str = "", cutoffs: tuple[int, int] | None = None) -> bool:
    """Whether an intronic variant is far enough from the splice site for BP7.

    Default (Walker 2023): deep-intronic only (donor >= +7, acceptor <= -21).
    ``"noncanonical"`` (RASopathy / PIK3 VCEPs): any intronic position beyond the
    canonical +/-1,2 sites (|distance| >= 3).
    ``"parametric"`` (per-gene ``cutoffs`` = ``(donor_min, acceptor_max)``, e.g.
    the Cardiomyopathy panel's ``(7, -4)``): donor >= donor_min or
    acceptor <= acceptor_max.
    The benign-splice gate downstream still guards against a predicted cryptic
    site. Returns False when distance is unknown — we refuse to assume safety
    without evidence."""
    dist = pc.intron_distance_from_splice
    if dist is None:
        return False
    if mode == "noncanonical":
        return abs(dist) >= _NONCANONICAL_MIN_ABS
    if mode == "parametric" and cutoffs is not None:
        donor_min, acceptor_max = cutoffs
        return dist >= donor_min or dist <= acceptor_max
    return dist >= _DEEP_INTRONIC_DONOR_MIN or dist <= _DEEP_INTRONIC_ACCEPTOR_MAX


def _splice_benign(annotation: AnnotationData, cutoff: float = 0.10) -> bool:
    """Splice predictor agrees the variant has no impact.

    Walker 2023 calibrates SpliceAI ≤ 0.10 as "no impact" (Supporting BP4); some
    VCEPs override the cutoff per gene (LGMD 0.05, RUNX1/RPGR 0.20). SQUIRLS lacks
    an equivalent calibration so we use < 0.20 as a practical approximation
    matching the lower BP4 bound — see README caveat (SQUIRLS is not rescaled by
    the SpliceAI per-gene cutoff)."""
    sp = annotation.splice
    if sp is None or not sp.is_available:
        return False
    if sp.tool == "spliceai" and sp.max_delta is not None:
        return sp.max_delta <= cutoff
    # OpenSpliceAI shares SpliceAI's 0–1 delta scale, so the same per-gene
    # "no impact" cutoff applies.
    if sp.tool == "openspliceai" and sp.max_delta is not None:
        return sp.max_delta <= cutoff
    if sp.tool == "squirls" and sp.raw_score is not None:
        return sp.raw_score < 0.20
    # MMSplice DISABLED — retained, commented out, for later:
    # if sp.tool == "mmsplice" and sp.raw_score is not None:
    #     # |delta_logit_psi| < 0.5 → minimal predicted splice effect (matches BP4).
    #     return abs(sp.raw_score) < 0.5
    return False


# VCEPs whose BP7 text admits UTR / non-coding exonic variants besides synonymous
# and intronic ones (scored on the same splice + conservation gates):
#   RASopathy GN004 / LZTR1 GN094 "intronic positions (except canonical splice
#   sites) or non-coding variants"; Brain Malformations GN018 "non-coding variants
#   in the UTRs"; MYOC GN019 "intronic/noncoding"; RPGR / RS1 GN106 / GN126
#   "noncoding variants"; LGMD v2.0 (ANO5, CAPN3, DYSF, SGCA/B/D/G) "synonymous,
#   UTR, and intronic variants"; RUNX1 (Myeloid Malignancy VCEP applies BP7 to
#   UTR variants with SpliceAI <= 0.20 in its eRepo classifications). DICER1's
#   non-coding clause needs a primate / mammal reference-allele check and is not
#   included.
BP7_NONCODING_GENES = frozenset({
    "AKT3", "MTOR", "PIK3CA", "PIK3R2", "MYOC", "RPGR", "RS1",
    "BRAF", "HRAS", "KRAS", "MAP2K1", "MAP2K2", "MRAS", "NRAS", "PPP1CB", "PTPN11",
    "RAF1", "RIT1", "RRAS2", "SHOC2", "SOS1", "SOS2", "LZTR1",
    "ANO5", "CAPN3", "DYSF", "SGCA", "SGCB", "SGCD", "SGCG",
    "RUNX1",
})
_UTR_CONSEQUENCES = (ConsequenceType.FIVE_PRIME_UTR, ConsequenceType.THREE_PRIME_UTR)

# VCEPs that apply BP7 above its Supporting default (ABCA4: BP7 at Moderate for
# an intronic or synonymous variant "when Splice AI prediction is <0.1").
_BP7_STRENGTH = {"ABCA4": CriterionStrength.MODERATE}


class BP7Evaluator(CriterionEvaluator):
    """
    Walker 2023 expanded BP7 applies to:
    1. Synonymous variants with no predicted splice impact
    2. Intronic variants >= +7 or <= -21 bp from canonical splice site
    """

    def __init__(self, cfg: Config) -> None:
        self._cfg = cfg
        from acmg_classifier.local_db.conservation import PhyloPReader
        from acmg_classifier.criteria.bp_genes import BPApplicability
        self._phylop = PhyloPReader(cfg.phylop_bigwig)
        # Per-gene phyloP "highly conserved" cutoff from the VCEP specs; falls
        # back to the global default when a gene has no VCEP cutoff.
        self._spec = BPApplicability(cfg.disease_prevalence_tsv)

    def _conservation_block(self, variant: VariantRecord, gene: str | None) -> str | None:
        """Return a not-met reason when the position is highly conserved (so BP7
        must not fire), or None when the gate passes or is unavailable.

        ACMG/Walker BP7 requires the nucleotide to be NOT highly conserved. The
        cutoff is the gene's VCEP phyloP threshold when specified (e.g. CDH1-style
        neurodev panels 0.1, VHL 0.2, RPGR 0, GP genes 1.5), else the global
        default ``bp7_phylop_max`` (2.0, phyloP100way). The gate is applied only
        when phyloP is available; otherwise it is skipped (graceful degradation).

        A VCEP that declared conservation NON-informative (TP53, GALT, the SCID
        T-/B-cell genes) skips the gate entirely — phyloP is not consulted."""
        if self._spec.bp7_conservation_na(gene):
            return None
        if not self._phylop.is_available():
            return None
        score = self._phylop.value(variant.chrom, variant.pos)
        if score is None:
            return None
        cutoff = self._spec.bp7_phylop(gene)
        if cutoff is None:
            cutoff = self._cfg.bp7_phylop_max
        self.note(phylop=f"{score:.2f}", phylop_cutoff=f"<{cutoff:g}")
        if score >= cutoff:
            return f"highly conserved (phyloP={score:.2f} >= {cutoff})"
        return None

    def evaluate(
        self,
        variant: VariantRecord,
        annotation: AnnotationData,
        supplement: list[SupplementEntry] | None = None,
    ) -> CriteriaResult:
        pc = annotation.primary_consequence
        if pc is None:
            return CriteriaResult.not_met(ACMGCriterion.BP7, "No consequence")

        # Synonymous branch: requires a splice-tool agreement because a
        # silent codon change can still create/destroy a splice site. We do
        # NOT auto-fire on "synonymous alone" — that was the pre-Walker
        # behaviour and is now known to mis-classify exonic splice variants.
        splice_cutoff = self._spec.bp7_splice_cutoff(pc.gene_symbol)
        splice_cutoff = splice_cutoff if splice_cutoff is not None else 0.10
        if pc.consequence == ConsequenceType.SYNONYMOUS:
            from acmg_classifier.criteria import exon_edges
            window = exon_edges.BP7_SYNONYMOUS_EDGE.get(pc.gene_symbol or "")
            if window is not None:
                edge = exon_edges.exon_edge_hit(annotation.rule_consequence or pc, window)
                if edge:
                    return CriteriaResult.not_met(
                        ACMGCriterion.BP7,
                        f"{pc.gene_symbol}: synonymous variant in the {edge} "
                        "(splice region; not eligible for BP7 per VCEP)",
                    )
            if _splice_benign(annotation, splice_cutoff):
                blocked = self._conservation_block(variant, pc.gene_symbol)
                if blocked:
                    return CriteriaResult.not_met(
                        ACMGCriterion.BP7, f"Synonymous, splice benign, but {blocked}",
                    )
                sp = annotation.splice
                return CriteriaResult.met(
                    ACMGCriterion.BP7,
                    strength=_BP7_STRENGTH.get(pc.gene_symbol, CriterionStrength.SUPPORTING),
                    evidence=f"Synonymous + {sp.tool} score benign + not highly conserved",
                )
            return CriteriaResult.not_met(
                ACMGCriterion.BP7,
                "Synonymous but splice impact not ruled out",
            )

        # Intronic branch: BP7 requires BOTH that the variant is outside the
        # splice consensus (distance) AND that splicing-prediction algorithms
        # predict no impact (Walker 2023 / ClinGen SVI). Distance alone is NOT
        # sufficient — a deep-intronic variant can still create a cryptic splice
        # site — so we withhold BP7 when no splice predictor confirms no impact.
        #
        # The eligible distance range is per-gene: the Walker default admits only
        # DEEP-intronic variants (+7/-21, consequence INTRON); the RASopathy /
        # PIK3 VCEPs admit any intronic position except the canonical +/-1,2
        # sites, which also pulls in the +3..+8 / -3..-8 SPLICE_REGION variants.
        mode = self._spec.bp7_intronic_mode(pc.gene_symbol)
        cutoffs = self._spec.bp7_intronic_cutoffs(pc.gene_symbol)
        # noncanonical and parametric modes can admit splice-region positions
        # (e.g. an acceptor cutoff of -4 falls in the -3..-8 SPLICE_REGION band),
        # so both pull in SPLICE_REGION variants; the default Walker mode is
        # deep-intronic only.
        # The default Walker range (+7/-21) also reaches SPLICE_REGION: VEP calls
        # +7/+8 splice_region_variant, so an intronic SPLICE_REGION variant with a
        # known distance goes through the same distance gate (exonic splice-region
        # changes carry no intronic distance and stay out).
        intronic_types = (ConsequenceType.INTRON, ConsequenceType.SPLICE_REGION)
        if pc.consequence == ConsequenceType.SPLICE_REGION and mode not in (
                "noncanonical", "parametric") and pc.intron_distance_from_splice is None:
            intronic_types = (ConsequenceType.INTRON,)
        if pc.consequence in intronic_types:
            if not _intronic_eligible(pc, mode, cutoffs):
                return CriteriaResult.not_met(
                    ACMGCriterion.BP7,
                    f"Intronic but within splice consensus (dist="
                    f"{pc.intron_distance_from_splice})",
                )
            if not _splice_benign(annotation, splice_cutoff):
                return CriteriaResult.not_met(
                    ACMGCriterion.BP7,
                    "Intronic but splice impact not ruled out "
                    "(no splice prediction of no impact)",
                )
            blocked = self._conservation_block(variant, pc.gene_symbol)
            if blocked:
                return CriteriaResult.not_met(
                    ACMGCriterion.BP7, f"Intronic, splice benign, but {blocked}",
                )
            if mode == "noncanonical":
                range_desc = "intronic outside canonical +/-1,2"
            elif mode == "parametric" and cutoffs is not None:
                range_desc = f"intronic (donor>=+{cutoffs[0]}/acceptor<={cutoffs[1]})"
            else:
                range_desc = "deep intronic (+7/-21)"
            return CriteriaResult.met(
                ACMGCriterion.BP7,
                strength=_BP7_STRENGTH.get(pc.gene_symbol, CriterionStrength.SUPPORTING),
                evidence=(
                    f"{range_desc} (dist={pc.intron_distance_from_splice}) "
                    "and splice score benign + not highly conserved (Walker 2023)"
                ),
            )

        # UTR / non-coding exonic branch for the VCEPs listed in
        # BP7_NONCODING_GENES: same splice-prediction and conservation gates.
        if pc.consequence in _UTR_CONSEQUENCES and pc.gene_symbol in BP7_NONCODING_GENES:
            if not _splice_benign(annotation, splice_cutoff):
                return CriteriaResult.not_met(
                    ACMGCriterion.BP7,
                    f"{pc.gene_symbol}: UTR variant but splice impact not ruled out",
                )
            blocked = self._conservation_block(variant, pc.gene_symbol)
            if blocked:
                return CriteriaResult.not_met(
                    ACMGCriterion.BP7, f"UTR variant, splice benign, but {blocked}",
                )
            sp = annotation.splice
            return CriteriaResult.met(
                ACMGCriterion.BP7,
                strength=_BP7_STRENGTH.get(pc.gene_symbol, CriterionStrength.SUPPORTING),
                evidence=(f"{pc.gene_symbol} VCEP: UTR (non-coding) variant + {sp.tool} "
                          f"score benign (<= {splice_cutoff:g}) + not highly conserved"),
            )

        return CriteriaResult.not_met(
            ACMGCriterion.BP7,
            "Not a synonymous or deep-intronic variant",
        )
