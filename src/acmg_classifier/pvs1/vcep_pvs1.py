"""Gene-specific PVS1 decision trees from ClinGen VCEP specifications.

Several VCEPs publish a gene-specific PVS1 decision tree that deviates from the
generic ClinGen SVI 2019 tree (Abou Tayoun et al. 2018). The deviations that
cause the generic tree to *under-call* (PVS1 false-negatives) are:

* **Critical-region / codon-range truncation gates** — for genes where NMD is
  not predicted (single-exon genes such as RAG1/GP9) or where the truncation
  escapes NMD in the last exon, the VCEP still grants PVS1/Strong/Moderate based
  on whether the truncation removes a critical domain (rather than withholding
  PVS1 as the generic tree does when no protein domain is annotated).
* **Initiation-codon strength overrides** — the generic tree fixes start-loss at
  Moderate, but VCEPs assign Strong (RPE65), Supporting (GCK) or N/A (VHL, where
  the downstream p19 start codon at Met54 rescues a Met1 loss).
* **Canonical ±1,2 splice / whole-gene deletion** — the VCEPs grant PVS1
  (Very Strong) for these prediction-independently; the generic tree can downgrade
  them via the ClinVar-count strength caps or when no splice predictor is loaded.

Because the handler returns a *final* strength (like :mod:`acmg_classifier.pvs1.apc`),
it runs BEFORE the generic tree and its strength caps, which is what removes the
false-negatives.

Each gene's transcript and protein length (MANE Select) is recorded in the spec
for traceability; codon bands are 1-based and inclusive on the spec transcript.

Out of scope (deferred to the generic tree or returned as ``None``): exon-level
duplication "proven/presumed in tandem" distinctions and RNA-evidence strength
modifiers, which require data not available at this layer.
"""
from __future__ import annotations

import re

from dataclasses import dataclass

from acmg_classifier.models.enums import ConsequenceType, CriterionStrength

_S = CriterionStrength

# Truncating consequences gated by codon range.
_TRUNC = (ConsequenceType.STOP_GAINED, ConsequenceType.FRAMESHIFT)
_SPLICE = (ConsequenceType.SPLICE_DONOR, ConsequenceType.SPLICE_ACCEPTOR)

_LABEL = {
    _S.VERY_STRONG: "PVS1",
    _S.STRONG: "PVS1_Strong",
    _S.MODERATE: "PVS1_Moderate",
    _S.SUPPORTING: "PVS1_Supporting",
    _S.NOT_MET: "N/A",
}


_Band = tuple[int, int, CriterionStrength]


@dataclass(frozen=True)
class _GeneSpec:
    """One VCEP's PVS1 deviations, in a form the dispatcher can evaluate.

    Truncating (nonsense / frameshift) variants are handled by exactly one of:

    * ``trunc_bands`` — ordered ``(lo_codon, hi_codon, strength)`` tuples
      (inclusive). A variant whose ``protein_position`` falls in a band gets that
      strength; a codon matching no band → ``NOT_MET``. ``trunc_bands_fs``, when
      set, is used for frameshift variants instead (HNF1A scores nonsense and
      frameshift differently in the TAD/exon-10 region).
    * ``trunc_nmd`` — ``(nmd_predicted_strength, nmd_escape_strength)``. Used when
      the cutoff is the exon-based NMD boundary rather than a fixed codon (FBN1:
      NMD → Very Strong; last-exon / penultimate-55nt escape → Strong because the
      C-terminus is proven critical). When the escape element is ``None`` the
      escape strength follows the generic 10%-of-protein rule (Strong if the
      truncation removes >10% of the protein, else Moderate) — ACADVL, GAMT.

    ``start_lost`` / ``splice`` / ``deletion``: strength for that consequence, or
    ``None`` to defer to the generic decision tree.

    ``splice_exclude_donor_introns``: donor (``+1/+2``) splice sites of these
    introns do NOT get PVS1 (ACADVL intron 8 begins with GC, not GT, so its
    impact is not well understood and the VCEP withholds PVS1).

    ``trunc_exception_bands``: inclusive ``(lo_codon, hi_codon)`` ranges that are
    VCEP-declared PVS1 exceptions — a truncating variant landing in one is
    withheld (``NOT_MET``) because LoF there is not established as pathogenic
    (e.g. OTOF exon 46 / MYO15A exons 8, 26: recurrent or high-frequency LoF
    regions requiring manual scrutiny). Checked BEFORE ``trunc_bands`` /
    ``trunc_nmd``; a truncation OUTSIDE the exception bands defers to those (or to
    the generic tree when neither is set).
    """

    gene: str
    transcript: str
    aa_len: int
    start_lost: CriterionStrength | None
    splice: CriterionStrength | None
    deletion: CriterionStrength | None
    trunc_bands: tuple[_Band, ...] | None = None
    trunc_bands_fs: tuple[_Band, ...] | None = None
    trunc_nmd: tuple[CriterionStrength, CriterionStrength | None] | None = None
    splice_exclude_donor_introns: frozenset[int] = frozenset()
    trunc_exception_bands: tuple[tuple[int, int], ...] | None = None
    # Inclusive c. ranges where a nonsense / frameshift is N/A by where the
    # variant STARTS, whatever exon its PTC falls in: the exon holding it is
    # removed by a natural in-frame skipping isoform (ENIGMA Table 4: BRCA1
    # exons 8(9) / 9(10), c.548-c.670, "Δ(E8,9)[Δ(E9,10)] rescue expected").
    trunc_start_na: tuple[tuple[int, int], ...] | None = None
    # Truncation bands keyed on the PTC codon (new stop for frameshifts) instead
    # of the first altered codon (ENIGMA BRCA1/BRCA2 Table 4: "weight determined
    # by the exon where the termination codon occurs").
    trunc_ptc: bool = False
    # NMD-escape critical region (lo, hi): with ``trunc_nmd`` an escaping
    # truncation whose first altered codon is <= hi alters the region -> Strong
    # (ITGA2B transmembrane domain); otherwise the escape element / 10% rule.
    escape_critical: tuple[int, int] | None = None
    # Strength for stop-loss variants (GCK exon 10: stop-loss reported in MODY,
    # exon 10 critical), or None to defer (PM4 handles stop-loss).
    stop_lost: CriterionStrength | None = None
    # Strength for a frameshift that reads through the stop codon (new stop
    # beyond the original one or none in the transcript): MECP2, TCF4, CDKL5,
    # UBE3A -> PVS1; SLC9A6 -> PVS1_Moderate.
    readthrough_fs: CriterionStrength | None = None
    # Per-splice-site strengths for canonical +/-1,2 variants, keyed by
    # ("donor"|"acceptor", c. position of the exon boundary base): the donor of
    # c.N+1/+2 is ("donor", N), the acceptor of c.N-1/-2 is ("acceptor", N).
    # NOT_MET marks a VCEP N/A site. Sites not listed use ``splice``. (RUNX1
    # "Summary of splicing effects" table.)
    splice_sites: dict[tuple[str, int], CriterionStrength] | None = None
    # Truncation strengths by the c. position where the variant starts, per
    # variant type: "nonsense", "fs-1" (net length change = -1 mod 3, e.g. a 1-nt
    # deletion) and "fs+1" (net +1 mod 3, e.g. a 1-nt duplication). Each value is
    # ((first c., last c., strength), ...); the first matching band wins. Used
    # before the NMD / codon rules (CDH1 v3.1 PVS1 decision tree).
    trunc_c_bands: dict[str, tuple[tuple[int, int, CriterionStrength], ...]] | None = None
    # With ``trunc_ptc``: a frameshift whose PTC escapes NMD (band strength below
    # Very Strong) or reads through the stop is Strong when its abnormal sequence
    # alters >10% of the protein (IDUA: "consider the length of abnormal amino
    # acid sequence ... If >10% of the length of the normal sequence is altered,
    # PVS1 can be applied at strong").
    fs_escape_altered_10pct: bool = False
    # With ``trunc_ptc``: a frameshift without a stop in the transcript or with its
    # stop beyond the natural one is placed in ``trunc_bands`` by its first altered
    # codon (InSiGHT MMR genes).
    readthrough_first_codon: bool = False
    # Exon-skipping arm for canonical +/-1,2 splice variants whose skipped exon
    # has no row in vcep_pvs1_splice_exons.tsv: "10pct" applies the SVI tree's
    # role-unknown rule (in-frame skip / stop-codon exon / penultimate-exon
    # frameshift -> Strong if >10% of the protein, else Moderate); "strong" fixes
    # in-frame skips at PVS1_Strong (SCID VCEP: Strong when >=1 pathogenic variant
    # lies downstream in the skipped region). None keeps the flat ``splice``.
    splice_inframe: str | None = None
    # PTC within the first N codons (the first 100 bp) -> PVS1_Moderate because
    # translation can re-initiate downstream (LGMD VCEP: codons 1-34).
    trunc_reinit_moderate: int | None = None
    # (N, s_in, s_after): a frameshift whose new stop lies beyond codon N (or that
    # has no stop) is scored s_in when it alters codon N or earlier, s_after when
    # it starts after codon N (PALB2: frameshift impacting p.Tyr1183 -> Strong,
    # not impacting it -> Supporting).
    fs_tail_rule: tuple[int, CriterionStrength, CriterionStrength] | None = None
    # With ``trunc_nmd``: strength for a -1 frameshift (net length change -1 mod 3)
    # that escapes NMD. DDX41 has a single possible stop codon in the -1 frame of
    # its last exon, so every such frameshift reads into the poly(A) tail and
    # undergoes non-stop decay ("all -1 frameshift variants that escape NMD would
    # undergo NSD" -> PVS1).
    nsd_fs_minus1: CriterionStrength | None = None
    # With ``trunc_nmd``: the last PTC codon predicted to trigger NMD, overriding
    # the generic 50-nt rule (DDX41 tree: a PTC "in the last 50-55 bp (c.1678-
    # c.1682) of the penultimate exon" escapes NMD -> codons >= 560).
    nmd_last_codon: int | None = None
    # Canonical splice alleles the VCEP's splicing table marks N/A although their
    # site has a strength (DDX41 "PVS1_N/A for c.434+2T>C" / "c.1549+2T>C").
    splice_na_alleles: frozenset[str] = frozenset()
    # SCID VCEP gene trees (ADA, DCLRE1C): a role-unknown branch removing >10% of
    # the protein is PVS1_Strong only when >=1 pathogenic variant is present
    # downstream of the truncation (NMD-escape nonsense / frameshift, out-of-frame
    # skip of the stop-codon or penultimate exon) or within the deleted region
    # (in-frame exon skip), otherwise PVS1_Moderate. "Pathogenic variant" is read
    # from the VCEP's own P / LP classifications in the eRepo snapshot.
    downstream_p_rule: bool = False


_SPECS: dict[str, _GeneSpec] = {
    # CEP290 (LCA/eoRD VCEP, GN226 v1.0, NM_025114.4, 2479 aa): nonsense /
    # frameshift p.2-Leu2448 -> PVS1, p.Ser2449-Val2454 -> Strong, beyond
    # p.Val2454 -> Moderate; initiation codon (next in-frame Met at p.11, no
    # evidence of use) -> PVS1; canonical splice sites of exons 2-54 -> PVS1 (all
    # exons essential); single / multi-exon deletions -> PVS1.
    "CEP290": _GeneSpec(
        gene="CEP290", transcript="NM_025114.4", aa_len=2479,
        trunc_bands=((2, 2448, _S.VERY_STRONG), (2449, 2454, _S.STRONG),
                     (2455, 2479, _S.MODERATE)),
        start_lost=_S.VERY_STRONG, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
    ),
    # DNAH5 (Motile Ciliopathy VCEP, GN134 v1.0, NM_001369.3, 4624 aa): PTC in
    # codons 2-4557 (NMD) -> PVS1, 4558-4624 -> Moderate; initiation codon (next
    # in-frame ATG at codon 81) -> PVS1; canonical splice per skipped exon
    # (frameshift / missense-hotspot / AAA-domain exons -> PVS1, other in-frame
    # exons -> Moderate via vcep_pvs1_splice_exons.tsv), only when SpliceAI
    # predicts an impact (>= 0.2; criteria/pathogenic/pvs1.py).
    "DNAH5": _GeneSpec(
        gene="DNAH5", transcript="NM_001369.3", aa_len=4624,
        trunc_bands=((2, 4557, _S.VERY_STRONG), (4558, 4624, _S.MODERATE)),
        start_lost=_S.VERY_STRONG, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
    ),
    # DDX41 (Myeloid Malignancy VCEP, GN159 v1.0, NM_016222.4, 622 aa), PVS1 notes
    # 3 / decision tree: NMD -> PVS1; frameshifts escaping NMD that read into the
    # poly(A) tail undergo non-stop decay -> PVS1 (all -1 frameshifts; any
    # frameshift without a stop in the transcript). Other NMD-escaping truncations
    # follow the 10% rule. Initiation codon / canonical splice strengths are in the
    # VCEP's decision tree and splicing table (not transcribed): generic tree.
    "DDX41": _GeneSpec(
        gene="DDX41", transcript="NM_016222.4", aa_len=622,
        trunc_nmd=(_S.VERY_STRONG, _S.MODERATE), nmd_last_codon=559,
        readthrough_fs=_S.VERY_STRONG, nsd_fs_minus1=_S.VERY_STRONG,
        start_lost=_S.STRONG, splice=_S.MODERATE, deletion=_S.VERY_STRONG,
        # DDX41 Splicing Variants Table: ("donor", N) = c.N+1/+2, ("acceptor", N)
        # = c.N-1/-2. Sites not listed would use ``splice`` (all are listed).
        splice_sites={
            ("donor", 27): _S.STRONG, ("acceptor", 28): _S.MODERATE,
            ("donor", 138): _S.MODERATE, ("acceptor", 139): _S.MODERATE,
            ("donor", 298): _S.VERY_STRONG, ("acceptor", 299): _S.MODERATE,
            ("donor", 373): _S.MODERATE, ("acceptor", 374): _S.MODERATE,
            ("donor", 434): _S.MODERATE, ("acceptor", 435): _S.MODERATE,
            ("donor", 571): _S.MODERATE, ("acceptor", 572): _S.VERY_STRONG,
            ("donor", 644): _S.MODERATE, ("acceptor", 645): _S.VERY_STRONG,
            ("donor", 798): _S.MODERATE, ("acceptor", 799): _S.MODERATE,
            ("donor", 935): _S.MODERATE, ("acceptor", 936): _S.VERY_STRONG,
            ("donor", 1098): _S.MODERATE, ("acceptor", 1099): _S.MODERATE,
            ("donor", 1230): _S.MODERATE, ("acceptor", 1231): _S.MODERATE,
            ("donor", 1302): _S.MODERATE, ("acceptor", 1303): _S.VERY_STRONG,
            ("donor", 1399): _S.VERY_STRONG, ("acceptor", 1400): _S.MODERATE,
            ("donor", 1549): _S.MODERATE, ("acceptor", 1550): _S.MODERATE,
            ("donor", 1621): _S.MODERATE, ("acceptor", 1622): _S.MODERATE,
            ("donor", 1732): _S.MODERATE, ("acceptor", 1733): _S.MODERATE,
        },
        splice_na_alleles=frozenset({"c.434+2T>C", "c.1549+2T>C"}),
    ),
    # PAX6 (OASD VCEP, GN162 v1.0, NM_001368894.2, 436 aa), PVS1 flow-chart:
    # nonsense / frameshift with NMD (nonsense before c.1175) -> PVS1; no NMD ->
    # PVS1_Moderate (role unknown, < 10% removed); "late frameshift that results in
    # extension of protein length" -> PVS1_Strong (stop-loss extensions are scored
    # under PVS1 by the VCEP, at the same level); canonical splice by skipped exon
    # (out-of-frame 4/5/8/10-12 PVS1, in-frame 2/3/6/7/9 Strong, 13/14 Moderate:
    # vcep_pvs1_splice_exons.tsv); initiation codon -> PVS1_Moderate.
    "PAX6": _GeneSpec(
        gene="PAX6", transcript="NM_001368894.2", aa_len=436,
        trunc_nmd=(_S.VERY_STRONG, _S.MODERATE), readthrough_fs=_S.STRONG,
        stop_lost=_S.STRONG,
        start_lost=_S.MODERATE, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
    ),
    # DDC (DDC VCEP, GN163 v1.0, NM_001082971.2, 480 aa), PVS1 decision tree
    # (11.13.2024): PTC before c.1411 (p.A471; NMD) -> PVS1, after -> PVS1_Moderate;
    # canonical splice by skipped exon (rule table: exons 2 / 7-11 PVS1, in-frame
    # exons 3-6 / 12-14 Strong, non-coding exons 1 / 15 N/A:
    # vcep_pvs1_splice_exons.tsv); initiation codon -> PVS1_Moderate.
    "DDC": _GeneSpec(
        gene="DDC", transcript="NM_001082971.2", aa_len=480,
        trunc_nmd=(_S.VERY_STRONG, _S.MODERATE),
        start_lost=_S.MODERATE, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
    ),
    # NF1 (NF/SWN VCEP, GN109 v1.0, NM_000267.3 = isoform 1, 2818 aa). HUVar
    # evaluates on the MANE Select NM_001042492.3 (isoform 2, 2839 aa), which
    # adds exon 31 [legacy 23a] (c.4111_4173 / codons 1371-1391 of isoform 2):
    # isoform-1 c. > 4110 is +63, codon > 1370 is +21 and exon > 30 is +1 on
    # MANE. PVS1_Predicted: NMD (last NMD nucleotide c.8264 = MANE c.8327, the
    # exon-based 50-nt boundary) -> PVS1, nonsense / frameshift escaping NMD ->
    # PVS1_Moderate; initiation codon, deletions -> PVS1; canonical splice ->
    # PVS1 except the skips of isoform-1 exons 17 / 51 / 57 (MANE 17 / 52 / 58)
    # -> Moderate and of exon 23a (MANE exon 31, no NF1 patient with a
    # pathogenic variant there) -> N/A (vcep_pvs1_splice_exons.tsv). Every
    # in-frame exon other than 17 / 51 / 57 is on the VCEP list of critical
    # exons, so the flat PVS1 default is the VCEP call for all other skips.
    # PVS1 decision tree (PVS1_DecisionTree_NF1v10): "Exon is absent from
    # biologically-relevant transcript(s) (NM_000267.3)" -> N/A, so a nonsense /
    # frameshift in exon 23a (MANE codons 1371-1391) gets no PVS1.
    "NF1": _GeneSpec(
        gene="NF1", transcript="NM_001042492.3", aa_len=2839,
        trunc_nmd=(_S.VERY_STRONG, _S.MODERATE),
        trunc_exception_bands=((1371, 1391),),
        start_lost=_S.VERY_STRONG, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
    ),
    # BRCA1 / BRCA2 (ENIGMA VCEP, Specifications Table 4 V1.2). PVS1 for PTC
    # variants by the exon holding the termination codon: BRCA1 exons 8(9) and
    # 9(10) (c.548-670; PTC codons 184-224) are N/A (in-frame skipping of these
    # exons is functional); last exon 23(24): PTC < p.I1855 PVS1, PTC > p.L1854
    # N/A. BRCA2: last exon 27 PTC < p.T3310 PVS1, PTC > p.E3309 N/A; all other
    # exons PVS1. Initiation codon → PVS1 (Table 4 "E2 PVS1 START codon";
    # Appendix D Figures 3 / 5: no known alternative start, >=1 pathogenic variant
    # upstream of the closest in-frame start p.M18 (BRCA1) / p.M124 (BRCA2) →
    # "PVS1 (upgraded from Moderate)"). Splice / deletion follow the generic tree.
    "BRCA1": _GeneSpec(
        gene="BRCA1", transcript="NM_007294.4", aa_len=1863,
        trunc_bands=((1, 183, _S.VERY_STRONG), (184, 224, _S.NOT_MET),
                     (225, 1854, _S.VERY_STRONG), (1855, 1863, _S.NOT_MET)),
        trunc_ptc=True, start_lost=_S.VERY_STRONG, splice=None, deletion=None,
        trunc_start_na=((548, 670),),
    ),
    "BRCA2": _GeneSpec(
        gene="BRCA2", transcript="NM_000059.4", aa_len=3418,
        trunc_bands=((1, 3309, _S.VERY_STRONG), (3310, 3418, _S.NOT_MET)),
        trunc_ptc=True, start_lost=_S.VERY_STRONG, splice=None, deletion=None,
    ),
    # ITGA2B (Platelet Disorders VCEP): SVI tree with specified critical regions.
    # The transmembrane domain (c.2980-3057, p.994-1019) is critical: an NMD-
    # escaping truncation altering it -> PVS1_Strong; beyond it the 10% rule.
    "ITGA2B": _GeneSpec(
        gene="ITGA2B", transcript="NM_000419.5", aa_len=1039,
        trunc_nmd=(_S.VERY_STRONG, None), escape_critical=(994, 1019),
        start_lost=None, splice=None, deletion=None,
    ),
    # RPE65 (Leber congenital amaurosis VCEP, Walker 2023-adapted tree).
    # All 14 exons critical; Met1 loss → Strong (2nd Met at 93, no alt start
    # evidence); nonsense/frameshift p.Ser2–p.Gly528 → PVS1, p.Leu529–p.Ser533
    # (last residues) → PVS1_Strong.
    "RPE65": _GeneSpec(
        gene="RPE65", transcript="NM_000329.3", aa_len=533,
        trunc_bands=((2, 528, _S.VERY_STRONG), (529, 533, _S.STRONG)),
        start_lost=_S.STRONG, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
    ),
    # CYP1B1 (Glaucoma VCEP, Abou Tayoun-adapted tree). NMD before aa330; the
    # haem-binding domain (aa460-493) is vital, so truncations through aa493 are
    # null (PVS1); aa494-Ter do not remove the domain → PVS1_Moderate. Initiation
    # codon → PVS1_Moderate (no known alt start, pathogenic variants upstream).
    "CYP1B1": _GeneSpec(
        gene="CYP1B1", transcript="NM_000104.4", aa_len=543,
        trunc_bands=((1, 493, _S.VERY_STRONG), (494, 543, _S.MODERATE)),
        start_lost=_S.MODERATE, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
    ),
    # VHL VCEP. No PVS1 for truncations prior to codon 54 (downstream p19 start
    # at Met54 rescues). After Met54: NMD region / beta+alpha critical domains
    # (aa54-204) → PVS1; outside the 2nd beta domain (aa205-213) → PVS1_Moderate.
    # Any canonical exon skip or exon deletion → PVS1. Met1 start-loss → N/A
    # (p19 still produced). The 10% rule does not apply (small protein).
    "VHL": _GeneSpec(
        gene="VHL", transcript="NM_000551.4", aa_len=213,
        trunc_bands=((54, 204, _S.VERY_STRONG), (205, 213, _S.MODERATE)),
        start_lost=_S.NOT_MET, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
    ),
    # GCK (MDEP). PTCs throughout, including the last exon (exon 10) and the
    # last 55 nt of exon 9 that escape NMD, cause MODY → PVS1 (Very Strong).
    # Initiation codon → PVS1_Supporting (single VUS reviewed; next Met at 8).
    "GCK": _GeneSpec(
        gene="GCK", transcript="NM_000162.5", aa_len=465,
        trunc_bands=((1, 465, _S.VERY_STRONG),),
        start_lost=_S.SUPPORTING, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        # Exon 10 is critical (alpha13 helix p.444-456); the VCEP cites MODY
        # patients with stop-loss variants in exon 10 (exon 10 deletion -> PVS1).
        stop_lost=_S.VERY_STRONG,
    ),
    # RAG1 (SCID VCEP). Single-exon gene → NMD never predicted, so PVS1 only for
    # full-gene deletion or removing/altering a critical domain. The critical
    # region (NBD 394-460, DDBD 461-517, core 387-1011) extends to aa1011; any
    # truncation at/before 1011 removes part of it → PVS1. After 1011 only the
    # last <10% remains → N/A. No canonical splice (single exon).
    "RAG1": _GeneSpec(
        gene="RAG1", transcript="NM_000448.3", aa_len=1043,
        trunc_bands=((1, 1011, _S.VERY_STRONG), (1012, 1043, _S.NOT_MET)),
        start_lost=None, splice=None, deletion=_S.VERY_STRONG,
    ),
    # ATM (Hereditary breast cancer / ENIGMA). The C-terminal FATKIN
    # (FAT+kinase+FATC) domain is critical; a truncation anywhere up to the most
    # 3' pathogenic residue p.R3047 removes the kinase domain → PVS1. After R3047
    # (last <0.3%) no pathogenic truncations are known → N/A. Initiation codon →
    # PVS1 (PVS1 guide v1.6). Canonical +/-1,2 splice: the per-allele lists of the
    # guide (B: in-frame HEAT skips → Strong; C/F: small in-frame indels →
    # Supporting; 5'UTR / GC-creating / GC-donor sites → N/A) are in
    # resources/shared/vcep_pvs1_splice_sites.tsv; lists A/D/E and unlisted
    # sites → PVS1.
    "ATM": _GeneSpec(
        gene="ATM", transcript="NM_000051.4", aa_len=3056,
        trunc_bands=((1, 3047, _S.VERY_STRONG), (3048, 3056, _S.NOT_MET)),
        start_lost=_S.VERY_STRONG, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
    ),
    # GP9 (Platelet disorder VCEP). Single coding exon → not NMD-subject. The
    # transmembrane domain (aa148-169) is critical; a truncation at/before 169
    # removes it or >10% of protein → PVS1_Strong; at/after p.170 only <10%
    # remains with unknown role → PVS1_Moderate. Initiation codon → PVS1_Moderate
    # (pathogenic c.70T>C upstream of the Met32 alt start).
    "GP9": _GeneSpec(
        gene="GP9", transcript="NM_000174.5", aa_len=177,
        trunc_bands=((1, 169, _S.STRONG), (170, 177, _S.MODERATE)),
        start_lost=_S.MODERATE, splice=None, deletion=_S.VERY_STRONG,
    ),
    # IDUA (Lysosomal diseases VCEP, IDUA_PVS1_DecisionTree_05172024). By the PTC
    # codon: NMD predicted for PTCs 5' of c.1778 (codon <= 592) → PVS1; PTC at/after
    # c.1778 (last 50 nt of exon 13 + exon 14) escapes NMD, role unknown → Moderate
    # (<10% lost), but a frameshift whose abnormal sequence alters >10% of the
    # protein → Strong. Initiation codon → PVS1 (6 pathogenic variants upstream of
    # the next in-frame Met133). Canonical splice: frame-disrupting NMD exons
    # 1/3/6/8/10/12/13 and critical in-frame exons 2/5/7 → PVS1; exon 14 (last,
    # frameshift without NMD, unknown role, 6.8%) → Moderate; in-frame exons
    # 4/9/11 → per vcep_pvs1_splice_exons.tsv (Moderate / Strong / Moderate).
    "IDUA": _GeneSpec(
        gene="IDUA", transcript="NM_000203.5", aa_len=653,
        trunc_bands=((1, 592, _S.VERY_STRONG), (593, 653, _S.MODERATE)),
        trunc_ptc=True, fs_escape_altered_10pct=True,
        start_lost=_S.VERY_STRONG, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        splice_sites={("acceptor", 1829): _S.MODERATE},
    ),
    # ACVRL1 (Hereditary haemorrhagic telangiectasia VCEP). NMD predicted
    # ≤ codon 442 → PVS1; NMD escape but critical region ≤ codon 490 → PVS1_Strong;
    # > codon 490 (unknown role, <10%) → PVS1_Moderate. Initiation codon →
    # PVS1_Moderate (no known alt start, unknown role).
    "ACVRL1": _GeneSpec(
        gene="ACVRL1", transcript="NM_000020.3", aa_len=503,
        trunc_bands=((1, 442, _S.VERY_STRONG), (443, 490, _S.STRONG),
                     (491, 503, _S.MODERATE)),
        start_lost=_S.MODERATE, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
    ),
    # PAH (PAH VCEP, Tayoun / Walker). Nonsense/frameshift upstream of c.1285
    # (codon ≤428) → PVS1; downstream (codon ≥429) → PVS1_Strong. Initiation
    # codon → PVS1_Strong.
    "PAH": _GeneSpec(
        gene="PAH", transcript="NM_000277.3", aa_len=452,
        trunc_bands=((1, 428, _S.VERY_STRONG), (429, 452, _S.STRONG)),
        start_lost=_S.STRONG, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
    ),
    # HNF1A (MDEP). Nonsense/frameshift 5' of c.1768 (codon ≤589) → PVS1
    # regardless of where the PTC lands (TAD overlaps the last 55 nt of exon 9 +
    # exon 10). 3' of c.1768 the nonsense vs frameshift cutoffs differ: nonsense
    # ≤p.601 → Strong, >p.601 → Supporting; frameshift ≤p.618 → Strong, >p.618 →
    # Supporting (added residues from a frameshift disrupt the TAD more than a
    # short C-terminal nonsense truncation). Initiation codon → PVS1.
    "HNF1A": _GeneSpec(
        gene="HNF1A", transcript="NM_000545.8", aa_len=631,
        trunc_bands=((1, 589, _S.VERY_STRONG), (590, 601, _S.STRONG),
                     (602, 631, _S.SUPPORTING)),
        trunc_bands_fs=((1, 589, _S.VERY_STRONG), (590, 618, _S.STRONG),
                        (619, 631, _S.SUPPORTING)),
        start_lost=_S.VERY_STRONG, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
    ),
    # GJB2 (Hearing Loss VCEP). Connexin-26; established LoF. The ORF is in a
    # single coding exon (exon 2 = last exon) so NMD is never predicted — the
    # generic tree under-calls. Truncations removing >10% of the protein
    # (codon ≤204) → PVS1; the last <10% (role of C-terminus less established) →
    # PVS1_Moderate. Initiation codon: the Hearing Loss VCEP (GN005) follows
    # the SVI flowchart, whose initiation-codon arm tops out at PVS1_Moderate
    # (>=1 pathogenic variant, e.g. c.35delG, upstream of the closest in-frame
    # start p.Met34).
    "GJB2": _GeneSpec(
        gene="GJB2", transcript="NM_004004.6", aa_len=226,
        trunc_bands=((1, 204, _S.VERY_STRONG), (205, 226, _S.MODERATE)),
        start_lost=_S.MODERATE, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
    ),
    # FOXG1 (Rett/Angelman VCEP). Intronless (single-exon) gene. Null variants up
    # to p.S468 → PVS1; truncating p.G469–p.Q480 → PVS1_Strong; distal of p.Q480
    # → PVS1_Moderate. Initiation codon → PVS1_Supporting. Full gene deletion →
    # PVS1. No canonical splice (single exon).
    "FOXG1": _GeneSpec(
        gene="FOXG1", transcript="NM_005249.5", aa_len=489,
        trunc_bands=((1, 468, _S.VERY_STRONG), (469, 480, _S.STRONG),
                     (481, 489, _S.MODERATE)),
        start_lost=_S.SUPPORTING, splice=None, deletion=_S.VERY_STRONG,
    ),
    # DICER1 VCEP. NMD cutoff at p.Pro1850: PTC ≤1850 → PVS1; truncation 3' of it
    # → PVS1_Moderate. Initiation-codon (p.M1?) → no criterion (M1 not conserved,
    # three in-frame alt starts at Met11/17/24, unaffected cases). Canonical
    # splice → PVS1 (in-frame exon-skip exceptions to Strong/Moderate are not
    # modelled at this layer).
    "DICER1": _GeneSpec(
        gene="DICER1", transcript="NM_177438.3", aa_len=1922,
        trunc_bands=((1, 1850, _S.VERY_STRONG), (1851, 1922, _S.MODERATE)),
        start_lost=_S.NOT_MET, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
    ),
    # PALB2 (HBOP VCEP). The WD40 beta-propeller (C-terminal, through the very
    # last residues — Y1183/H1184/Y1185/S1186 form the "molecular Velcro" that
    # seals the toroid) and the coiled-coil are indispensable, so even NMD-escape
    # truncations that adversely affect WD40 are PVS1 (not the Strong baseline).
    # The boundary is set by the position of the (new) stop codon, not the first
    # residue a frameshift alters: a PTC upstream of His1184 (p.Tyr1183* is the
    # most C-terminal pathogenic truncation) → PVS1; a PTC after Tyr1183,
    # including frameshifts that read through the native stop into a C-terminal
    # extension (VCEP pilot c.3543del p.Phe1181LeufsTer10, new stop at codon
    # 1190): PVS1 guide v1.3 — a frameshift impacting p.Tyr1183 that codes an
    # alternative/extended C-terminus → PVS1_Strong, one NOT impacting Tyr1183
    # (starting at codon 1184 or later) → PVS1_Supporting; nonsense p.His1184X /
    # p.Tyr1185X / p.Ser1186X (role unknown) → PVS1_Moderate. Initiation codon →
    # PVS1 (closest in-frame Met296; critical CC domain lost). Canonical splice:
    # per-allele table (c.49-1/-2 Moderate, c.211+1/+2 Supporting, list D exon 4/5
    # sites Strong, c.108+2T>C / c.3350+2C>T N/A) in vcep_pvs1_splice_sites.tsv;
    # lists A/B/C and unlisted sites → PVS1.
    "PALB2": _GeneSpec(
        gene="PALB2", transcript="NM_024675.4", aa_len=1186,
        trunc_bands=((1, 1183, _S.VERY_STRONG), (1184, 1187, _S.MODERATE)),
        trunc_ptc=True, fs_tail_rule=(1183, _S.STRONG, _S.SUPPORTING),
        start_lost=_S.VERY_STRONG, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
    ),
    # FBN1 (Marfan VCEP). NMD-based: nonsense/frameshift predicted to undergo NMD
    # → PVS1; predicted to escape NMD (last exon / last 55 nt of penultimate exon)
    # → PVS1_Strong (the C-terminal region is proven critical, so escape variants
    # are not withheld). Initiation codon → PVS1_Moderate. Frame-dependent splice
    # is left to the generic tree (many in-frame cbEGF exons).
    "FBN1": _GeneSpec(
        gene="FBN1", transcript="NM_000138.5", aa_len=2871,
        trunc_nmd=(_S.VERY_STRONG, _S.STRONG),
        start_lost=_S.MODERATE, splice=None, deletion=_S.VERY_STRONG,
    ),
    # GP1BA (Platelet disorder VCEP). Single coding exon → not NMD-subject (cf.
    # GP9). Transmembrane domain aa532-553 critical; a truncation at/before p.587
    # removes the TM domain or >10% of protein → PVS1_Strong; at/after p.588 only
    # <10% with unknown role remains → PVS1_Moderate. Initiation codon →
    # PVS1_Moderate (closest alt start Met68).
    "GP1BA": _GeneSpec(
        gene="GP1BA", transcript="NM_000173.7", aa_len=652,
        trunc_bands=((1, 587, _S.STRONG), (588, 652, _S.MODERATE)),
        start_lost=_S.MODERATE, splice=None, deletion=_S.VERY_STRONG,
    ),
    # CDH1 (HDGC VCEP, v3). Nonsense/frameshift predicted to undergo NMD → PVS1;
    # NMD escape (last exon 16 / last 50 nt of exon 15) → PVS1_Strong (the
    # cytoplasmic C-terminal region is critical). Canonical ±1,2 splice DEFAULT is
    # PVS1_Strong (per the v3 caveat), with the site-specific recommendations of
    # the splicing table (Luo et al. J Med Genet 2023, Table S5): the exon 3 donor
    # (c.387+1/+2, in-frame transcripts by RNA), the exon 11 acceptor (c.1566-1/-2,
    # predicted in-frame insertion with a potential rescue transcript) and the
    # exon 12 acceptor (c.1712-1/-2, in-frame c.1712_1720del9) → PVS1_Moderate.
    # Initiation codon → PVS1 (versions 2/3, Table S4: "PVS1 was applied for
    # initiation codon variations").
    # Nonsense / frameshift follow the c. ranges of the v3.1 PVS1 decision tree:
    # NMD -> PVS1 (nonsense c.4-2388, frameshift -1 c.4-2375, +1 c.4-2352); no NMD
    # but upstream of the last pathogenic truncation c.2506G>T -> PVS1_Strong
    # (c.2389-2508 / c.2376-2443 / c.2353-2499); <10% of the protein removed ->
    # PVS1_Moderate (c.2509-2646 / c.2444-2646 / c.2499-2646; c.2499 +1 frameshifts
    # are listed in both, the stronger band is used).
    "CDH1": _GeneSpec(
        gene="CDH1", transcript="NM_004360.5", aa_len=882,
        trunc_nmd=(_S.VERY_STRONG, _S.STRONG),
        trunc_c_bands={
            "nonsense": ((4, 2388, _S.VERY_STRONG), (2389, 2508, _S.STRONG),
                         (2509, 2646, _S.MODERATE)),
            "fs-1": ((4, 2375, _S.VERY_STRONG), (2376, 2443, _S.STRONG),
                     (2444, 2646, _S.MODERATE)),
            "fs+1": ((4, 2352, _S.VERY_STRONG), (2353, 2499, _S.STRONG),
                     (2500, 2646, _S.MODERATE)),
        },
        start_lost=_S.VERY_STRONG, splice=_S.STRONG, deletion=_S.VERY_STRONG,
        splice_sites={("donor", 387): _S.MODERATE, ("acceptor", 1566): _S.MODERATE,
                      ("acceptor", 1712): _S.MODERATE},
    ),
    # AIPL1 (LCA VCEP, Walker 2023-adapted). All 6 exons critical. Nonsense and
    # frameshift score differently in the C-terminus (frameshift adds residues
    # via long downstream ORFs): nonsense p.Thr2–p.Ser328 → PVS1, p.Glu329–p.Ser346
    # → Strong, p.Ser347–p.His384 → Moderate; frameshift p.Thr2–p.Glu337 → PVS1,
    # p.Pro338–p.His384 → Strong. Initiation codon → PVS1 (2nd Met at 40, region
    # functionally important). Canonical ±1,2 splice and exon deletions → PVS1.
    "AIPL1": _GeneSpec(
        gene="AIPL1", transcript="NM_014336.5", aa_len=384,
        trunc_bands=((2, 328, _S.VERY_STRONG), (329, 346, _S.STRONG),
                     (347, 384, _S.MODERATE)),
        trunc_bands_fs=((2, 337, _S.VERY_STRONG), (338, 384, _S.STRONG)),
        start_lost=_S.VERY_STRONG, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
    ),
    # ACADVL (VLCAD VCEP). NMD-based: nonsense/frameshift NMD → PVS1; escape
    # (last exon 20 / last 50 nt of exon 19) → Strong if >10% of protein removed
    # else Moderate. Initiation codon → PVS1_Strong (leader sequence aa1-40 is
    # important; next Met at 6). Canonical ±1,2 splice → PVS1, EXCEPT the donor
    # of intron 8 (a GC donor, impact unclear → no PVS1).
    "ACADVL": _GeneSpec(
        gene="ACADVL", transcript="NM_000018.4", aa_len=655,
        trunc_nmd=(_S.VERY_STRONG, None),
        start_lost=_S.STRONG, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        splice_exclude_donor_introns=frozenset({8}),
    ),
    # TP53 VCEP (PVS1 flowchart, Figure 1, NM_000546.6). Nonsense / frameshift by
    # the PTC codon: upstream of p.Lys351 (NMD) → PVS1; p.Lys351-p.Ala355 → Strong;
    # p.Gly356-p.Asp393 → Moderate; frameshift PTC beyond the natural stop
    # (read-through) → Moderate. Initiation codon → PVS1. GT-AG ±1,2 sites → PVS1
    # except: E1 donor (c.-29+1/2, Δ1q81) and E2 acceptor (c.-28-1/2, Δ2p7) do not
    # affect the reading frame → N/A; E8 acceptor (c.783-1/2, very short in-frame)
    # → N/A; E10 donor (c.1100+1/2) and E11 acceptor (c.1101-1/2) shorten/extend
    # the C-terminus → Moderate. (Exon-level deletions/duplications of the
    # flowchart are structural variants, not evaluated.)
    "TP53": _GeneSpec(
        gene="TP53", transcript="NM_000546.6", aa_len=393,
        trunc_bands=((1, 350, _S.VERY_STRONG), (351, 355, _S.STRONG),
                     (356, 393, _S.MODERATE)),
        trunc_ptc=True, readthrough_fs=_S.MODERATE,
        start_lost=_S.VERY_STRONG, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        splice_sites={
            ("donor", -29): _S.NOT_MET, ("acceptor", -28): _S.NOT_MET,
            # PVS1 Splicing Worksheet: exon 2 donor (c.74+1/+2) -> PVS1_Strong
            # (start-codon exon; in-frame use of downstream Met40/Met44).
            ("donor", 74): _S.STRONG,
            # The worksheet notes the exon 8 acceptor was later upgraded to PVS1
            # on clinical data; the PVS1 flowchart (followed here) keeps N/A.
            ("acceptor", 783): _S.NOT_MET,
            ("donor", 1100): _S.MODERATE, ("acceptor", 1101): _S.MODERATE,
        },
    ),
    # GAA (Pompe VCEP). Any nonsense/frameshift/splice PTC before codon 916 →
    # PVS1; PTC 3' of codon 916 (NMD escape) → PVS1_Moderate. Initiation codon →
    # PVS1_Strong. Canonical ±1,2 splice → PVS1 (in-frame exon-skip exceptions
    # to Strong/Moderate not modelled). Full gene deletion → PVS1.
    "GAA": _GeneSpec(
        gene="GAA", transcript="NM_000152.5", aa_len=952,
        trunc_bands=((1, 915, _S.VERY_STRONG), (916, 952, _S.MODERATE)),
        start_lost=_S.STRONG, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
    ),
    # GAMT (Cerebral creatine deficiency VCEP). NMD-based: nonsense/frameshift NMD
    # → PVS1; escape (last exon 6 / last 50 nt of exon 5, c.520) → Strong if >10%
    # removed else Moderate. Initiation codon → PVS1_Moderate (next Met at 42).
    # Canonical ±1,2 splice → PVS1; full gene deletion → PVS1.
    "GAMT": _GeneSpec(
        gene="GAMT", transcript="NM_000156.6", aa_len=236,
        trunc_nmd=(_S.VERY_STRONG, None),
        start_lost=_S.MODERATE, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
    ),
    # HNF4A (MDEP). PTCs in exon 10 + last 55 nt of exon 9 (c.1162-1216) escape
    # NMD, but the collective evidence supports PVS1 for any nonsense/frameshift
    # at codon 419 (c.1257) and 5'; at p.Gly420 (c.1258) and 3' → PVS1_Supporting.
    # Initiation codon → PVS1_Strong (P/LP variants upstream of the next Met71).
    # Canonical ±1,2 splice → PVS1 (in-frame exon-skip Strong exceptions for
    # exons 5/7/8/9/10 not modelled). Full gene deletion → PVS1.
    # MANE Select is NM_175914.5 (452 aa); the MDEP c./p. numbering (c.1217 starts
    # exon 10, last 55 nt of exon 9 = c.1162-1216, p.S419 = c.1255-1257) matches
    # this transcript exactly — verified against the generated exon table.
    "HNF4A": _GeneSpec(
        gene="HNF4A", transcript="NM_175914.5", aa_len=452,
        trunc_bands=((1, 419, _S.VERY_STRONG), (420, 452, _S.SUPPORTING)),
        start_lost=_S.STRONG, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
    ),
    # RUNX1 (Myeloid Malignancy VCEP v3.1, isoform c NM_001754.4). "RUNX1 PVS1
    # decision tree for SNVs" (nonsense / frameshift, by the c. position where
    # the variant starts):
    #   * c.1-c.97 (exons absent from RUNX1 isoforms a and b) -> N/A (the PM5
    #     note: "nonsense/frameshift variants before c.98 only affect one of the
    #     RUNX1 functional transcripts"); a frameshift starting in the 5'UTR and
    #     running into the CDS is counted from c.1;
    #   * predicted NMD: nonsense c.98-c.916, frameshift (-1) c.98-c.758,
    #     frameshift (+1) c.98-c.779 -> PVS1;
    #   * not predicted NMD, truncated region critical: nonsense c.917-c.1440,
    #     frameshift (-1) c.759-c.1440, frameshift (+1) c.780-c.1440 ->
    #     PVS1_Strong.
    # The NMD rule (trunc_nmd) remains the fallback for truncations the tree
    # does not place (e.g. in-frame indels creating a stop).
    # Canonical splice strengths follow the "Summary of splicing effects" table:
    # c.58 / c.59 / c.97 donor-acceptor (only isoform c affected) -> N/A; c.98
    # acceptor -> PVS1 (exon 4 skipping frameshifts isoform c and truncates
    # isoforms a / b; the eRepo applies PVS1 to c.98-2A>G); c.351 / c.352 /
    # c.508 -> PVS1; c.509 / c.613 / c.614 / c.805 / c.806 / c.967 (in-frame
    # skipping of exons 6-8 in the RHD / TAD) and c.968 (cryptic site, last
    # exon = 33% of the protein) -> PVS1_Strong. The intron 1 acceptor (c.-59,
    # skipping the start-codon exon of isoform c only) is not in the table; it
    # is N/A by the same isoform-c-only rule (the eRepo gives c.-59-1G>A no
    # PVS1). Full gene deletion -> PVS1 (exon 1-3 isoform-c-only deletions are
    # PVS1_Moderate but need exon-level CNV detail not modelled here).
    "RUNX1": _GeneSpec(
        gene="RUNX1", transcript="NM_001754.5", aa_len=480,
        trunc_nmd=(_S.VERY_STRONG, _S.STRONG),
        trunc_c_bands={
            "nonsense": ((1, 97, _S.NOT_MET), (98, 916, _S.VERY_STRONG),
                         (917, 1440, _S.STRONG)),
            "fs-1": ((1, 97, _S.NOT_MET), (98, 758, _S.VERY_STRONG),
                     (759, 1440, _S.STRONG)),
            "fs+1": ((1, 97, _S.NOT_MET), (98, 779, _S.VERY_STRONG),
                     (780, 1440, _S.STRONG)),
        },
        start_lost=None, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        splice_sites={
            ("acceptor", -59): _S.NOT_MET,
            ("donor", 58): _S.NOT_MET, ("acceptor", 59): _S.NOT_MET,
            ("donor", 97): _S.NOT_MET, ("acceptor", 98): _S.VERY_STRONG,
            ("donor", 351): _S.VERY_STRONG, ("acceptor", 352): _S.VERY_STRONG,
            ("donor", 508): _S.VERY_STRONG,
            ("acceptor", 509): _S.STRONG, ("donor", 613): _S.STRONG,
            ("acceptor", 614): _S.STRONG, ("donor", 805): _S.STRONG,
            ("acceptor", 806): _S.STRONG, ("donor", 967): _S.STRONG,
            ("acceptor", 968): _S.STRONG,
        },
    ),
    # CDKL5 (Rett/Angelman VCEP, major brain isoform NM_001323289.2). Null
    # variants up to p.R948 → PVS1; any truncating variant distal of p.R948 →
    # PVS1_Moderate. Initiation codon → PVS1_Supporting. Canonical ±1,2 splice →
    # PVS1 (exon-18-flanking Strong / exon-17-flanking Moderate exceptions not
    # modelled). Full gene deletion → PVS1.
    "CDKL5": _GeneSpec(
        gene="CDKL5", transcript="NM_001323289.2", aa_len=960,
        trunc_bands=((1, 948, _S.VERY_STRONG), (949, 960, _S.MODERATE)),
        start_lost=_S.SUPPORTING, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        readthrough_fs=_S.VERY_STRONG,
    ),
    # RPGR (X-linked IRD VCEP, RPGR PVS1 Decision Tree 7/30/2024). MANE Select is
    # the retinal ORF15 isoform NM_001034853.2 (1152 aa). Nonsense/frameshift:
    # codons 2-619 → PVS1 (NMD); codons 620-1132 (c.1705-3398) disrupt ORF15
    # glutamylation, a critical function → PVS1; c.3399-3458 (codons 1133-1152),
    # role unknown, <10% removed → PVS1_Moderate. Canonical ±1,2 splice → PVS1 for
    # every exon of NM_001034853.2 (RPGR PVS1 (RNA) rule table). Initiation codon:
    # Moderate with a pathogenic variant upstream of the closest in-frame start
    # (c.21, codon 7), else Supporting — kept at Moderate (pathogenic variants in
    # codons 2-6 not checked here).
    "RPGR": _GeneSpec(
        gene="RPGR", transcript="NM_001034853.2", aa_len=1152,
        trunc_bands=((1, 1132, _S.VERY_STRONG), (1133, 1152, _S.MODERATE)),
        start_lost=_S.MODERATE, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
    ),
    # IL2RG (SCID VCEP, X-linked). The transmembrane domain begins at aa255 and
    # the distal cytoplasmic domain is critical, so an NMD-escape truncation that
    # reaches them is PVS1 (not the Strong baseline). Because the NMD-escape zone
    # (last exon 8 / last 50 nt of exon 7, codon ≥292) lies entirely within /
    # distal to the TM domain, every nonsense/frameshift truncation → PVS1.
    "IL2RG": _GeneSpec(
        gene="IL2RG", transcript="NM_000206.3", aa_len=369,
        trunc_bands=((1, 369, _S.VERY_STRONG),),
        start_lost=None, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        splice_inframe="strong",
    ),
    # MECP2 (Rett/Angelman VCEP). MANE Select is the brain-predominant MeCP2_e1
    # isoform NM_001110792.2 (498 aa); the VCEP rule is written in MeCP2_e2
    # (NM_004992) numbering (null up to p.E472, distal → Moderate). The shared
    # C-terminus is identical with a +12-residue offset (e1 = e2 + 12), so e2
    # p.E472 maps to e1 p.484. Initiation codon → N/A (MeCP2_e1 / e2 use
    # different start codons). Canonical ±1,2 splice → PVS1; full gene deletion
    # → PVS1.
    "MECP2": _GeneSpec(
        gene="MECP2", transcript="NM_001110792.2", aa_len=498,
        trunc_bands=((1, 484, _S.VERY_STRONG), (485, 498, _S.MODERATE)),
        start_lost=_S.NOT_MET, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        readthrough_fs=_S.VERY_STRONG,
    ),
    # F9 (Coagulation factor / Hemophilia B VCEP, X-linked). NMD-escape
    # truncations remain critical (many severe hemophilia B cases in the EAHAD
    # database across the escape region), so every nonsense/frameshift → PVS1.
    # Initiation codon → PVS1_Supporting (in-frame ATGs at codons 6/8, no
    # pathogenic variants upstream). Canonical ±1,2 splice → PVS1; full gene
    # deletion → PVS1.
    "F9": _GeneSpec(
        gene="F9", transcript="NM_000133.4", aa_len=461,
        trunc_bands=((1, 461, _S.VERY_STRONG),),
        start_lost=_S.SUPPORTING, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
    ),
    # ABCD1 (X-linked adrenoleukodystrophy VCEP). NMD-based with the generic 10%
    # escape rule: nonsense/frameshift NMD (nonsense ≤c.1941 ≈ codon 647) → PVS1;
    # NMD escape → Strong if >10% removed else Moderate. Initiation codon →
    # PVS1_Moderate (≥1 pathogenic variant upstream of the closest in-frame
    # start). Canonical ±1,2 splice → PVS1; full gene deletion → PVS1.
    "ABCD1": _GeneSpec(
        gene="ABCD1", transcript="NM_000033.4", aa_len=745,
        trunc_nmd=(_S.VERY_STRONG, None),
        start_lost=_S.MODERATE, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
    ),

    # ===================================================================
    # Batch from ClinGen cspec re-examination (genes with explicit codon /
    # domain / NMD-escape PVS1 rules not previously covered).
    # ===================================================================

    # ADA, DCLRE1C, JAK3 (SCID VCEP): standard SVI tree with the NMD-escape >10%
    # rule (Strong if >10% removed — VCEP also requires a downstream pathogenic
    # variant, approximated here — else Moderate).
    # SCID VCEP genes (ADA / DCLRE1C / JAK3 / IL7R / IL2RG): in-frame exon
    # skipping (role of region unknown) → PVS1_Strong when >=1 pathogenic
    # variant lies downstream (splice_inframe="strong"); FOXN1 → 10% rule.
    # ADA-PVS1 / DCLRE1C-PVS1 decision trees (SCID VCEP): NMD unless the PTC lies
    # in the last exon or the last 50 nt of the penultimate exon (ADA c.1028 /
    # codon 343 in exon 11; DCLRE1C c.1106 / codon 369 in exon 13). Role-unknown
    # branches (NMD escape, frameshifting skip without NMD, in-frame skip):
    # >10% removed -> Strong with >=1 pathogenic variant downstream / within the
    # deleted region, else Moderate; <10% -> Moderate (downstream_p_rule).
    # DCLRE1C initiation codon: closest in-frame start p.Met8, no pathogenic
    # variant upstream of it -> PVS1_Supporting.
    "ADA": _GeneSpec(
        gene="ADA", transcript="NM_000022.4", aa_len=363,
        trunc_nmd=(_S.VERY_STRONG, None), nmd_last_codon=342,
        start_lost=None, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        splice_inframe="10pct", downstream_p_rule=True,
    ),
    "DCLRE1C": _GeneSpec(
        gene="DCLRE1C", transcript="NM_001033855.3", aa_len=692,
        trunc_nmd=(_S.VERY_STRONG, None), nmd_last_codon=368,
        start_lost=_S.SUPPORTING, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        splice_inframe="10pct", downstream_p_rule=True,
    ),
    "JAK3": _GeneSpec(
        gene="JAK3", transcript="NM_000215.4", aa_len=1124,
        trunc_nmd=(_S.VERY_STRONG, None),
        start_lost=None, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        splice_inframe="strong",
    ),
    # IL7R (SCID VCEP): like IL2RG, the transmembrane domain (begins aa240) and
    # distal cytoplasmic region are critical, and the NMD-escape zone (last exon 8
    # / last 50 nt of exon 7, codon ≥276) lies entirely within/distal to the TM
    # domain, so every NMD-escape truncation → Strong.
    "IL7R": _GeneSpec(
        gene="IL7R", transcript="NM_002185.5", aa_len=459,
        trunc_nmd=(_S.VERY_STRONG, _S.STRONG),
        start_lost=None, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        splice_inframe="strong",
    ),
    # FOXN1 (SCID VCEP): NMD (≤ codon 526, c.1577) → PVS1; NMD escape removing the
    # transactivation domain (aa511-563) or >10% of protein → Strong; distal of
    # that (≤10%) → Moderate. (The forkhead domain aa270-367 lies in the
    # NMD-predicted region, so it is already PVS1.)
    "FOXN1": _GeneSpec(
        gene="FOXN1", transcript="NM_001369369.1", aa_len=648,
        trunc_bands=((1, 526, _S.VERY_STRONG), (527, 584, _S.STRONG),
                     (585, 648, _S.MODERATE)),
        start_lost=None, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        splice_inframe="10pct",
    ),
    # RAG2 (SCID VCEP): single-exon gene → NMD never predicted. PVS1 only for full
    # gene deletion or removing/altering the critical core (aa1-383) + PHD
    # (aa414-487) domains; a truncation at/before aa487 removes part of them →
    # PVS1; distal (the last <10%) → N/A. No canonical splice (single exon).
    "RAG2": _GeneSpec(
        gene="RAG2", transcript="NM_000536.4", aa_len=527,
        trunc_bands=((1, 487, _S.VERY_STRONG), (488, 527, _S.NOT_MET)),
        start_lost=None, splice=None, deletion=_S.VERY_STRONG,
    ),
    # CTLA4 (CHAI VCEP): truncations in exon 3 — NMD ≤ codon 172 → PVS1; escape
    # codon 173-201 → Strong; codon 202-223 (<10% C-terminus) → Moderate.
    # Initiation codon → Supporting (closest in-frame start at codon 38).
    "CTLA4": _GeneSpec(
        gene="CTLA4", transcript="NM_005214.5", aa_len=223,
        trunc_bands=((1, 172, _S.VERY_STRONG), (173, 201, _S.STRONG),
                     (202, 223, _S.MODERATE)),
        start_lost=_S.SUPPORTING, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
    ),
    # KCNQ1 (LQTS VCEP, PVS1_DecisionTreeFormat_KCNQ1_v2025): truncations codons
    # 1-581 → PVS1 (NMD); 582-620 → PVS1_Moderate (NMD escape but removes the
    # subunit-assembly domain SAD 589-620); 621-676 → PVS1_Supporting (SAD
    # retained). Canonical ±1,2 splice by the exon skipped (NM_000218.3; frame and
    # NMD of each skip computed from the MANE CDS): exons 1-5 and 10 → frameshift
    # with NMD → PVS1 (default); in-frame exons 6-9 (S5/pore/S6/helix A, codons
    # 261-417, each <10% of the protein) → "critical to protein function" →
    # PVS1_Strong; exons 11-15 → frameshift without NMD (new stop in the last exon)
    # and exon 16 (last) → alter the codon 582-620 region → PVS1_Moderate.
    # Initiation codon: generic tree (no alternative start; P variant upstream of
    # the next in-frame Met → Moderate, else Supporting).
    "KCNQ1": _GeneSpec(
        gene="KCNQ1", transcript="NM_000218.3", aa_len=676,
        trunc_bands=((1, 581, _S.VERY_STRONG), (582, 620, _S.MODERATE),
                     (621, 676, _S.SUPPORTING)),
        start_lost=None, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        splice_sites={
            # skipped exon n: acceptor at its first base, donor at its last base
            ("acceptor", 781): _S.STRONG, ("donor", 921): _S.STRONG,        # exon 6
            ("acceptor", 922): _S.STRONG, ("donor", 1032): _S.STRONG,       # exon 7
            ("acceptor", 1033): _S.STRONG, ("donor", 1128): _S.STRONG,      # exon 8
            ("acceptor", 1129): _S.STRONG, ("donor", 1251): _S.STRONG,      # exon 9
            ("acceptor", 1394): _S.MODERATE, ("donor", 1514): _S.MODERATE,  # exon 11
            ("acceptor", 1515): _S.MODERATE, ("donor", 1590): _S.MODERATE,  # exon 12
            ("acceptor", 1591): _S.MODERATE, ("donor", 1685): _S.MODERATE,  # exon 13
            ("acceptor", 1686): _S.MODERATE, ("donor", 1732): _S.MODERATE,  # exon 14
            ("acceptor", 1733): _S.MODERATE, ("donor", 1794): _S.MODERATE,  # exon 15
            ("acceptor", 1795): _S.MODERATE,                                # exon 16
        },
    ),
    # Lynch-syndrome MMR genes (InSiGHT VCEP v2.0.0, PVS1_DecisionTree_MMR).
    # Nonsense/frameshift by the PTC codon: <= the critical-region cutoff (MLH1
    # 753, MSH2 891, MSH6 1341, PMS2 798) → PVS1; beyond it (MLH1 754-756, MSH2
    # 892-934, MSH6 1342-1360, PMS2 799-862) → PVS1_Moderate; a frameshift reading
    # through the stop is placed by its first altered codon. Canonical ±1,2 splice
    # by the skipped exon (frame / NMD of each skip computed from the MANE CDS):
    # frameshift + NMD → PVS1; in-frame → PVS1_Strong; frameshift without NMD →
    # PVS1_Moderate. Initiation codon: MLH1 → PVS1; MSH6 / PMS2 → PVS1_Strong;
    # MSH2 → N/A (further in-frame ATGs in exon 1). Exon deletions → PVS1.
    "MLH1": _GeneSpec(
        gene="MLH1", transcript="NM_000249.4", aa_len=756,
        trunc_bands=((1, 753, _S.VERY_STRONG), (754, 756, _S.MODERATE)),
        trunc_ptc=True, readthrough_first_codon=True,
        start_lost=_S.VERY_STRONG, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        splice_sites={
            ("acceptor", 208): _S.STRONG, ("donor", 306): _S.STRONG,  # exon 3
            ("acceptor", 1732): _S.STRONG, ("donor", 1896): _S.STRONG,  # exon 16
            ("acceptor", 1897): _S.STRONG, ("donor", 1989): _S.STRONG,  # exon 17
            ("acceptor", 1990): _S.STRONG, ("donor", 2103): _S.STRONG,  # exon 18
            ("acceptor", 2104): _S.STRONG,  # exon 19
        },
    ),
    "MSH2": _GeneSpec(
        gene="MSH2", transcript="NM_000251.3", aa_len=934,
        trunc_bands=((1, 891, _S.VERY_STRONG), (892, 934, _S.MODERATE)),
        trunc_ptc=True, readthrough_first_codon=True,
        start_lost=_S.NOT_MET, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        splice_sites={
            ("acceptor", 367): _S.STRONG, ("donor", 645): _S.STRONG,  # exon 3
            ("acceptor", 646): _S.STRONG, ("donor", 792): _S.STRONG,  # exon 4
            ("acceptor", 793): _S.STRONG, ("donor", 942): _S.STRONG,  # exon 5
            ("acceptor", 1760): _S.STRONG, ("donor", 2005): _S.STRONG,  # exon 12
            ("acceptor", 2459): _S.MODERATE, ("donor", 2634): _S.MODERATE,  # exon 15
            ("acceptor", 2635): _S.STRONG,  # exon 16
        },
    ),
    "MSH6": _GeneSpec(
        gene="MSH6", transcript="NM_000179.3", aa_len=1360,
        trunc_bands=((1, 1341, _S.VERY_STRONG), (1342, 1360, _S.MODERATE)),
        trunc_ptc=True, readthrough_first_codon=True,
        start_lost=_S.STRONG, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        splice_sites={
            ("acceptor", 3557): _S.STRONG, ("donor", 3646): _S.STRONG,  # exon 7
            ("acceptor", 3802): _S.MODERATE, ("donor", 4001): _S.MODERATE,  # exon 9
            ("acceptor", 4002): _S.MODERATE,  # exon 10
        },
    ),
    "PMS2": _GeneSpec(
        gene="PMS2", transcript="NM_000535.7", aa_len=862,
        trunc_bands=((1, 798, _S.VERY_STRONG), (799, 862, _S.MODERATE)),
        trunc_ptc=True, readthrough_first_codon=True,
        start_lost=_S.STRONG, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        splice_sites={
            ("acceptor", 164): _S.STRONG, ("donor", 250): _S.STRONG,  # exon 3
            ("acceptor", 538): _S.STRONG, ("donor", 705): _S.STRONG,  # exon 6
            ("acceptor", 989): _S.STRONG, ("donor", 1144): _S.STRONG,  # exon 10
            ("acceptor", 2007): _S.STRONG, ("donor", 2174): _S.STRONG,  # exon 12
            ("acceptor", 2276): _S.MODERATE, ("donor", 2445): _S.MODERATE,  # exon 14
            ("acceptor", 2446): _S.STRONG,  # exon 15
        },
    ),
    # OTC (Urea cycle VCEP, X-linked): NMD truncations (before c.1033 ≈ codon 345)
    # → PVS1; nonsense/frameshift/splice at c.1033 (codon 345) and downstream →
    # PVS1_Strong (the C-terminal region is critical, with reported pathogenic
    # frameshift/stop-loss/extension variants).
    # Initiation codon → PVS1 (>=1 pathogenic variant upstream of the next Met56).
    "OTC": _GeneSpec(
        gene="OTC", transcript="NM_000531.6", aa_len=354,
        trunc_bands=((1, 344, _S.VERY_STRONG), (345, 354, _S.STRONG)),
        start_lost=_S.VERY_STRONG, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
    ),
    # SLC9A6 (Christianson syndrome VCEP, X-linked). The VCEP residue numbering
    # (null ≤p.A563, p.C564-T601 → Strong, p.Y602-A669 → Moderate) is in the
    # 669-aa transcript; MANE Select NM_001379110.1 is 679 aa (N-terminal isoform
    # difference), so the cutoffs are shifted +10. Initiation codon → Supporting.
    "SLC9A6": _GeneSpec(
        gene="SLC9A6", transcript="NM_001379110.1", aa_len=679,
        trunc_bands=((1, 573, _S.VERY_STRONG), (574, 611, _S.STRONG),
                     (612, 679, _S.MODERATE)),
        start_lost=_S.SUPPORTING, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        readthrough_fs=_S.MODERATE,
    ),
    # TCF4 (Pitt-Hopkins VCEP): null variants up to p.E643 → PVS1; any truncating
    # variant distal of p.E643 → PVS1_Moderate. Initiation codon → Supporting.
    "TCF4": _GeneSpec(
        gene="TCF4", transcript="NM_001083962.2", aa_len=671,
        trunc_bands=((1, 643, _S.VERY_STRONG), (644, 671, _S.MODERATE)),
        start_lost=_S.SUPPORTING, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        readthrough_fs=_S.VERY_STRONG,
    ),
    # UBE3A (Angelman VCEP, maternally expressed). The VCEP numbering (PVS1 up to
    # p.K841, p.A842-G850 → Strong, distal of p.G850 → Moderate) is in the 852-aa
    # isoform; MANE Select NM_130839.5 is 872 aa (N-terminal isoform difference),
    # so the cutoffs are shifted +20. Initiation codon → PVS1.
    "UBE3A": _GeneSpec(
        gene="UBE3A", transcript="NM_130839.5", aa_len=872,
        trunc_bands=((1, 861, _S.VERY_STRONG), (862, 870, _S.STRONG),
                     (871, 872, _S.MODERATE)),
        start_lost=_S.VERY_STRONG, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        readthrough_fs=_S.VERY_STRONG,
    ),
    # GUCY2D (LCA VCEP, Walker-adapted): all exons critical. Nonsense/frameshift
    # up to p.Pro1068 → PVS1; p.Pro1069-p.Ser1103 → PVS1_Strong. Canonical ±1,2
    # splice (exons 2-20) and exon deletions → PVS1. Initiation codon → PVS1
    # (2nd Met at residue 218).
    "GUCY2D": _GeneSpec(
        gene="GUCY2D", transcript="NM_000180.4", aa_len=1103,
        trunc_bands=((1, 1068, _S.VERY_STRONG), (1069, 1103, _S.STRONG)),
        start_lost=_S.VERY_STRONG, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
    ),
    # RS1 (X-linked retinoschisis VCEP): nonsense/frameshift/splice/deletion in
    # c.1A-c.671 (p.Met1-Cys223) → PVS1; the final residues c.672-677
    # (p.Asp224-*225) → PVS1_Strong. The discoidin structure / disulfide bonds
    # make the whole protein critical. Initiation codon (c.1A) → PVS1.
    "RS1": _GeneSpec(
        gene="RS1", transcript="NM_000330.4", aa_len=224,
        trunc_bands=((1, 223, _S.VERY_STRONG), (224, 224, _S.STRONG)),
        start_lost=_S.VERY_STRONG, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
    ),

    # ===================================================================
    # Batch from supplied VCEP PVS1 decision-tree files.
    # ===================================================================

    # ENG (HHT VCEP): NMD ≤ codon 601 → PVS1; NMD escape (role unknown, <10%) →
    # PVS1_Moderate. Initiation codon → PVS1_Strong.
    "ENG": _GeneSpec(
        gene="ENG", transcript="NM_001114753.3", aa_len=658,
        trunc_bands=((1, 601, _S.VERY_STRONG), (602, 658, _S.MODERATE)),
        start_lost=_S.STRONG, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
    ),
    # GP1BB (Platelet VCEP): coding starts in the last 50 nt of the penultimate
    # exon → not NMD-subject. TM domain aa148-173 critical; truncation before
    # p.186 (>10%) or in the TM domain → PVS1_Strong; at/after p.186 (<10%) →
    # PVS1_Moderate. Initiation codon → PVS1_Supporting (no alt start codon).
    "GP1BB": _GeneSpec(
        gene="GP1BB", transcript="NM_000407.5", aa_len=206,
        trunc_bands=((1, 185, _S.STRONG), (186, 206, _S.MODERATE)),
        start_lost=_S.SUPPORTING, splice=None, deletion=_S.VERY_STRONG,
    ),
    # SCN1B (Epilepsy VCEP): NMD (stop 5' of p.Thr204) → PVS1; escape (3' of
    # p.Thr204, <10% C-terminus) → PVS1_Moderate. Initiation codon → Supporting.
    "SCN1B": _GeneSpec(
        gene="SCN1B", transcript="NM_001037.5", aa_len=218,
        trunc_bands=((1, 204, _S.VERY_STRONG), (205, 218, _S.MODERATE)),
        start_lost=_S.SUPPORTING, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        splice_inframe="10pct",
    ),
    # SCN2A / SCN3A / SCN8A (Epilepsy VCEP): NMD (stop 5' of the boundary codon)
    # → PVS1; NMD escape → Strong if >10% (≥~200 aa) removed else Moderate.
    # Canonical splice: in-frame exon skips (PVS1 exon-numbering table) → role
    # unknown, 10% rule (splice_inframe).
    "SCN2A": _GeneSpec(
        gene="SCN2A", transcript="NM_001371246.1", aa_len=2005,
        trunc_bands=((1, 1591, _S.VERY_STRONG), (1592, 1805, _S.STRONG),
                     (1806, 2005, _S.MODERATE)),
        start_lost=_S.SUPPORTING, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        splice_inframe="10pct",
    ),
    "SCN3A": _GeneSpec(
        gene="SCN3A", transcript="NM_006922.4", aa_len=2000,
        trunc_bands=((1, 1586, _S.VERY_STRONG), (1587, 1801, _S.STRONG),
                     (1802, 2000, _S.MODERATE)),
        start_lost=_S.SUPPORTING, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        splice_inframe="10pct",
    ),
    "SCN8A": _GeneSpec(
        gene="SCN8A", transcript="NM_014191.4", aa_len=1980,
        trunc_bands=((1, 1582, _S.VERY_STRONG), (1583, 1783, _S.STRONG),
                     (1784, 1980, _S.MODERATE)),
        start_lost=_S.SUPPORTING, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        splice_inframe="10pct",
    ),
    # NEB (Congenital Myopathies VCEP, GN146): NMD (PTC ≤ p.8452, c.25354) →
    # PVS1; NMD escape lies in the critical C-terminal exons (161-183: SH3 /
    # serine-rich region) → PVS1 as well. Initiation codon → Supporting.
    # Canonical splice: in-frame skips of the critical exons 55 and 161-183 stay
    # PVS1 (vcep_pvs1_splice_exons.tsv); other in-frame skips (role unknown, each
    # <10%) → 10% rule (Moderate).
    "NEB": _GeneSpec(
        gene="NEB", transcript="NM_001164508.2", aa_len=8525,
        trunc_bands=((1, 8525, _S.VERY_STRONG),),
        start_lost=_S.SUPPORTING, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        splice_inframe="10pct",
    ),
    # F8 (Coagulation Factor / Hemophilia A VCEP, X-linked): NMD (nonsense ≤
    # c.6851 ≈ codon 2283) → PVS1; NMD escape (C-terminal C2 domain critical) →
    # PVS1_Strong. The cutoff is the position of the stop codon (frameshift -1/+2
    # up to c.6826, +1/-2 up to c.6728 → PVS1), hence trunc_ptc. Initiation codon
    # → PVS1_Moderate (≥1 pathogenic upstream of the c.96/codon-32 alt start).
    # Canonical splice (RNA tree): exon 7 (listed with the NMD exons) → PVS1,
    # exons 25/26 → Strong (vcep_pvs1_splice_exons.tsv); other in-frame exon
    # skips → role unknown, 10% rule.
    "F8": _GeneSpec(
        gene="F8", transcript="NM_000132.4", aa_len=2351,
        trunc_bands=((1, 2283, _S.VERY_STRONG), (2284, 2351, _S.STRONG)),
        trunc_ptc=True,
        start_lost=_S.MODERATE, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        splice_inframe="10pct",
    ),
    # PTEN VCEP: NMD (stop at/5' to p.D375, c.1121) → PVS1; NMD escape (role
    # unknown, <10%) → PVS1_Moderate. Initiation codon → PVS1.
    "PTEN": _GeneSpec(
        gene="PTEN", transcript="NM_000314.8", aa_len=403,
        trunc_bands=((1, 375, _S.VERY_STRONG), (376, 403, _S.MODERATE)),
        start_lost=_S.VERY_STRONG, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
    ),
    # MYBPC3 (Cardiomyopathy VCEP): LoF is established for MYBPC3. NMD (prior to
    # p.1254) → PVS1; NMD escape (role unknown, <10% C-terminus) →
    # PVS1_Moderate. Initiation codon → PVS1_Supporting.
    # Canonical splice: in-frame exons 2-4, 8-11, 14, 20, 22, 24-27 → role
    # unknown, 10% rule (splice_inframe).
    "MYBPC3": _GeneSpec(
        gene="MYBPC3", transcript="NM_000256.3", aa_len=1274,
        trunc_bands=((1, 1253, _S.VERY_STRONG), (1254, 1274, _S.MODERATE)),
        start_lost=_S.SUPPORTING, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        splice_inframe="10pct",
    ),
    # HBB (Hemoglobinopathy VCEP, β-globin). NMD only for PTCs in codons 24-87
    # (Peixeiro 2011); PTCs 5' of p.Glu23 or 3' of p.Thr88 escape NMD. Escape
    # truncations removing >10% → Strong, <10% → Moderate (so early PTCs that
    # remove most of the protein → Strong). Initiation codon → PVS1. Bands are
    # keyed on the PTC (nonsense or frameshift-induced stop).
    "HBB": _GeneSpec(
        gene="HBB", transcript="NM_000518.5", aa_len=147,
        trunc_bands=((1, 23, _S.STRONG), (24, 87, _S.VERY_STRONG),
                     (88, 133, _S.STRONG), (134, 147, _S.MODERATE)),
        trunc_ptc=True,
        start_lost=_S.VERY_STRONG, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
    ),
    # HBA2 (Hemoglobinopathy VCEP, α-globin). NMD for PTCs 5' of p.Leu84 (c.251);
    # at/3' of p.Leu84 escape NMD → Strong if >10% removed else Moderate.
    # Initiation codon → PVS1.
    "HBA2": _GeneSpec(
        gene="HBA2", transcript="NM_000517.6", aa_len=142,
        trunc_bands=((1, 83, _S.VERY_STRONG), (84, 128, _S.STRONG),
                     (129, 142, _S.MODERATE)),
        trunc_ptc=True,
        start_lost=_S.VERY_STRONG, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
    ),
    # GATM (Cerebral creatine deficiency VCEP, GN025 v2.0.0; Appendix 1 PVS1
    # decision tree). Nonsense/frameshift predicted to undergo NMD → PVS1; NMD
    # escape (last exon 9 / last 50 nt of exon 8, 3' of c.1109): the active-site
    # Cys407 is missing → Strong ("apply PVS1_Strong if Cys407 is missing"),
    # otherwise the 10% rule (Moderate). Initiation codon → PVS1_Moderate
    # (mitochondrial transit peptide; next Met at p.130). Canonical splice by the
    # skipped exon: exons 2/3/4/7 (frameshift, NMD; the tree lists exon 2 as
    # frameshift) → PVS1; in-frame exons 5/6 (Asp254 / His303 active-site
    # residues) → Strong; in-frame exons 1 (5.4%) / 8 (9.2%), role unknown →
    # Moderate; exon 9 (last, holds Cys407) → Strong. MANE NM_001482.3 (423 aa).
    "GATM": _GeneSpec(
        gene="GATM", transcript="NM_001482.3", aa_len=423,
        trunc_nmd=(_S.VERY_STRONG, None), escape_critical=(407, 407),
        start_lost=_S.MODERATE, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        splice_sites={
            ("donor", 69): _S.MODERATE,                                   # exon 1
            ("acceptor", 676): _S.STRONG, ("donor", 813): _S.STRONG,      # exon 5
            ("acceptor", 814): _S.STRONG, ("donor", 978): _S.STRONG,      # exon 6
            ("acceptor", 1043): _S.MODERATE, ("donor", 1159): _S.MODERATE,  # exon 8
            ("acceptor", 1160): _S.STRONG,                                # exon 9
        },
    ),
    # PIK3R1 (Antibody Deficiencies VCEP, GN160 v1.0.0; PIK3R1-related
    # immunodeficiency / SHORT syndrome, MONDO:1060136). Codon-band truncation
    # rule on MANE Select NM_181523.3 (724 aa): the NMD region c.917-c.1890
    # (codons 306-630) → PVS1; codons 631-645 + cSH2 646-718 → PVS1_Strong;
    # 719-724 → PVS1_Moderate. Truncations in the N-terminal c.4-c.916 (codons
    # 1-305, the AR-agammaglobulinaemia-only region) fall outside the bands → N/A
    # for this disease scope. Initiation codon → N/A. Canonical ±1,2 splice → PVS1
    # (the in-frame nSH2/iSH2/cSH2 exon-skip Strong exceptions are not modelled at
    # this layer — flat default, like the other splice-refinement genes); full
    # gene deletion → PVS1.
    "PIK3R1": _GeneSpec(
        gene="PIK3R1", transcript="NM_181523.3", aa_len=724,
        trunc_bands=((306, 630, _S.VERY_STRONG), (631, 718, _S.STRONG),
                     (719, 724, _S.MODERATE)),
        start_lost=_S.NOT_MET, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
    ),
    # OTOF (Hearing Loss VCEP, GN023 v1.0.0). LoF is the disease mechanism, so
    # the generic SVI tree applies — EXCEPT exon 46 (c.5841-c.5994 = codons
    # 1947-1997 on MANE NM_194248.3, 1997 aa), a high-frequency / non-pathogenic
    # LoF region the VCEP flags as a PVS1 exception requiring scrutiny. A
    # truncation there is withheld; everywhere else PVS1 defers to the generic
    # tree (no trunc_bands/trunc_nmd → no per-gene strength override).
    "OTOF": _GeneSpec(
        gene="OTOF", transcript="NM_194248.3", aa_len=1997,
        start_lost=None, splice=None, deletion=None,
        trunc_exception_bands=((1947, 1997),),
    ),
    # MYO15A (Hearing Loss VCEP, GN023 v1.0.0). Generic SVI tree EXCEPT two
    # exon carve-outs the VCEP flags as PVS1 exceptions: exon 8 (c.4033-c.4038 =
    # codons 1345-1346) and exon 26 (c.5911-c.5964 = codons 1971-1988) on MANE
    # NM_016239.4 (3530 aa). Truncations there are withheld; elsewhere defer.
    "MYO15A": _GeneSpec(
        gene="MYO15A", transcript="NM_016239.4", aa_len=3530,
        start_lost=None, splice=None, deletion=None,
        trunc_exception_bands=((1345, 1346), (1971, 1988)),
    ),
    # GALT (Galactosemia VCEP, GN158 v1.0.0; MANE NM_000155.4, 379 aa). Decision
    # tree (GALT_PVS1_DecisionTree): nonsense/frameshift with termination before
    # c.1010 (codon <=336) → NMD → PVS1; NMD-escape (last 50 nt of exon 10 +
    # exon 11, codon >=337) removing >10% (>38 aa, codon <=341) → PVS1, else
    # (<=38 aa, role of region unknown) → PVS1_Moderate. Initiation codon →
    # PVS1_Strong. Canonical +/-1,2 splice: in-frame exon 6/7/9/10 skips are
    # downgraded per vcep_pvs1_splice_exons.tsv (exon 6 = the critical active site
    # 171-188 → Strong; 7/9/10 → Moderate); frame-disrupting exon 1-5/8 skips keep
    # the flat PVS1. Full gene / exon deletion → PVS1.
    "GALT": _GeneSpec(
        gene="GALT", transcript="NM_000155.4", aa_len=379,
        trunc_bands=((1, 341, _S.VERY_STRONG), (342, 379, _S.MODERATE)),
        start_lost=_S.STRONG, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
    ),

    # ===================================================================
    # CSpec file audit (2026-11): genes whose VCEP PVS1 tree had no spec.
    # ===================================================================

    # LGMD VCEP (DYSF GN180, SGCB GN184, SGCG GN185, SGCD GN186, CAPN3 GN187,
    # ANO5 GN188, SGCA GN189). PTC in the first 100 bp (codons 1-34) →
    # PVS1_Moderate (re-initiation downstream); otherwise NMD → PVS1 and NMD
    # escape → critical region / 10% rule. Canonical splice: frame-disrupting
    # NMD skips → PVS1; in-frame skips → role unknown, 10% rule. The DYSF tree
    # is written on NM_003494.4 (the muscle isoform); MANE NM_001130987.2 has a
    # different first exon, so the codon 1-34 window is applied on MANE.
    "DYSF": _GeneSpec(
        gene="DYSF", transcript="NM_001130987.2", aa_len=2119,
        trunc_nmd=(_S.VERY_STRONG, None), trunc_reinit_moderate=34,
        start_lost=None, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        splice_inframe="10pct",
    ),
    "SGCA": _GeneSpec(
        gene="SGCA", transcript="NM_000023.4", aa_len=387,
        trunc_nmd=(_S.VERY_STRONG, None), trunc_reinit_moderate=34,
        start_lost=None, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        splice_inframe="10pct",
    ),
    "SGCB": _GeneSpec(
        gene="SGCB", transcript="NM_000232.5", aa_len=318,
        trunc_nmd=(_S.VERY_STRONG, None), trunc_reinit_moderate=34,
        start_lost=None, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        splice_inframe="10pct",
    ),
    "SGCG": _GeneSpec(
        gene="SGCG", transcript="NM_000231.3", aa_len=291,
        trunc_nmd=(_S.VERY_STRONG, None), trunc_reinit_moderate=34,
        start_lost=None, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        splice_inframe="10pct",
    ),
    "SGCD": _GeneSpec(
        gene="SGCD", transcript="NM_000337.6", aa_len=290,
        trunc_nmd=(_S.VERY_STRONG, None), trunc_reinit_moderate=34,
        start_lost=None, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        splice_inframe="10pct",
    ),
    # CAPN3 PVS1 decision tree (LGMD VCEP): NMD for a premature truncation in
    # codons 35-795 (PTC codon >= 796 escapes NMD -> 10% rule; no critical region
    # specified); codons 1-34 -> Moderate (re-initiation).
    "CAPN3": _GeneSpec(
        gene="CAPN3", transcript="NM_000070.3", aa_len=821,
        trunc_nmd=(_S.VERY_STRONG, None), trunc_reinit_moderate=34,
        start_lost=None, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        splice_inframe="10pct", nmd_last_codon=795,
    ),
    "ANO5": _GeneSpec(
        gene="ANO5", transcript="NM_213599.3", aa_len=913,
        trunc_nmd=(_S.VERY_STRONG, None), trunc_reinit_moderate=34,
        start_lost=None, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
        splice_inframe="10pct",
    ),
    # LDLR (FH VCEP, GN013 / Chora et al. 2022 Figure 1, NM_000527.5, 860 aa):
    # nonsense / frameshift amino-terminal of codon 830 (removes the NPXY
    # internalisation motif) -> PVS1; at / after codon 830 -> PVS1_Moderate.
    # Canonical +/-1,2 splice predicting a frameshift in exons 1-17 -> PVS1;
    # in-frame skip of an exon 1-17 -> PVS1_Strong and exon 18 -> PVS1_Moderate
    # (vcep_pvs1_splice_exons.tsv). Initiation codon -> PVS1_Moderate. Deletion
    # of exons 1-17 / whole gene -> PVS1.
    "LDLR": _GeneSpec(
        gene="LDLR", transcript="NM_000527.5", aa_len=860,
        trunc_bands=((1, 829, _S.VERY_STRONG), (830, 860, _S.MODERATE)),
        start_lost=_S.MODERATE, splice=_S.VERY_STRONG, deletion=_S.VERY_STRONG,
    ),
    # POLG (Mitochondrial Disease VCEP, GN014: Abou Tayoun / SVI flowsheet,
    # NM_002693.3, 1239 aa). NMD -> PVS1. An NMD-escaping truncation (last exon
    # 23 / last 50 nt of exon 22) lies in the C-terminal polymerase domain
    # (aa 815-1239), where the VCEP classifies non-truncating pathogenic
    # variants (eRepo p.Lys1191Asn LP), so the altered region is critical ->
    # PVS1_Strong (the flowsheet maximum for NMD escape). Splice / initiation
    # codon / deletions -> generic tree.
    "POLG": _GeneSpec(
        gene="POLG", transcript="NM_002693.3", aa_len=1239,
        trunc_nmd=(_S.VERY_STRONG, None), escape_critical=(815, 1239),
        start_lost=None, splice=None, deletion=None,
    ),
    # ABCA4 VCEP (GN164): initiation codon → PVS1 (next in-frame Met at p.61,
    # >=44 P/LP variants upstream). Truncations / splice use the generic tree.
    "ABCA4": _GeneSpec(
        gene="ABCA4", transcript="NM_000350.3", aa_len=2273,
        start_lost=_S.VERY_STRONG, splice=None, deletion=None,
    ),
}


_SPLICE_SITE_RE = re.compile(r"c\.(-?\d+)([+-])([12])(?!\d)")


# Per-allele canonical-splice tables, keyed by the gene's MANE transcript:
# ENIGMA Specifications Table 4 (BRCA1/BRCA2, enigma_pvs1_splice_sites.tsv) and
# the HBOP VCEP ATM / PALB2 PVS1 guides (vcep_pvs1_splice_sites.tsv).
_ENIGMA_TX = {"BRCA1": "NM_007294", "BRCA2": "NM_000059",
              "ATM": "NM_000051", "PALB2": "NM_024675"}
_SITE_TABLES = ("enigma_pvs1_splice_sites.tsv", "vcep_pvs1_splice_sites.tsv")
_ENIGMA_SNV = re.compile(r"c\.(-?\d+[+-][12])([ACGT])>([ACGT])$")
_ENIGMA_STRENGTH = {"very_strong": _S.VERY_STRONG, "strong": _S.STRONG,
                    "moderate": _S.MODERATE, "supporting": _S.SUPPORTING, "na": _S.NOT_MET}
_ENIGMA_SITES: dict | None = None


def _load_enigma_sites() -> dict:
    """{(gene, "c.N+k", ref, alt): (strength, rna, note, source)} from the
    per-allele splice tables in resources/shared (ENIGMA Specifications Table 4;
    ATM / PALB2 PVS1 guides)."""
    global _ENIGMA_SITES
    if _ENIGMA_SITES is None:
        import csv
        from pathlib import Path
        sites: dict = {}
        for name in _SITE_TABLES:
            path = Path(__file__).resolve().parents[3] / "resources" / "shared" / name
            if not path.exists():
                continue
            default_src = "ENIGMA Table 4" if name.startswith("enigma") else "VCEP splice table"
            with path.open(encoding="utf-8") as fh:
                rows = csv.DictReader((ln for ln in fh if not ln.startswith("#")),
                                      delimiter="\t")
                for r in rows:
                    st = _ENIGMA_STRENGTH.get((r.get("strength") or "").strip())
                    if st is not None:
                        sites[(r["gene"], r["site"], r["ref"], r["alt"])] = (
                            st, (r.get("rna") or "0").strip() == "1",
                            (r.get("note") or "").strip(),
                            (r.get("source") or "").strip() or default_src)
        _ENIGMA_SITES = sites
    return _ENIGMA_SITES


def enigma_splice_site(pc) -> tuple[CriterionStrength, str] | None:
    """PVS1 of a BRCA1/BRCA2 donor/acceptor +/-1,2 substitution from ENIGMA
    Specifications Table 4 (V1.2), or None when the variant is not listed."""
    gene = pc.gene_symbol
    tx = _ENIGMA_TX.get(gene or "")
    if tx is None or (pc.transcript_id or "").split(".")[0] != tx:
        return None
    hgvs = (pc.hgvs_c or "").split(":")[-1]
    m = _ENIGMA_SNV.search(hgvs)
    if not m:
        # An indel at a listed +/-1,2 position (c.670+1del) takes the code that
        # every listed substitution at that position shares.
        mi = re.match(r"c\.(-?\d+[+-][12])(?:_\S+)?(del|dup|ins|delins)", hgvs)
        if mi is None:
            return _enigma_range_deletion(gene, hgvs)
        codes = {v for k, v in _load_enigma_sites().items()
                 if k[0] == gene and k[1] == f"c.{mi.group(1)}"}
        if len({v[0] for v in codes}) != 1:
            return None
        strength, _rna, note, source = next(iter(codes))
        detail = f"; {note}" if note else ""
        return strength, (f"{gene} VCEP ({source}): {hgvs} at c.{mi.group(1)} "
                          f"(all listed substitutions at this position) -> "
                          f"{_LABEL[strength]}{detail}")
    hit = _load_enigma_sites().get((gene, f"c.{m.group(1)}", m.group(2), m.group(3)))
    if hit is None:
        return None
    strength, rna, note, source = hit
    label = _LABEL[strength] + (" (RNA)" if rna else "")
    detail = f"; {note}" if note else ""
    rna_note = (" [code assigned with mRNA assay data]" if rna else "")
    return strength, (f"{gene} VCEP ({source}): c.{m.group(1)}{m.group(2)}>"
                      f"{m.group(3)} -> {label}{detail}{rna_note}")


_C_POS_KEY_RE = re.compile(r"(-?\d+)(?:([+-])(\d+))?$")


def _c_pos_key(pos: str) -> tuple[int, int] | None:
    """Sortable key of a c. position: c.N -> (N, 0), c.N+k -> (N, k), c.N-k ->
    (N, -k), so that c.4096 < c.4096+1 < c.4096+10 < c.4097-20 < c.4097."""
    m = _C_POS_KEY_RE.match(pos)
    if m is None:
        return None
    off = int(m.group(3)) if m.group(3) else 0
    return int(m.group(1)), (-off if m.group(2) == "-" else off)


def _enigma_range_deletion(gene: str, hgvs: str) -> tuple[CriterionStrength, str] | None:
    """A deletion / deletion-insertion whose range removes a listed +/-1,2 site
    (BRCA1 c.3991_4096+10delinsAT spans c.4096+1/+2; BRCA2 c.672_681+23del spans
    c.681+1/+2) takes the Table 4 code that every listed substitution at the
    removed sites shares; None when the sites disagree or none is removed."""
    m = re.match(r"c\.(-?\d+(?:[+-]\d+)?)_(-?\d+(?:[+-]\d+)?)(del|delins)", hgvs)
    if m is None:
        return None
    lo, hi = _c_pos_key(m.group(1)), _c_pos_key(m.group(2))
    if lo is None or hi is None:
        return None
    hits = {}
    for k, v in _load_enigma_sites().items():
        if k[0] != gene:
            continue
        key = _c_pos_key(k[1][2:])
        if key is not None and key[1] in (-2, -1, 1, 2) and lo <= key <= hi:
            hits.setdefault(k[1], set()).add(v[0])
    strengths = set().union(*hits.values()) if hits else set()
    if len(strengths) != 1:
        return None
    strength = next(iter(strengths))
    sites = "/".join(sorted(hits, key=lambda x: _c_pos_key(x[2:])))
    source = next(v[3] for k, v in _load_enigma_sites().items()
                  if k[0] == gene and k[1] in hits)
    return strength, (f"{gene} VCEP ({source}): {hgvs} removes the listed splice "
                      f"site(s) {sites} (all listed substitutions there) -> "
                      f"{_LABEL[strength]}")


_C_START_RE = re.compile(r"c\.(\d+)(?:_(\d+))?(del|dup|ins|delins)?([ACGTN]*|\d*)")


def _trunc_kind_and_start(pc) -> tuple[str | None, int | None]:
    """("nonsense" | "fs-1" | "fs+1" | None, first c. position) of a nonsense or
    frameshift variant from its HGVS c. (coding positions only; intronic / UTR
    offsets give None)."""
    hgvs = (pc.hgvs_c or "").split(":")[-1]
    # A frameshift that starts in the 5'UTR and runs into the CDS
    # (c.-9_14dup) is placed at c.1; its length skips the non-existent c.0.
    utr = re.match(r"c\.-(\d+)_(\d+)(del|dup|ins|delins)([ACGTN]*|\d*)$", hgvs)
    if utr and pc.consequence == ConsequenceType.FRAMESHIFT:
        span = int(utr.group(1)) + int(utr.group(2))
        op, seq = utr.group(3), utr.group(4) or ""
        ins = int(seq) if seq.isdigit() else len(seq)
        net = {"del": -span, "dup": span, "delins": ins - span}.get(op)
        if net is None or (op == "delins" and not seq):
            return None, None
        return ({2: "fs-1", 1: "fs+1"}.get(net % 3), 1)
    if not hgvs.startswith("c.") or re.match(r"c\.[-*]", hgvs) or re.search(r"\d[+-]\d", hgvs):
        return None, None
    m = _C_START_RE.match(hgvs)
    if not m:
        return None, None
    a = int(m.group(1))
    if pc.consequence == ConsequenceType.STOP_GAINED:
        return "nonsense", a       # SNV, or an in-frame indel creating a stop
    if pc.consequence != ConsequenceType.FRAMESHIFT:
        return None, None
    b = int(m.group(2)) if m.group(2) else a
    op, seq = m.group(3), m.group(4) or ""
    ins = int(seq) if seq.isdigit() else len(seq)
    if op == "del":
        net = -(b - a + 1)
    elif op == "dup":
        net = b - a + 1
    elif op == "ins":
        net = ins                  # c.N_N+1insX: counted at N, like c.Ndup
    elif op == "delins":
        net = ins - (b - a + 1)
    else:
        return None, None
    if not ins and op in ("ins", "delins") and not seq:
        return None, None
    r = net % 3
    return ({2: "fs-1", 1: "fs+1"}.get(r), a)


def _canonical_splice_site(hgvs_c: str | None) -> tuple[str, int] | None:
    """(``"donor"`` | ``"acceptor"``, exon-boundary c. position) of the first
    canonical +/-1,2 position named in an HGVS c. string (``c.508+1G>A`` ->
    ("donor", 508); ``c.509-2A>G`` -> ("acceptor", 509); ``c.967+2_967+5del`` ->
    ("donor", 967)), or None."""
    if not hgvs_c:
        return None
    m = _SPLICE_SITE_RE.search(hgvs_c)
    if not m:
        return None
    return ("donor" if m.group(2) == "+" else "acceptor"), int(m.group(1))


def _intron_number(intron: str | None) -> int | None:
    """Parse the intron index from VEP's ``n/N`` field (e.g. "8/19" -> 8)."""
    if not intron:
        return None
    try:
        return int(intron.split("/")[0])
    except (ValueError, IndexError):
        return None


def _downstream_p(spec: "_GeneSpec", pc, lo: int, hi: int,
                  where: str) -> tuple[CriterionStrength, str]:
    """SCID decision trees: a role-unknown loss of >10% of the protein is
    PVS1_Strong with >=1 pathogenic variant (VCEP P / LP in eRepo) in codons
    lo-hi, otherwise PVS1_Moderate."""
    from acmg_classifier.criteria.vcep_comparators import erepo_plp_in_codons
    hits = erepo_plp_in_codons(spec.gene, lo, hi, pc.hgvs_c)
    if hits:
        shown = ", ".join(hits[:3]) + (f" +{len(hits) - 3}" if len(hits) > 3 else "")
        return _S.STRONG, (f">=1 pathogenic variant {where} (codons {lo}-{hi}; "
                           f"VCEP P/LP: {shown})")
    return _S.MODERATE, (f"no known pathogenic variant {where} (codons {lo}-{hi}; "
                         "VCEP P/LP in eRepo) -> PVS1_Moderate")


def _escape_10pct(codon: int | None, aa_len: int) -> CriterionStrength:
    """NMD-escape strength by the generic 10%-of-protein rule: Strong if the
    truncation removes >10% of the protein, else Moderate. A missing codon is
    treated conservatively as a large (>10%) loss → Strong."""
    if codon is None:
        return _S.STRONG
    removed = aa_len - codon + 1
    return _S.STRONG if removed > 0.10 * aa_len else _S.MODERATE


def evaluate_vcep_pvs1(pc, splice_overrides=None) -> tuple[CriterionStrength, str] | None:
    """Gene-specific PVS1 strength, or ``None`` when this gene has no VCEP
    deviation for the variant's consequence (the caller then falls back to the
    generic tree). ``CriterionStrength.NOT_MET`` is an explicit VCEP N/A.

    ``splice_overrides`` is an optional
    :class:`~acmg_classifier.pvs1.vcep_pvs1_exons.SpliceExonOverrides`; when it
    has a reviewer-supplied strength for the exon a canonical splice variant
    skips, that strength replaces the flat per-gene splice default."""
    spec = _SPECS.get(pc.gene_symbol)
    cq = pc.consequence
    if spec is None:
        # Genes without a spec can still carry VCEP per-exon splice strengths
        # (SLC6A8 critical in-frame exons 2/5); everything else → generic tree.
        if cq in _SPLICE and splice_overrides:
            from acmg_classifier.pvs1.vcep_pvs1_exons import skipped_exon
            exon = skipped_exon(cq, pc.intron)
            override = splice_overrides.lookup(pc.gene_symbol, exon)
            if override is not None:
                return override, (
                    f"{pc.gene_symbol} VCEP: canonical +/-1,2 splice skipping exon "
                    f"{exon} -> {_LABEL[override]} (exon-aware)"
                )
        return None

    if cq in _TRUNC:
        if spec.trunc_start_na:
            _kind, _start = _trunc_kind_and_start(pc)
            for lo, hi in spec.trunc_start_na:
                if _start is not None and lo <= _start <= hi:
                    return _S.NOT_MET, (
                        f"{spec.gene} VCEP: truncating variant starting at c.{_start} "
                        f"(c.{lo}-c.{hi}; exon removed by natural in-frame skipping, "
                        f"rescue expected) -> N/A")
        # VCEP-declared PVS1 exception regions (OTOF exon 46; MYO15A exons 8/26):
        # a truncation landing here is withheld — LoF is not established as
        # pathogenic in these recurrent / high-frequency regions.
        if spec.trunc_exception_bands and pc.protein_position is not None:
            for lo, hi in spec.trunc_exception_bands:
                if lo <= pc.protein_position <= hi:
                    return _S.NOT_MET, (
                        f"{spec.gene} VCEP: truncation at codon "
                        f"{pc.protein_position} in PVS1-exception region "
                        f"{lo}-{hi} ({spec.transcript}) -> N/A"
                    )
        # PTC in the first codons: translation re-initiates downstream (LGMD).
        if (spec.trunc_reinit_moderate is not None and pc.protein_position is not None
                and pc.protein_position <= spec.trunc_reinit_moderate):
            return _S.MODERATE, (
                f"{spec.gene} VCEP: truncation at codon {pc.protein_position} within "
                f"the first {spec.trunc_reinit_moderate} codons (first 100 bp; "
                f"re-initiation) -> {_LABEL[_S.MODERATE]}"
            )
        # Frameshift whose new stop lies beyond a critical C-terminal residue
        # (PALB2 p.Tyr1183): scored by whether it alters that residue.
        if cq == ConsequenceType.FRAMESHIFT and spec.fs_tail_rule is not None:
            from acmg_classifier.pvs1.nmd_predictor import ptc_codon
            n, s_in, s_after = spec.fs_tail_rule
            ptc = ptc_codon(pc)
            hp = (pc.hgvs_p or "")
            no_stop = ptc is None and ("fsTer?" in hp or "fs*?" in hp or "fsX?" in hp)
            first = pc.protein_position
            if first is not None and (no_stop or (ptc is not None and ptc > n)):
                strength = s_in if first <= n else s_after
                where = "alters" if first <= n else "does not alter"
                return strength, (
                    f"{spec.gene} VCEP: frameshift from codon {first} "
                    f"(new stop {'none' if ptc is None else ptc}) {where} codon {n} "
                    f"-> {_LABEL[strength]}"
                )
        # Frameshift reading through the stop codon (new stop beyond the
        # original one, or no stop in the transcript: fsTer?).
        if cq == ConsequenceType.FRAMESHIFT and spec.readthrough_fs is not None:
            from acmg_classifier.pvs1.nmd_predictor import ptc_codon
            ptc = ptc_codon(pc)
            hp = (pc.hgvs_p or "")
            no_stop = ptc is None and ("fsTer?" in hp or "fs*?" in hp or "fsX?" in hp)
            if no_stop or (ptc is not None and ptc > spec.aa_len + 1):
                return spec.readthrough_fs, (
                    f"{spec.gene} VCEP: frameshift reading through the stop codon "
                    f"-> {_LABEL[spec.readthrough_fs]}"
                )
        # c.-range truncation bands (CDH1 decision tree).
        if spec.trunc_c_bands and pc.transcript_id and \
                pc.transcript_id.split(".")[0] == spec.transcript.split(".")[0]:
            kind, start = _trunc_kind_and_start(pc)
            for lo, hi, strength in spec.trunc_c_bands.get(kind or "", ()):
                if start is not None and lo <= start <= hi:
                    label = {"nonsense": "nonsense", "fs-1": "frameshift (-1)",
                             "fs+1": "frameshift (+1)"}[kind]
                    return strength, (
                        f"{spec.gene} VCEP: {label} at c.{start} (decision-tree range "
                        f"c.{lo}-c.{hi}) -> {_LABEL[strength]}")
        # Genes with no per-gene truncation rule (only an exception carve-out)
        # defer the rest to the generic tree.
        if spec.trunc_nmd is None and spec.trunc_bands is None:
            return None
        # NMD-based truncation rule (FBN1, CDH1, ACADVL, GAMT): the cutoff is the
        # exon-based NMD boundary, not a fixed codon.
        if spec.trunc_nmd is not None:
            from acmg_classifier.pvs1.nmd_predictor import predicts_nmd
            nmd = predicts_nmd(pc)
            if spec.nmd_last_codon is not None:
                from acmg_classifier.pvs1.nmd_predictor import ptc_codon
                _ptc = ptc_codon(pc)
                if _ptc is not None:
                    nmd = _ptc <= spec.nmd_last_codon
            if nmd:
                strength = spec.trunc_nmd[0]
                note = "NMD predicted"
            elif (spec.nsd_fs_minus1 is not None and cq == ConsequenceType.FRAMESHIFT
                  and _trunc_kind_and_start(pc)[0] == "fs-1"):
                strength = spec.nsd_fs_minus1
                note = "NMD escape, -1 frameshift reading into the poly(A) tail (non-stop decay)"
            elif (spec.escape_critical is not None and pc.protein_position is not None
                  and pc.protein_position <= spec.escape_critical[1]):
                strength = _S.STRONG
                lo, hi = spec.escape_critical
                note = f"NMD escape, alters critical region p.{lo}-{hi}"
            elif spec.trunc_nmd[1] is not None:
                strength = spec.trunc_nmd[1]
                note = "NMD escape (critical C-terminus)"
            else:
                # Escape strength by the generic 10%-of-protein rule.
                strength = _escape_10pct(pc.protein_position, spec.aa_len)
                note = "NMD escape (10% rule)"
                if spec.downstream_p_rule and strength == _S.STRONG:
                    strength, why = _downstream_p(spec, pc, pc.protein_position or 1,
                                                  spec.aa_len, "downstream")
                    note += f"; {why}"
            return strength, (
                f"{spec.gene} VCEP: {cq.value}; {note} -> {_LABEL[strength]}"
            )

        if spec.trunc_ptc:
            from acmg_classifier.pvs1.nmd_predictor import ptc_codon
            codon = ptc_codon(pc)
            fs_rule = spec.fs_escape_altered_10pct and cq == ConsequenceType.FRAMESHIFT
            first = pc.protein_position
            if fs_rule and first is not None and (codon is None or codon > spec.aa_len):
                altered = spec.aa_len - first + 1
                strength = _S.STRONG if altered > spec.aa_len * 0.10 else _S.MODERATE
                return strength, (
                    f"{spec.gene} VCEP: frameshift reading through the stop, {altered} "
                    f"codons altered -> {_LABEL[strength]}")
            if (spec.readthrough_first_codon and cq == ConsequenceType.FRAMESHIFT
                    and first is not None and (codon is None or codon > spec.aa_len)):
                for lo, hi, strength in spec.trunc_bands or ():
                    if lo <= first <= hi:
                        return strength, (
                            f"{spec.gene} VCEP: frameshift from codon {first} reading "
                            f"through the stop ({spec.transcript}) -> {_LABEL[strength]}")
            if codon is None:
                return None  # no stop in the transcript → defer to generic tree
            for lo, hi, strength in spec.trunc_bands or ():
                if lo <= codon <= hi:
                    if (fs_rule and first is not None and strength != _S.VERY_STRONG
                            and codon - first + 1 > spec.aa_len * 0.10):
                        return _S.STRONG, (
                            f"{spec.gene} VCEP: PTC at codon {codon} escapes NMD; the "
                            f"frameshift alters codons {first}-{codon} (>10% of the "
                            f"protein) -> {_LABEL[_S.STRONG]}")
                    return strength, (
                        f"{spec.gene} VCEP: PTC at codon {codon} "
                        f"({spec.transcript}) -> {_LABEL[strength]}"
                    )
            return _S.NOT_MET, f"{spec.gene} VCEP: PTC at codon {codon} outside PVS1 range -> N/A"
        codon = pc.protein_position
        if codon is None:
            return None  # cannot place the truncation → defer to generic tree
        # Frameshift uses its own bands when the VCEP scores it differently.
        bands = spec.trunc_bands
        if cq == ConsequenceType.FRAMESHIFT and spec.trunc_bands_fs is not None:
            bands = spec.trunc_bands_fs
        for lo, hi, strength in bands or ():
            if lo <= codon <= hi:
                return strength, (
                    f"{spec.gene} VCEP: truncation at codon {codon} "
                    f"({spec.transcript}) -> {_LABEL[strength]}"
                )
        return _S.NOT_MET, (
            f"{spec.gene} VCEP: truncation at codon {codon} outside PVS1 "
            f"range -> N/A"
        )

    if cq == ConsequenceType.STOP_LOST:
        if spec.stop_lost is None:
            return None
        return spec.stop_lost, (
            f"{spec.gene} VCEP: stop-loss variant -> {_LABEL[spec.stop_lost]}"
        )

    if cq == ConsequenceType.START_LOST:
        if spec.start_lost is None:
            return None
        return spec.start_lost, (
            f"{spec.gene} VCEP: initiation-codon variant -> {_LABEL[spec.start_lost]}"
        )

    if cq in _SPLICE:
        # ENIGMA BRCA1/BRCA2: per-substitution PVS1 code of Specifications Table 4.
        enigma = enigma_splice_site(pc)
        if enigma is not None:
            return enigma
        # Donor splice sites of specific introns may be excluded (ACADVL intron 8
        # is a GC donor of unclear impact → no PVS1).
        if cq == ConsequenceType.SPLICE_DONOR and spec.splice_exclude_donor_introns:
            intron_no = _intron_number(pc.intron)
            if intron_no is not None and intron_no in spec.splice_exclude_donor_introns:
                return _S.NOT_MET, (
                    f"{spec.gene} VCEP: donor of intron {intron_no} excluded "
                    f"(GC donor / unclear impact) -> N/A"
                )
        # Alleles the VCEP splicing table excludes individually.
        if spec.splice_na_alleles and pc.hgvs_c and \
                pc.hgvs_c.split(":")[-1] in spec.splice_na_alleles:
            return _S.NOT_MET, (f"{spec.gene} VCEP: {pc.hgvs_c.split(':')[-1]} -> N/A "
                                "(splicing variants table)")
        # Per-site table (RUNX1 "Summary of splicing effects").
        if spec.splice_sites:
            site = _canonical_splice_site(pc.hgvs_c)
            if site is not None and site in spec.splice_sites:
                strength = spec.splice_sites[site]
                kind, pos = site
                if strength == _S.NOT_MET:
                    return _S.NOT_MET, (
                        f"{spec.gene} VCEP: {kind} site c.{pos} -> N/A "
                        f"(splicing-effects table)"
                    )
                return strength, (
                    f"{spec.gene} VCEP: canonical +/-1,2 {kind} site c.{pos} "
                    f"(splicing-effects table) -> {_LABEL[strength]}"
                )
        # Optional exon-aware refinement: if a reviewer supplied a strength for
        # the exon this variant skips, it overrides the flat default.
        if splice_overrides:
            from acmg_classifier.pvs1.vcep_pvs1_exons import skipped_exon
            exon = skipped_exon(cq, pc.intron)
            override = splice_overrides.lookup(spec.gene, exon)
            if override is not None:
                return override, (
                    f"{spec.gene} VCEP: canonical +/-1,2 splice skipping exon "
                    f"{exon} -> {_LABEL[override]} (exon-aware)"
                )
        if spec.splice is None:
            return None
        # SVI exon-skipping arm (in-frame / stop-codon exon / penultimate-exon
        # frameshift) for VCEP trees that score those skips by the 10% rule.
        if spec.splice_inframe is not None:
            from acmg_classifier.pvs1.vcep_pvs1_exons import (
                exon_skip_effect, svi_exon_skip_strength,
            )
            eff = exon_skip_effect(cq, pc.intron, pc.transcript_id)
            fixed = _S.STRONG if spec.splice_inframe == "strong" else None
            skip = svi_exon_skip_strength(eff, inframe_strength=fixed)
            if (skip is not None and spec.downstream_p_rule and skip[0] == _S.STRONG
                    and eff is not None and eff.first_codon):
                inframe = eff.in_frame and not eff.has_stop
                hi = eff.last_codon if inframe else spec.aa_len
                where = "within the skipped exon" if inframe else "downstream"
                strength, why2 = _downstream_p(spec, pc, eff.first_codon, hi, where)
                skip = (strength, f"{skip[1]}; {why2}")
            if skip is not None:
                strength, why = skip
                extra = (" (VCEP: Strong when >=1 pathogenic variant lies downstream "
                         "in the skipped region, otherwise Moderate)"
                         if fixed is not None and eff is not None and eff.in_frame
                         and not eff.has_stop else "")
                return strength, (f"{spec.gene} VCEP: canonical +/-1,2 splice; {why}"
                                  f"{extra} -> {_LABEL[strength]}")
        return spec.splice, (
            f"{spec.gene} VCEP: canonical +/-1,2 splice variant -> {_LABEL[spec.splice]}"
        )

    if cq == ConsequenceType.TRANSCRIPT_ABLATION:
        if spec.deletion is None:
            return None
        return spec.deletion, (
            f"{spec.gene} VCEP: whole-gene / exon deletion -> {_LABEL[spec.deletion]}"
        )

    return None
