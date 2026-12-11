"""Second batch of fixes from the eRepo discordance review (revel_manual, hg38,
2026-12-01): A-13 BP7 for splice-region / UTR variants, A-15 / A-20 gnomAD v4.1
joint single-dataset FILTER flags, A-16 NF1 BP7 without conservation, and the
PVS1 items read from each gene's decision tree (A-21 GJB2, A-22 BMPR2, A-25
CAPN3, A-28 POLG, A-30 / A-34 LDLR, A-31 / A-42 ADA / DCLRE1C, A-32 SCN8A,
A-33 ITGA2B, A-35 LZTR1, A-39 / A-40 / A-41 BRCA1 / BRCA2)."""
from pathlib import Path
from unittest.mock import MagicMock

import pytest

from acmg_classifier.models.annotation import (
    AnnotationData, ConsequenceInfo, GnomADData, SpliceScore,
)
from acmg_classifier.models.enums import (
    Assembly, ConsequenceType as CT, CriterionStrength as S,
)
from acmg_classifier.models.variant import VariantRecord

ROOT = Path(__file__).resolve().parents[2]
SHARED = ROOT / "resources" / "shared"
TX = {"LZTR1": "NM_006767.4", "BMPR2": "NM_001204.7", "ITGA2B": "NM_000419.5",
      "LDLR": "NM_000527.5", "POLG": "NM_002693.3", "CAPN3": "NM_000070.3",
      "ADA": "NM_000022.4", "DCLRE1C": "NM_001033855.3", "BRCA1": "NM_007294.4",
      "BRCA2": "NM_000059.4", "GJB2": "NM_004004.6", "ACADVL": "NM_000018.4",
      "ABCD1": "NM_000033.4", "RUNX1": "NM_001754.5", "BRAF": "NM_004333.6",
      "DICER1": "NM_177438.3", "CAPN3x": "NM_000070.3", "GATM": "NM_001482.3",
      "SCN8A": "NM_001330260.2"}


def _pc(gene, cq, hgvs_c=None, pos=None, hgvs_p=None, intron=None, dist=None,
        tx=None, mane=True, plus=False):
    tx = tx or TX[gene]
    return ConsequenceInfo(
        transcript_id=tx, gene_id="E", gene_symbol=gene, consequence=cq,
        biotype="protein_coding", is_mane_select=mane, is_mane_plus_clinical=plus,
        hgvs_c=f"{tx}:{hgvs_c}" if hgvs_c else None,
        hgvs_p=f"NP_1:{hgvs_p}" if hgvs_p else None, protein_position=pos,
        protein_end=pos, intron=intron, intron_distance_from_splice=dist)


def _vp(pc):
    from acmg_classifier.pvs1.vcep_pvs1 import evaluate_vcep_pvs1
    from acmg_classifier.pvs1.vcep_pvs1_exons import SpliceExonOverrides
    return evaluate_vcep_pvs1(pc, SpliceExonOverrides(SHARED / "vcep_pvs1_splice_exons.tsv"))


def _v():
    return VariantRecord(chrom="chr1", pos=1, ref="A", alt="G", assembly=Assembly.GRCH38)


# ------------------------------------------------------------ A-13 BP7 ------

def _bp7(pc, splice=0.0):
    from acmg_classifier.criteria.benign.bp7 import BP7Evaluator
    cfg = MagicMock()
    cfg.disease_prevalence_tsv = SHARED / "disease_prevalence.tsv"
    cfg.phylop_bigwig = ROOT / "no_such_phylop.bw"
    cfg.bp7_phylop_max = 2.0
    ann = AnnotationData(gnomad=GnomADData(), consequences=[pc],
                         splice=SpliceScore(tool="spliceai", max_delta=splice, is_available=True))
    return BP7Evaluator(cfg).evaluate(_v(), ann)


@pytest.mark.parametrize("gene, hgvs, dist", [
    ("ACADVL", "c.1532+7T>C", 7), ("ACADVL", "c.1827+8T>C", 8),
    ("ABCD1", "c.1224+8del", 8),
])
def test_bp7_walker_range_reaches_splice_region(gene, hgvs, dist):
    # VEP calls +7 / +8 splice_region_variant; the +7/-21 range still applies.
    assert _bp7(_pc(gene, CT.SPLICE_REGION, hgvs, dist=dist)).triggered


def test_bp7_splice_region_inside_walker_range_not_met():
    r = _bp7(_pc("ACADVL", CT.SPLICE_REGION, "c.1532+5G>A", dist=5))
    assert not r.triggered and "within splice consensus" in r.evidence


@pytest.mark.parametrize("gene, cq, hgvs", [
    ("RUNX1", CT.THREE_PRIME_UTR, "c.*2840A>T"), ("RUNX1", CT.FIVE_PRIME_UTR, "c.-19G>A"),
    ("BRAF", CT.THREE_PRIME_UTR, "c.*7T>C"), ("CAPN3", CT.FIVE_PRIME_UTR, "c.-25G>C"),
])
def test_bp7_utr_for_noncoding_vceps(gene, cq, hgvs):
    r = _bp7(_pc(gene, cq, hgvs))
    assert r.triggered and "UTR" in r.evidence


def test_bp7_utr_needs_benign_splice_and_listed_gene():
    assert not _bp7(_pc("RUNX1", CT.THREE_PRIME_UTR, "c.*2840A>T"), splice=0.5).triggered
    assert not _bp7(_pc("DICER1", CT.THREE_PRIME_UTR, "c.*20G>A")).triggered
    assert not _bp7(_pc("ABCD1", CT.THREE_PRIME_UTR, "c.*20G>A")).triggered


# ------------------------------------------------- A-16 NF1 conservation ----

def test_nf1_bp7_conservation_not_required():
    from acmg_classifier.criteria.bp_genes import BPApplicability
    spec = BPApplicability(SHARED / "disease_prevalence.tsv")
    assert spec.bp7_conservation_na("NF1")
    assert not spec.bp7_conservation_na("RPGR")   # RPGR keeps phyloP < 0


# --------------------------------------- A-15 / A-20 gnomAD joint FILTER ----

def _row(filters, faf=0.5):
    return (0.5, 151842, 85313, 1, None, 0.9, "eas", faf, None, None, None,
            filters, 100, 200, None)


@pytest.mark.parametrize("filters, passed, flag", [
    ("PASS", True, None), (None, True, None),
    ("EXOMES_FILTERED", True, "EXOMES_FILTERED"),
    ("GENOMES_FILTERED", True, "GENOMES_FILTERED"),
    ("BOTH_FILTERED", False, None), ("AC0", False, None),
    ("AS_VQSR;InbreedingCoeff", False, None),
])
def test_gnomad_joint_filter_flags(filters, passed, flag):
    from acmg_classifier.local_db.gnomad_db import _merge_rows
    d = _merge_rows([_row(filters)])
    assert d.filter_pass is passed and d.filter_flag == flag


def test_gnomad_clean_pass_row_wins_over_flag():
    from acmg_classifier.local_db.gnomad_db import _merge_rows
    d = _merge_rows([_row("EXOMES_FILTERED"), _row("PASS")])   # GRCh37 exome + genome
    assert d.filter_pass and d.filter_flag is None


def test_ba1_on_single_dataset_flag_names_it():
    from acmg_classifier.criteria.benign.ba1 import BA1Evaluator
    cfg = MagicMock()
    cfg.disease_prevalence_tsv = SHARED / "disease_prevalence.tsv"
    cfg.gnomad_coverage_db = None
    cfg.popmax_af_basis = True
    gd = GnomADData(af=0.56, an=151842, ac=85313, popmax_af=0.91, faf95_popmax=0.887,
                    filter_pass=True, filter_flag="EXOMES_FILTERED")
    ann = AnnotationData(gnomad=gd, consequences=[_pc("GATM", CT.THREE_PRIME_UTR, "c.*940C>T")])
    r = BA1Evaluator(cfg).evaluate(_v(), ann)
    assert r.triggered and "EXOMES_FILTERED" in r.evidence


# ------------------------------------------------------- PVS1 trees ---------

@pytest.mark.parametrize("gene, cq, hgvs, intron, expected", [
    ("LZTR1", CT.SPLICE_DONOR, "c.263+1G>A", "2/20", S.VERY_STRONG),   # A-35
    ("BMPR2", CT.SPLICE_DONOR, "c.247+1G>A", "2/12", S.STRONG),        # A-22
    ("BMPR2", CT.SPLICE_DONOR, "c.529+1G>A", "4/12", S.STRONG),
    ("ITGA2B", CT.SPLICE_ACCEPTOR, "c.1211-1G>C", "12/29", S.STRONG),  # A-33
    ("LDLR", CT.SPLICE_DONOR, "c.817+1G>T", "5/17", S.STRONG),         # A-34
    ("LDLR", CT.SPLICE_DONOR, "c.2389+1G>A", "16/17", S.STRONG),       # exon 16 in-frame
    ("LDLR", CT.SPLICE_ACCEPTOR, "c.2548-1G>A", "17/17", S.MODERATE),  # exon 18
    ("LDLR", CT.SPLICE_DONOR, "c.1186+1G>A", "8/17", S.STRONG),
    ("LDLR", CT.SPLICE_DONOR, "c.1358+1G>A", "9/17", S.VERY_STRONG),   # exon 9 out-of-frame
])
def test_pvs1_splice_exons(gene, cq, hgvs, intron, expected):
    assert _vp(_pc(gene, cq, hgvs, intron=intron))[0] == expected


def test_lztr1_listed_inframe_exon_left_to_generic_tree():
    # Exon 10 is in the tree's in-frame list: no row, the generic SVI exon-skip
    # arm (role unknown, <10% -> Moderate) scores it.
    assert _vp(_pc("LZTR1", CT.SPLICE_DONOR, "c.1149+1G>A", intron="10/20")) is None


@pytest.mark.parametrize("cq, hgvs, hgvs_p, pos, expected", [
    (CT.STOP_GAINED, "c.2488A>T", "p.Lys830Ter", 830, S.MODERATE),       # A-30
    (CT.STOP_GAINED, "c.2485C>T", "p.Gln829Ter", 829, S.VERY_STRONG),
    (CT.FRAMESHIFT, "c.2475del", "p.Asn825LysfsTer20", 825, S.VERY_STRONG),
])
def test_ldlr_codon_830(cq, hgvs, hgvs_p, pos, expected):
    assert _vp(_pc("LDLR", cq, hgvs, pos, hgvs_p))[0] == expected


def test_start_loss_trees():
    assert _vp(_pc("LDLR", CT.START_LOST, "c.1A>G", 1, "p.Met1?"))[0] == S.MODERATE
    assert _vp(_pc("GJB2", CT.START_LOST, "c.2T>C", 1, "p.Met1?"))[0] == S.MODERATE   # A-21
    r = _vp(_pc("DCLRE1C", CT.START_LOST, "c.2T>C", 1, "p.Met1?"))                    # A-42
    assert r[0] == S.SUPPORTING


def test_polg_last_exon_truncation_critical():   # A-28
    s, ev = _vp(_pc("POLG", CT.FRAMESHIFT, "c.3630dup", 1211, "p.Gly1211ArgfsTer6"))
    assert s == S.STRONG and "critical" in ev


def test_capn3_nmd_boundary_codon_795():   # A-25
    s, ev = _vp(_pc("CAPN3", CT.FRAMESHIFT, "c.2362_2363delinsTCA", 788,
                    "p.Arg788SerfsTer13"))
    assert s == S.MODERATE and "NMD escape" in ev
    s, _ = _vp(_pc("CAPN3", CT.STOP_GAINED, "c.2383C>T", 795, "p.Gln795Ter"))
    assert s == S.VERY_STRONG


def test_scid_downstream_pathogenic_rule():   # A-31
    # ADA c.1078+2T>C: out-of-frame skip of the penultimate exon 11 (>10%);
    # eRepo P c.986C>T (p.Ala329Val) lies downstream -> Strong per the ADA tree.
    s, ev = _vp(_pc("ADA", CT.SPLICE_DONOR, "c.1078+2T>C", intron="11/11"))
    assert s == S.STRONG and "c.986C>T" in ev
    # DCLRE1C NMD-escaping frameshift (PTC beyond codon 368), 136 aa removed,
    # no VCEP P/LP downstream -> Moderate.
    s, ev = _vp(_pc("DCLRE1C", CT.FRAMESHIFT, "c.1669dup", 557, "p.Ala557GlyfsTer10"))
    assert s == S.MODERATE and "no known pathogenic variant downstream" in ev


@pytest.mark.parametrize("gene, hgvs, expected", [
    ("BRCA1", "c.3991_4096+10delinsAT", S.MODERATE),   # A-39: removes c.4096+1/+2
    ("BRCA2", "c.672_681+23del", S.NOT_MET),           # A-40: removes c.681+1/+2
])
def test_enigma_range_deletions(gene, hgvs, expected):
    s, ev = _vp(_pc(gene, CT.SPLICE_DONOR, hgvs))
    assert s == expected and "removes the listed splice site" in ev


def test_brca2_codon_3309_stays_pvs1():   # A-41: Table 4 PVS1 for PTC < p.Thr3310
    assert _vp(_pc("BRCA2", CT.STOP_GAINED, "c.9925G>T", 3309, "p.Glu3309Ter"))[0] == \
        S.VERY_STRONG


def test_scn8a_plus_clinical_canonical_site():   # A-32
    from acmg_classifier.criteria.pathogenic.pvs1 import PVS1Evaluator
    cfg = MagicMock()
    cfg.disease_prevalence_tsv = SHARED / "disease_prevalence.tsv"
    cfg.vcep_pvs1_splice_exons_tsv = SHARED / "vcep_pvs1_splice_exons.tsv"
    cfg.genome_fasta = ROOT / "no_such.fa"
    select = _pc("SCN8A", CT.INTRON, "c.614+1270G>A", dist=1270)
    plus = _pc("SCN8A", CT.SPLICE_ACCEPTOR, "c.615-1G>A", intron="5/26",
               tx="NM_014191.4", mane=False, plus=True)
    ann = AnnotationData(gnomad=GnomADData(), consequences=[select, plus])
    r = PVS1Evaluator(cfg).evaluate(_v(), ann)
    assert r.triggered and r.strength == S.VERY_STRONG
    assert "MANE Plus Clinical NM_014191.4" in r.evidence


def test_splice_correction_keeps_multi_exon_deletion():
    # GALT c.377+53_1059+87del removes exons 5-10: both ends are intronic with
    # offsets >= 3, but at different exon boundaries -> VEP's call is kept.
    from acmg_classifier.local_db.vep_runner import hgvs_splice_correction
    assert hgvs_splice_correction(CT.SPLICE_DONOR, "c.377+53_1059+87del") == CT.SPLICE_DONOR
    assert hgvs_splice_correction(CT.SPLICE_DONOR, "c.1678+3_1678+6del") == CT.SPLICE_REGION
