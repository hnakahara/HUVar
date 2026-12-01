"""Fixes from the eRepo discordance review (revel_manual, hg38, 2026-12-01):
A-03 BP4 for non-coding variants, A-05 splice-site indels read from the HGVS
position, A-07 RUNX1 v3.1 PVS1 decision tree, A-08 / A-09 BRCA1 exons 8(9)-9(10),
A-11 SERPINC1 BA1 exclusion, A-12 eRepo PS1 comparators."""
import csv
from pathlib import Path
from unittest.mock import MagicMock

import pytest

from acmg_classifier.models.annotation import (
    AnnotationData, ConsequenceInfo, GnomADData, SpliceScore,
)
from acmg_classifier.models.enums import ConsequenceType as CT, CriterionStrength as S
from acmg_classifier.models.variant import VariantRecord

ROOT = Path(__file__).resolve().parents[2]
SHARED = ROOT / "resources" / "shared"
TX = {"RUNX1": "NM_001754.5", "BRCA1": "NM_007294.4", "ABCD1": "NM_000033.4",
      "GAA": "NM_000152.5", "SGCA": "NM_000023.4", "KCNQ1": "NM_000218.3",
      "ACADVL": "NM_000018.4"}


def _pc(gene, cq, hgvs_c=None, pos=None, hgvs_p=None, intron=None, dist=None):
    tx = TX[gene]
    return ConsequenceInfo(
        transcript_id=tx, gene_id="E", gene_symbol=gene, consequence=cq,
        biotype="protein_coding", is_mane_select=True,
        hgvs_c=f"{tx}:{hgvs_c}" if hgvs_c else None,
        hgvs_p=f"NP_1:{hgvs_p}" if hgvs_p else None, protein_position=pos,
        protein_end=pos, intron=intron, intron_distance_from_splice=dist)


def _vp(pc):
    from acmg_classifier.pvs1.vcep_pvs1 import evaluate_vcep_pvs1
    from acmg_classifier.pvs1.vcep_pvs1_exons import SpliceExonOverrides
    r = evaluate_vcep_pvs1(pc, SpliceExonOverrides(SHARED / "vcep_pvs1_splice_exons.tsv"))
    return None if r is None else r[0]


# ------------------------------------------------ A-07 RUNX1 decision tree --

@pytest.mark.parametrize("cq, hgvs_c, hgvs_p, pos, expected", [
    # c.1-c.97: exons absent from isoforms a / b -> N/A
    (CT.STOP_GAINED, "c.26C>A", "p.Ser9Ter", 9, S.NOT_MET),
    (CT.STOP_GAINED, "c.63C>A", "p.Tyr21Ter", 21, S.NOT_MET),
    (CT.FRAMESHIFT, "c.7del", "p.Ile3SerfsTer5", 3, S.NOT_MET),
    (CT.FRAMESHIFT, "c.45dup", "p.Ser16GlnfsTer4", 16, S.NOT_MET),
    (CT.FRAMESHIFT, "c.-9_14dup", "p.Ala5MetfsTer9", 1, S.NOT_MET),
    # nonsense: c.98-c.916 PVS1, c.917-c.1440 Strong
    (CT.STOP_GAINED, "c.98C>T", "p.Gln33Ter", 33, S.VERY_STRONG),
    (CT.STOP_GAINED, "c.916C>T", "p.Gln306Ter", 306, S.VERY_STRONG),
    (CT.STOP_GAINED, "c.919C>T", "p.Gln307Ter", 307, S.STRONG),
    # frameshift (-1): c.98-c.758 PVS1, c.759- Strong
    (CT.FRAMESHIFT, "c.758del", "p.Pro253LeufsTer9", 253, S.VERY_STRONG),
    (CT.FRAMESHIFT, "c.759del", "p.Pro254LeufsTer8", 254, S.STRONG),
    # frameshift (+1): c.98-c.779 PVS1, c.780- Strong
    (CT.FRAMESHIFT, "c.779dup", "p.Ser261GlnfsTer4", 261, S.VERY_STRONG),
    (CT.FRAMESHIFT, "c.780dup", "p.Ser261TrpfsTer4", 261, S.STRONG),
])
def test_runx1_snv_tree(cq, hgvs_c, hgvs_p, pos, expected):
    assert _vp(_pc("RUNX1", cq, hgvs_c, pos, hgvs_p)) == expected


@pytest.mark.parametrize("cq, hgvs_c, expected", [
    (CT.SPLICE_ACCEPTOR, "c.98-2A>G", S.VERY_STRONG),   # exon 4 skip, all isoforms
    (CT.SPLICE_ACCEPTOR, "c.-59-1G>A", S.NOT_MET),      # start-codon exon of isoform c
    (CT.SPLICE_DONOR, "c.58+1G>A", S.NOT_MET),
    (CT.SPLICE_DONOR, "c.97+2T>C", S.NOT_MET),
    (CT.SPLICE_DONOR, "c.351+1G>A", S.VERY_STRONG),
    (CT.SPLICE_ACCEPTOR, "c.509-1G>A", S.STRONG),
])
def test_runx1_splicing_table(cq, hgvs_c, expected):
    assert _vp(_pc("RUNX1", cq, hgvs_c)) == expected


# ---------------------------------------- A-05 splice indels (HGVS position) --

@pytest.mark.parametrize("hgvs, cq, expected", [
    ("c.138+2dup", CT.SPLICE_DONOR, CT.SPLICE_REGION),          # GT -> GTT
    ("c.1678+3_1678+6del", CT.SPLICE_DONOR, CT.SPLICE_REGION),
    ("c.604+3_604+6dup", CT.FRAMESHIFT, CT.SPLICE_REGION),
    ("c.98-20_98-18del", CT.SPLICE_ACCEPTOR, CT.INTRON),
    ("c.123+2_123+3insA", CT.SPLICE_DONOR, CT.SPLICE_REGION),
    ("c.351+1_351+2dup", CT.SPLICE_DONOR, CT.SPLICE_DONOR),     # names +1/+2: kept
    ("c.670+1del", CT.SPLICE_DONOR, CT.SPLICE_DONOR),
    ("c.672_681+23del", CT.SPLICE_DONOR, CT.SPLICE_DONOR),
    ("c.98-2A>G", CT.SPLICE_ACCEPTOR, CT.SPLICE_ACCEPTOR),
    ("c.100del", CT.FRAMESHIFT, CT.FRAMESHIFT),
])
def test_hgvs_splice_correction(hgvs, cq, expected):
    from acmg_classifier.local_db.vep_runner import hgvs_splice_correction
    assert hgvs_splice_correction(cq, f"NM_1.1:{hgvs}") == expected


def test_vep_parse_applies_correction():
    from acmg_classifier.local_db.vep_runner import _parse_transcript
    ci = _parse_transcript({"transcript_id": "NM_000018.4", "gene_symbol": "ACADVL",
                            "consequence_terms": ["splice_donor_variant", "intron_variant"],
                            "hgvsc": "NM_000018.4:c.138+2dup"})
    assert ci.consequence == CT.SPLICE_REGION


# ------------------------------------------- A-08 / A-09 BRCA1 exons 8-9 ----

@pytest.mark.parametrize("cq, hgvs_c, hgvs_p, pos, expected", [
    (CT.FRAMESHIFT, "c.668del", "p.Gly223AlafsTer11", 223, S.NOT_MET),   # PTC codon 233
    (CT.FRAMESHIFT, "c.668dup", "p.Ser224LysfsTer4", 223, S.NOT_MET),
    (CT.FRAMESHIFT, "c.615_622dup", "p.Ser208LeufsTer29", 208, S.NOT_MET),
    (CT.FRAMESHIFT, "c.626del", "p.Leu209ProfsTer25", 209, S.NOT_MET),
    (CT.STOP_GAINED, "c.547C>T", "p.Gln183Ter", 183, S.VERY_STRONG),      # exon 7(8)
    (CT.FRAMESHIFT, "c.680del", "p.Asn227IlefsTer6", 227, S.VERY_STRONG),  # exon 10(11)
    (CT.SPLICE_DONOR, "c.670+1del", None, None, S.NOT_MET),
    (CT.SPLICE_ACCEPTOR, "c.594-1G>A", None, None, S.NOT_MET),
    (CT.SPLICE_ACCEPTOR, "c.671-2A>G", None, None, S.MODERATE),
])
def test_brca1_exon8_9_rescue(cq, hgvs_c, hgvs_p, pos, expected):
    assert _vp(_pc("BRCA1", cq, hgvs_c, pos, hgvs_p)) == expected


def test_brca1_pm5_ptc_exon8_9():
    from acmg_classifier.criteria.pm5_ptc import evaluate_pm5_ptc
    pc = _pc("BRCA1", CT.FRAMESHIFT, "c.668del", 223, "p.Gly223AlafsTer11")
    ann = AnnotationData(gnomad=GnomADData(), consequences=[pc])
    assert evaluate_pm5_ptc(pc, ann)[0] == S.NOT_MET
    pc = _pc("BRCA1", CT.FRAMESHIFT, "c.680del", 227, "p.Asn227IlefsTer6")
    ann = AnnotationData(gnomad=GnomADData(), consequences=[pc])
    assert evaluate_pm5_ptc(pc, ann)[0] == S.STRONG


# ------------------------------------------------- A-03 BP4 for UTR ---------

def _bp4(gene, cq, hgvs, splice=0.0, dist=None):
    from acmg_classifier.criteria.benign.bp4 import BP4Evaluator
    from acmg_classifier.models.enums import Assembly, InSilicoTool
    cfg = MagicMock()
    cfg.disease_prevalence_tsv = SHARED / "disease_prevalence.tsv"
    cfg.insilico_tool = InSilicoTool.REVEL
    cfg.use_cadd = False
    cfg.use_bayesdel = False
    cfg.tp53_codes_tsv = SHARED / "tp53_pp3_bp4_codes.tsv"
    ann = AnnotationData(gnomad=GnomADData(), consequences=[_pc(gene, cq, hgvs, dist=dist)],
                         splice=SpliceScore(tool="spliceai", max_delta=splice, is_available=True))
    v = VariantRecord(chrom="chr1", pos=1, ref="A", alt="G", assembly=Assembly.GRCH38)
    return BP4Evaluator(cfg).evaluate(v, ann)


def test_bp4_noncoding_genes():
    assert _bp4("RUNX1", CT.THREE_PRIME_UTR, "c.*1213C>G").triggered
    assert _bp4("RUNX1", CT.FIVE_PRIME_UTR, "c.-19G>A").triggered
    assert _bp4("RUNX1", CT.INTRON, "c.-59-5C>T", dist=-5).triggered       # 5'UTR intron
    assert not _bp4("RUNX1", CT.THREE_PRIME_UTR, "c.*1213C>G", splice=0.3).triggered
    assert _bp4("SGCA", CT.THREE_PRIME_UTR, "c.*227G>A").triggered
    r = _bp4("ABCD1", CT.THREE_PRIME_UTR, "c.*20G>A")                       # "not for UTR"
    assert not r.triggered and "Consequence not applicable" in r.evidence
    assert not _bp4("GAA", CT.INTRON, "c.-32-13T>G", dist=-13).triggered    # 5'UTR intron


# --------------------------------------------- A-11 SERPINC1 BA1 exclusion --

def test_serpinc1_ba1_exclude():
    with (SHARED / "disease_prevalence.tsv").open(encoding="utf-8") as fh:
        row = {r["gene_symbol"]: r for r in csv.DictReader(fh, delimiter="\t")}["SERPINC1"]
    assert "p.Thr147Ala" in row["ba1_exclude"] and "p.Val30Glu" in row["ba1_exclude"]
    assert row["ba1_exclude"] == row["bs1_exclude"]
    from acmg_classifier.criteria.allele_frequency import variant_listed
    assert variant_listed(row["ba1_exclude"], "NM_000488.4:c.439A>G", "NP_000479.1:p.Thr147Ala")


# --------------------------------------------- A-12 eRepo PS1 comparators ---

def test_erepo_same_aa_comparators():
    from acmg_classifier.criteria.vcep_comparators import erepo_same_aa_comparators
    hits = erepo_same_aa_comparators("PAX6", "NP_1:p.Gly409Arg", "GRCh38",
                                     exclude="chr11:31790710:C:G")
    assert [h.hgvs_c for h in hits] == ["c.1225G>A"]          # LP + VUS records, no benign
    assert hits[0].clinical_significance == "Likely pathogenic"
    assert hits[0].variation_id.startswith("eRepo:")
    hits = erepo_same_aa_comparators("GCK", "p.Trp167Arg", "GRCh38", exclude="7:44150049:A:T")
    assert [h.hgvs_c for h in hits] == ["c.499T>C"]
    assert erepo_same_aa_comparators("PAX6", "p.Gly409Arg", "GRCh38",
                                     exclude="chr11:31790710:C:T")[0].hgvs_c == "c.1225G>C"
    assert erepo_same_aa_comparators("PAX6", "p.Gly409Ter", "GRCh38") == []
