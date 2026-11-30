"""NF1 (Neurofibromatosis and Schwannomatosis VCEP, GN109 v1.0, Released
2026-11-19).

The VCEP numbers exons, c. and codons on NM_000267.3 (isoform 1). HUVar
evaluates on the MANE Select NM_001042492.3 (isoform 2), which carries the extra
exon 31 [legacy 23a] (c.4111_4173, codons 1371-1391): isoform-1 c. > 4110 is +63,
codons > 1370 are +21 and exons > 30 are +1 on MANE.
"""
import csv
from pathlib import Path
from unittest.mock import MagicMock

import pytest

from acmg_classifier.models.annotation import (
    AnnotationData, ConsequenceInfo, GnomADData, RevelData, SpliceScore,
)
from acmg_classifier.models.enums import (
    Assembly, ConsequenceType as CT, CriterionStrength as S, InSilicoTool,
)
from acmg_classifier.models.variant import VariantRecord

ROOT = Path(__file__).resolve().parents[2]
SHARED = ROOT / "resources" / "shared"
TX = "NM_001042492.3"


def _pc(cq, hgvs_c=None, pos=None, hgvs_p=None, intron=None, aa=None, dist=None, end=None):
    return ConsequenceInfo(
        transcript_id=TX, gene_id="E", gene_symbol="NF1", consequence=cq,
        biotype="protein_coding", is_mane_select=True,
        hgvs_c=f"{TX}:{hgvs_c}" if hgvs_c else None,
        hgvs_p=f"NP_1:{hgvs_p}" if hgvs_p else None, protein_position=pos,
        protein_end=end if end is not None else pos, intron=intron, amino_acids=aa,
        intron_distance_from_splice=dist)


def _ann(pc, splice=None, gain=None, loss=None, revel=None):
    sp = None
    if splice is not None:
        sp = SpliceScore(tool="spliceai", max_delta=splice, is_available=True,
                         gain_max=gain, loss_max=loss)
    return AnnotationData(gnomad=GnomADData(), consequences=[pc], splice=sp,
                          revel=RevelData(score=revel) if revel is not None else None)


def _vp(pc):
    from acmg_classifier.pvs1.vcep_pvs1 import evaluate_vcep_pvs1
    from acmg_classifier.pvs1.vcep_pvs1_exons import SpliceExonOverrides
    return evaluate_vcep_pvs1(pc, SpliceExonOverrides(SHARED / "vcep_pvs1_splice_exons.tsv"))[0]


# ---------------------------------------------------------------- tables ----

def test_disease_prevalence_row():
    with (SHARED / "disease_prevalence.tsv").open(encoding="utf-8") as fh:
        rows = {r["gene_symbol"]: r for r in csv.DictReader(fh, delimiter="\t")}
    r = rows["NF1"]
    assert (r["inheritance"], r["ba1_threshold"], r["bs1_threshold"], r["bs1_strength"],
            r["pm2_threshold"]) == ("AD", "0.0002", "0.00002", "Strong", "0")
    assert (r["pm4"], r["pp2"], r["bp1"], r["bp3"], r["bs2"]) == (
        "not_applicable",) * 5
    assert (r["revel_pp3_supporting"], r["revel_bp4_supporting"]) == ("0.641", "0.248")
    assert (r["bp4_splice_cutoff"], r["bp7_splice_cutoff"], r["bp7_intronic"]) == (
        "0.179", "0.179", "donor:8,acceptor:-22")


def test_ps3_not_applicable():
    from acmg_classifier.criteria.pathogenic import ps3
    assert "NF1" in ps3._PS3_NOT_APPLICABLE


# ------------------------------------------------------------------ PVS1 ----

@pytest.mark.parametrize("cq, hgvs_c, hgvs_p, pos, intron, expected", [
    # NMD: last NMD nucleotide c.8264 (NM_000267.3) = c.8327 (MANE)
    (CT.STOP_GAINED, "c.1381C>T", "p.Arg461Ter", 461, None, S.VERY_STRONG),
    (CT.STOP_GAINED, "c.8308C>T", "p.Gln2770Ter", 2770, None, S.VERY_STRONG),
    (CT.STOP_GAINED, "c.8368C>T", "p.Gln2790Ter", 2790, None, S.MODERATE),
    (CT.FRAMESHIFT, "c.8500del", "p.Leu2834TrpfsTer3", 2834, None, S.MODERATE),     # last exon
    (CT.START_LOST, "c.1A>G", None, 1, None, S.VERY_STRONG),
    # exon 23a (MANE codons 1371-1391) is absent from NM_000267.3 -> N/A
    (CT.STOP_GAINED, "c.4111C>T", "p.Arg1371Ter", 1371, None, S.NOT_MET),
    (CT.FRAMESHIFT, "c.4170del", "p.Leu1391PhefsTer5", 1391, None, S.NOT_MET),
    (CT.STOP_GAINED, "c.4174C>T", "p.Gln1392Ter", 1392, None, S.VERY_STRONG),
    (CT.STOP_GAINED, "c.4108C>T", "p.Gln1370Ter", 1370, None, S.VERY_STRONG),
    # canonical splice by skipped MANE exon
    (CT.SPLICE_DONOR, "c.1527+1G>A", None, None, "13/57", S.VERY_STRONG),   # critical in-frame
    (CT.SPLICE_DONOR, "c.1721+1G>A", None, None, "15/57", S.VERY_STRONG),   # out of frame
    (CT.SPLICE_DONOR, "c.2001+1G>A", None, None, "17/57", S.MODERATE),      # exon 17
    (CT.SPLICE_ACCEPTOR, "c.4111-1G>A", None, None, "30/57", S.NOT_MET),    # exon 23a
    (CT.SPLICE_DONOR, "c.4173+2T>C", None, None, "31/57", S.NOT_MET),       # exon 23a
    (CT.SPLICE_DONOR, "c.4332+1G>A", None, None, "32/57", S.VERY_STRONG),   # iso1 exon 31
    (CT.SPLICE_DONOR, "c.7738+1G>A", None, None, "52/57", S.MODERATE),      # iso1 exon 51
    (CT.SPLICE_ACCEPTOR, "c.8378-2A>G", None, None, "57/57", S.MODERATE),   # iso1 exon 57
])
def test_nf1_pvs1(cq, hgvs_c, hgvs_p, pos, intron, expected):
    assert _vp(_pc(cq, hgvs_c, pos, hgvs_p, intron=intron)) == expected


# ------------------------------------------------------------------- PM1 ----

def test_pm1_table():
    from acmg_classifier.criteria.pm1_hotspots import PM1Hotspots
    h = PM1Hotspots(SHARED / "pm1_hotspots.tsv")
    for pos in (844, 848, 1149, 1276, 1444, 1830):        # Lys1423 / Arg1809 on MANE
        assert h.lookup("NF1", pos, "P") == S.STRONG, pos
    for pos in (1170, 1218, 1235, 1370, 1392, 1472, 1531, 1591):
        assert h.lookup("NF1", pos, "P") == S.MODERATE, pos
    for pos in (843, 1219, 1234, 1380, 1473, 1530, 1592, 1809):  # 1371-1391 = exon 23a
        assert h.lookup("NF1", pos, "P") is None, pos


def _pm1(cq, pos, end=None):
    from acmg_classifier.criteria.pathogenic.pm1 import PM1Evaluator
    cfg = MagicMock()
    cfg.pm1_hotspots_tsv = SHARED / "pm1_hotspots.tsv"
    pc = _pc(cq, pos=pos, end=end, aa="R/W" if cq == CT.MISSENSE else "RK/R")
    return PM1Evaluator(cfg).evaluate(MagicMock(), _ann(pc))


def test_pm1_missense():
    assert _pm1(CT.MISSENSE, 1830).strength == S.STRONG
    assert _pm1(CT.MISSENSE, 1300).strength == S.MODERATE
    assert not _pm1(CT.MISSENSE, 600).triggered


def test_pm1_inframe_indels():
    assert _pm1(CT.INFRAME_DELETION, 1300).strength == S.STRONG       # GRD
    assert _pm1(CT.INFRAME_INSERTION, 1560).strength == S.STRONG      # SPRED1 domain
    assert _pm1(CT.INFRAME_DELETION, 1146, 1150).strength == S.STRONG  # spans Met1149
    r = _pm1(CT.INFRAME_DELETION, 600)
    assert r.strength == S.MODERATE and "outside" in r.evidence


# ------------------------------------------------------------------- PM5 ----

def test_pm5_tiers():
    from acmg_classifier.criteria.comparator_tiers import PM5_RULES, tier_strength
    assert tier_strength(PM5_RULES["NF1"], 1, 0)[0] == S.MODERATE
    assert tier_strength(PM5_RULES["NF1"], 0, 1)[0] == S.SUPPORTING


# -------------------------------------------------------------- PP3 / BP ----

def _cfg():
    cfg = MagicMock()
    cfg.disease_prevalence_tsv = SHARED / "disease_prevalence.tsv"
    cfg.insilico_tool = InSilicoTool.REVEL
    cfg.use_cadd = False
    cfg.use_bayesdel = False
    cfg.tp53_codes_tsv = SHARED / "tp53_pp3_bp4_codes.tsv"
    cfg.bp7_phylop_max = 2.0
    return cfg


_SNV = VariantRecord(chrom="chr17", pos=31200000, ref="A", alt="G", assembly=Assembly.GRCH38)


def _pp3(pc, **kw):
    from acmg_classifier.criteria.pathogenic.pp3 import PP3Evaluator
    return PP3Evaluator(_cfg()).evaluate(_SNV, _ann(pc, **kw))


@pytest.mark.parametrize("splice, gain, loss, met", [
    (0.60, 0.60, 0.0, True),     # any delta >= 0.6
    (0.59, 0.59, 0.0, False),
    (0.45, 0.45, 0.42, True),    # gain >= 0.4 and loss >= 0.4
    (0.45, 0.45, 0.39, False),
    (0.50, None, None, False),   # deltas unknown: only the 0.6 arm
])
def test_pp3_splice_rule(splice, gain, loss, met):
    pc = _pc(CT.INTRON, "c.1000+30A>G", dist=30)
    r = _pp3(pc, splice=splice, gain=gain, loss=loss)
    assert r.triggered is met
    if met:
        assert r.strength == S.SUPPORTING


def test_pp3_missense_splice_and_revel():
    pc = _pc(CT.MISSENSE, "c.1000A>G", 334, "p.Lys334Glu", aa="K/E")
    assert _pp3(pc, revel=0.641, splice=0.0).triggered
    assert not _pp3(pc, revel=0.64, splice=0.0).triggered
    r = _pp3(pc, revel=0.1, splice=0.45, gain=0.45, loss=0.41)
    assert r.triggered and "gain" in r.evidence


def _bp(evaluator, pc, splice):
    cfg = _cfg()
    ev = evaluator(cfg)
    if hasattr(ev, "_phylop"):
        ev._phylop = MagicMock(is_available=lambda: False)
    return ev.evaluate(_SNV, _ann(pc, splice=splice))


def test_bp4_bp7_splice_cutoff():
    from acmg_classifier.criteria.benign.bp4 import BP4Evaluator
    from acmg_classifier.criteria.benign.bp7 import BP7Evaluator
    syn = _pc(CT.SYNONYMOUS, "c.1002C>G", 334, aa="T")
    assert _bp(BP7Evaluator, syn, 0.17).triggered
    assert not _bp(BP7Evaluator, syn, 0.18).triggered
    deep = _pc(CT.INTRON, "c.1000+30A>G", dist=30)
    assert _bp(BP4Evaluator, deep, 0.17).triggered
    assert not _bp(BP4Evaluator, deep, 0.18).triggered
    assert not _bp(BP7Evaluator, _pc(CT.INTRON, "c.1000+7A>G", dist=7), 0.0).triggered
    assert _bp(BP7Evaluator, _pc(CT.INTRON, "c.1000+8A>G", dist=8), 0.0).triggered
    assert not _bp(BP7Evaluator, _pc(CT.INTRON, "c.1001-21A>G", dist=-21), 0.0).triggered
    assert _bp(BP7Evaluator, _pc(CT.INTRON, "c.1001-22A>G", dist=-22), 0.0).triggered


# ---------------------------------------------------- SpliceAI gain / loss --

def test_spliceai_gain_loss_parsers():
    from acmg_classifier.local_db.splice.openspliceai_predictor import _extract_gain_loss
    from acmg_classifier.local_db.splice.spliceai_predictor import _extract_spliceai_gain_loss
    info = "X=1;SpliceAI=G|NF1|0.10|0.45|0.42|0.05|1|2|3|4"
    assert _extract_spliceai_gain_loss(info) == (0.42, 0.45)
    assert _extract_spliceai_gain_loss("X=1") == (None, None)
    info = "OpenSpliceAI=G|NF1|0.5|0.0|0.0|0.0|1|2|3|4,G|NF1|0.3|0.4|0.1|0.1|1|2|3|4"
    assert _extract_gain_loss(info) == (0.3, 0.4)
