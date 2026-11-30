"""VCEP specifications Released after the 2026-06-05 snapshot: CEP290 (GN226),
GFAP (GN157), PAX6 (GN162), DDX41 (GN159), DNAH5 (GN134), DDC (GN163)."""
import csv
from pathlib import Path
from unittest.mock import MagicMock

import pytest

from acmg_classifier.models.annotation import AnnotationData, ConsequenceInfo, GnomADData, SpliceScore
from acmg_classifier.models.criteria import CriteriaResult
from acmg_classifier.models.enums import ACMGCriterion as C, ConsequenceType as CT
from acmg_classifier.models.enums import CriterionStrength as S

ROOT = Path(__file__).resolve().parents[2]
SHARED = ROOT / "resources" / "shared"
TX = {"CEP290": "NM_025114.4", "DNAH5": "NM_001369.3", "DDX41": "NM_016222.4",
      "PAX6": "NM_001368894.2", "GFAP": "NM_002055.5", "DDC": "NM_001082971.2"}
NEW = tuple(TX)


def _pc(gene, cq, hgvs_c=None, pos=None, hgvs_p=None, intron=None, aa=None, dist=None, end=None):
    tx = TX[gene]
    return ConsequenceInfo(
        transcript_id=tx, gene_id="E", gene_symbol=gene, consequence=cq,
        biotype="protein_coding", is_mane_select=True,
        hgvs_c=f"{tx}:{hgvs_c}" if hgvs_c else None,
        hgvs_p=f"NP_1:{hgvs_p}" if hgvs_p else None, protein_position=pos,
        protein_end=end if end is not None else pos, intron=intron, amino_acids=aa,
        intron_distance_from_splice=dist)


def _ann(pc, splice=None, **kw):
    if splice is not None:
        kw["splice"] = SpliceScore(tool="spliceai", max_delta=splice, is_available=True)
    return AnnotationData(gnomad=kw.pop("gnomad", GnomADData()), consequences=[pc], **kw)


def _rows():
    with (SHARED / "disease_prevalence.tsv").open(encoding="utf-8") as fh:
        return {r["gene_symbol"]: r for r in csv.DictReader(fh, delimiter="\t")}


# ---------------------------------------------------------------- tables ----

def test_disease_prevalence_rows():
    rows = _rows()
    for g in NEW:
        assert g in rows, g
    r = rows["CEP290"]
    assert (r["inheritance"], r["ba1_threshold"], r["bs1_threshold"], r["pm2_threshold"],
            r["pm2_basis"], r["bs2_strength"]) == ("AR", "0.016", "0.0016", "0.0006", "global",
                                                    "Strong:6,Supporting:3")
    r = rows["GFAP"]
    assert (r["pvs1"], r["pp3_scope"], r["bp4_scope"], r["ba1_threshold"], r["bs1_threshold"],
            r["pm2_threshold"], r["bs2_count"], r["bs2_hom_only"]) == (
        "not_applicable", "not_applicable", "not_applicable", "0.0001", "0.00001", "0", "1", "1")
    r = rows["PAX6"]
    assert (r["bs2"], r["pm2_threshold"], r["revel_pp3_moderate"], r["revel_pp3_supporting"],
            r["revel_bp4_supporting"], r["bp4_missense_splice_max"]) == (
        "not_applicable", "0.000001", "0.9", "0.7", "0.29", "0.1")
    r = rows["DDX41"]
    assert (r["af_basis"], r["ba1_threshold"], r["bs1_threshold"], r["pm2_threshold"],
            r["pm2_min_depth"], r["bs2"], r["pm5_max"]) == (
        "popmax", "0.0274", "0.00274", "0", "20", "not_applicable", "Strong")
    r = rows["DNAH5"]
    assert (r["ba1_threshold"], r["bs1_threshold"], r["pm2_threshold"], r["pm2_basis"],
            r["bs2_strength"], r["revel_pp3_strong"], r["revel_bp4_strong"]) == (
        "0.006", "0.0006", "0.00006", "global", "Strong:3", "0.932", "0.016")
    r = rows["DDC"]
    assert (r["af_basis"], r["ba1_threshold"], r["bs1_threshold"], r["pm2_threshold"],
            r["pm2_zygosity"], r["bs2"], r["bp4_scope"], r["revel_pp3_supporting"]) == (
        "popmax", "0.004", "0.002", "0.0002", "hom:0", "not_applicable", "no_missense", "0.55")


def test_min_grpmax_alleles():
    from acmg_classifier.criteria.allele_frequency import min_alleles_block
    gd = GnomADData(ac_grpmax=4, an_grpmax=5000)
    assert "5" in min_alleles_block("DDX41", gd)
    assert min_alleles_block("DDX41", GnomADData(ac_grpmax=5, an_grpmax=5000)) == ""
    assert "2000" in min_alleles_block("DDC", GnomADData(ac_grpmax=10, an_grpmax=1500))


def test_comparator_rules_rows():
    with (SHARED / "vcep_comparator_rules.tsv").open(encoding="utf-8") as fh:
        rules = {(r["gene"], r["criterion"]): r for r in csv.DictReader(fh, delimiter="\t")}
    for key in [("CEP290", "PS1"), ("CEP290", "PM5"), ("DDX41", "PS1"), ("DDX41", "PM5"),
                ("DNAH5", "PS1"), ("GFAP", "PS1"), ("PAX6", "PM5"), ("DDC", "PS1")]:
        assert key in rules
    assert rules[("DNAH5", "PM5")]["exclude_codes"] == "PM5"
    assert rules[("DDC", "PS1")]["exclude_codes"] == "PS1"


# ------------------------------------------------------------------ PVS1 ----

@pytest.mark.parametrize("cq, pos, expected", [
    (CT.STOP_GAINED, 2, S.VERY_STRONG), (CT.FRAMESHIFT, 2448, S.VERY_STRONG),
    (CT.STOP_GAINED, 2449, S.STRONG), (CT.FRAMESHIFT, 2454, S.STRONG),
    (CT.STOP_GAINED, 2455, S.MODERATE), (CT.STOP_GAINED, 2470, S.MODERATE),
])
def test_cep290_pvs1_bands(cq, pos, expected):
    from acmg_classifier.pvs1.vcep_pvs1 import evaluate_vcep_pvs1
    assert evaluate_vcep_pvs1(_pc("CEP290", cq, pos=pos))[0] == expected


def test_cep290_pvs1_start_and_splice():
    from acmg_classifier.pvs1.vcep_pvs1 import evaluate_vcep_pvs1
    assert evaluate_vcep_pvs1(_pc("CEP290", CT.START_LOST, "c.1A>G", 1))[0] == S.VERY_STRONG
    assert evaluate_vcep_pvs1(_pc("CEP290", CT.SPLICE_DONOR, "c.180+1G>A",
                                  intron="3/53"))[0] == S.VERY_STRONG


@pytest.mark.parametrize("cq, pos, expected", [
    (CT.STOP_GAINED, 2, S.VERY_STRONG), (CT.STOP_GAINED, 4557, S.VERY_STRONG),
    (CT.FRAMESHIFT, 4558, S.MODERATE), (CT.STOP_GAINED, 4600, S.MODERATE),
])
def test_dnah5_pvs1_bands(cq, pos, expected):
    from acmg_classifier.pvs1.vcep_pvs1 import evaluate_vcep_pvs1
    assert evaluate_vcep_pvs1(_pc("DNAH5", cq, pos=pos))[0] == expected


@pytest.mark.parametrize("cq, hgvs, intron, expected", [
    (CT.SPLICE_DONOR, "c.192+1G>A", "2/78", S.MODERATE),     # skips in-frame exon 2
    (CT.SPLICE_ACCEPTOR, "c.58-2A>G", "1/78", S.MODERATE),   # skips exon 2
    (CT.SPLICE_DONOR, "c.277+1G>A", "3/78", S.VERY_STRONG),  # exon 3: frameshift
    (CT.SPLICE_ACCEPTOR, "c.13724-1G>A", "78/78", S.VERY_STRONG),  # exon 79
])
def test_dnah5_pvs1_splice_exons(cq, hgvs, intron, expected):
    from acmg_classifier.pvs1.vcep_pvs1 import evaluate_vcep_pvs1
    from acmg_classifier.pvs1.vcep_pvs1_exons import SpliceExonOverrides
    ov = SpliceExonOverrides(SHARED / "vcep_pvs1_splice_exons.tsv")
    assert evaluate_vcep_pvs1(_pc("DNAH5", cq, hgvs, intron=intron), ov)[0] == expected


def test_dnah5_splice_pvs1_needs_spliceai():
    from acmg_classifier.criteria.pathogenic.pvs1 import _splice_prediction_block
    pc = _pc("DNAH5", CT.SPLICE_DONOR, "c.277+1G>A", intron="3/78")
    assert _splice_prediction_block(pc, _ann(pc, splice=0.25)) is None
    assert "0.2" in _splice_prediction_block(pc, _ann(pc, splice=0.12))
    assert "no splice prediction" in _splice_prediction_block(pc, _ann(pc))
    cep = _pc("CEP290", CT.SPLICE_DONOR, "c.180+1G>A", intron="3/53")
    assert _splice_prediction_block(cep, _ann(cep, splice=0.0)) is None


@pytest.mark.parametrize("cq, hgvs_c, hgvs_p, pos, expected", [
    (CT.STOP_GAINED, "c.598C>T", "p.Arg200Ter", 200, S.VERY_STRONG),             # NMD
    (CT.FRAMESHIFT, "c.1700del", "p.Ala567ValfsTer20", 567, S.VERY_STRONG),      # -1: NSD
    (CT.FRAMESHIFT, "c.1700dup", "p.Ala567GlyfsTer20", 567, S.MODERATE),         # +1: 10% rule
    (CT.FRAMESHIFT, "c.1800dup", "p.Leu601ProfsTer?", 601, S.VERY_STRONG),       # no stop
    (CT.STOP_GAINED, "c.1780C>T", "p.Gln594Ter", 594, S.MODERATE),               # last exon
])
def test_ddx41_pvs1(cq, hgvs_c, hgvs_p, pos, expected):
    from acmg_classifier.pvs1.vcep_pvs1 import evaluate_vcep_pvs1
    pc = _pc("DDX41", cq, hgvs_c, pos, hgvs_p, )
    pc = pc.model_copy(update={"exon": "16/17" if pos < 578 else "17/17"})
    assert evaluate_vcep_pvs1(pc)[0] == expected


def test_ddx41_pm5_ptc():
    from acmg_classifier.criteria.pm5_ptc import evaluate_pm5_ptc
    nmd = _pc("DDX41", CT.STOP_GAINED, "c.598C>T", 200, "p.Arg200Ter")
    assert evaluate_pm5_ptc(nmd, _ann(nmd))[0] == S.SUPPORTING
    nsd = _pc("DDX41", CT.FRAMESHIFT, "c.1700del", 567, "p.Ala567ValfsTer20")
    assert evaluate_pm5_ptc(nsd, _ann(nsd))[0] == S.SUPPORTING
    esc = _pc("DDX41", CT.STOP_GAINED, "c.1780C>T", 594, "p.Gln594Ter")
    assert evaluate_pm5_ptc(esc, _ann(esc))[0] == S.NOT_MET


# ------------------------------------------------------------- PM1 / PM4 ----

def test_pm1_hotspots():
    from acmg_classifier.criteria.pm1_hotspots import PM1Hotspots
    h = PM1Hotspots(SHARED / "pm1_hotspots.tsv")
    assert h.lookup("GFAP", 59, "P") == S.MODERATE and h.lookup("GFAP", 89, "P") is None
    assert h.lookup("PAX6", 4, "P") == S.MODERATE and h.lookup("PAX6", 143, "P") == S.MODERATE
    assert h.lookup("PAX6", 226, "P") == S.MODERATE and h.lookup("PAX6", 200, "P") is None
    assert h.lookup("DNAH5", 1980, "P") == S.MODERATE
    assert h.lookup("DNAH5", 3785, "P") == S.SUPPORTING and h.lookup("DNAH5", 1982, "P") is None
    assert h.lookup("DDC", 148, "P") == S.MODERATE and h.lookup("DDC", 192, "P") == S.MODERATE
    assert h.lookup("DDC", 193, "P") is None
    assert h.is_not_applicable("CEP290") and h.is_not_applicable("DDX41")


def _pm1(gene, cq, pos):
    from acmg_classifier.criteria.pathogenic.pm1 import PM1Evaluator
    cfg = MagicMock()
    cfg.pm1_hotspots_tsv = SHARED / "pm1_hotspots.tsv"
    ev = PM1Evaluator(cfg)
    pc = _pc(gene, cq, pos=pos, aa="G/V" if cq == CT.MISSENSE else "GA/G")
    return ev.evaluate(MagicMock(), _ann(pc))


def test_pm1_indels():
    assert _pm1("GFAP", CT.INFRAME_DELETION, 70).strength == S.MODERATE
    assert _pm1("DNAH5", CT.INFRAME_DELETION, 1980).strength == S.MODERATE
    assert not _pm1("DNAH5", CT.INFRAME_DELETION, 3785).triggered
    assert _pm1("DNAH5", CT.MISSENSE, 3785).strength == S.SUPPORTING
    assert not _pm1("PAX6", CT.INFRAME_DELETION, 50).triggered


def test_pax6_pm1_excluded_by_pm5_and_bs1():
    from acmg_classifier.criteria.pm1_hotspots import PM1_CO_REQUIREMENTS
    assert PM1_CO_REQUIREMENTS["PAX6"] == ((), ("BS1", "PM5"))


def test_pm4_regions():
    from acmg_classifier.criteria.pm4_regions import PM4Regions
    r = PM4Regions(SHARED / "pm4_regions.tsv")
    assert r.has_gene("DDX41") and r.has_gene("DNAH5") and r.has_gene("CEP290")
    rules = r._by_gene
    assert rules["DDX41"].region_default == "not_met" and rules["DDX41"].stoploss == S.MODERATE
    assert rules["DNAH5"].stoploss == S.SUPPORTING and rules["DNAH5"].conserved_phylop == 2.0
    assert set(rules["DNAH5"].excludes) == {"PVS1", "PP3"}
    assert rules["CEP290"].conserved_phylop == 2.0
    assert rules["PAX6"].stoploss == "not_applicable"


# --------------------------------------------------------------- PS1/PM5 ----

def test_comparator_tiers():
    from acmg_classifier.criteria.comparator_tiers import PM5_RULES, PS1_RULES, tier_strength
    assert tier_strength(PM5_RULES["GFAP"], 0, 1)[0] == S.MODERATE
    assert tier_strength(PM5_RULES["PAX6"], 0, 1)[0] == S.SUPPORTING
    assert tier_strength(PM5_RULES["PAX6"], 0, 2)[0] == S.MODERATE
    assert tier_strength(PM5_RULES["PAX6"], 1, 0)[0] == S.MODERATE
    assert tier_strength(PM5_RULES["DDC"], 0, 2)[0] == S.MODERATE
    assert tier_strength(PS1_RULES["GFAP"], 0, 1)[0] == S.STRONG
    assert tier_strength(PS1_RULES["DDC"], 0, 1)[0] == S.STRONG


def test_pm5_splice_conditions():
    from acmg_classifier.criteria import pm5_conditions as cond
    assert cond.splice_ok("CEP290", 0.19, "candidate") is True
    assert cond.splice_ok("CEP290", 0.2, "comparator") is False
    assert cond.splice_ok("DNAH5", 0.15, "candidate") is False
    assert cond.splice_ok("DNAH5", 0.05, "comparator", 0.02) is True
    assert cond.splice_ok("DNAH5", 0.3, "comparator", 0.5) is True
    assert cond.splice_ok("DNAH5", 0.3, "comparator", 0.05) is False
    assert cond.splice_ok("PAX6", 0.05, "comparator", 0.3) is False
    assert cond.PS1_SPLICE["DDX41"] == (0.10, "le")
    assert cond.PS1_COMPARATOR_SPLICE_MAX["CEP290"] == 0.10


# ------------------------------------------------------------- in silico ----

def _scores(gene, cq, **kw):
    from acmg_classifier.criteria.insilico_genes import InSilicoScores
    base = dict(consequence=cq, protein_position=10, revel=None, alphamissense=None,
                cadd=None, bayesdel=None, splice_max=0.0)
    base.update(kw)
    return InSilicoScores(**base)


def test_cep290_cadd_rules():
    from acmg_classifier.criteria.insilico_genes import InSilicoGeneSpec
    sp = InSilicoGeneSpec()
    assert sp.requires("CEP290") == "cadd"
    assert sp.pp3("CEP290", _scores("CEP290", CT.MISSENSE, cadd=28.1))[0] == S.MODERATE
    assert sp.pp3("CEP290", _scores("CEP290", CT.MISSENSE, cadd=25.3))[0] == S.SUPPORTING
    assert sp.pp3("CEP290", _scores("CEP290", CT.MISSENSE, cadd=25.2))[0] is None
    assert sp.pp3("CEP290", _scores("CEP290", CT.THREE_PRIME_UTR, cadd=20.0))[0] == S.SUPPORTING
    assert sp.pp3("CEP290", _scores("CEP290", CT.SYNONYMOUS, cadd=30)) is None
    assert sp.bp4("CEP290", _scores("CEP290", CT.MISSENSE, cadd=0.15))[0] == S.MODERATE
    assert sp.bp4("CEP290", _scores("CEP290", CT.MISSENSE, cadd=17.3))[0] == S.SUPPORTING
    assert sp.bp4("CEP290", _scores("CEP290", CT.MISSENSE, cadd=17.4))[0] is None


def test_ddx41_alphamissense_rules():
    from acmg_classifier.criteria.insilico_genes import InSilicoGeneSpec, combo_active
    from acmg_classifier.models.enums import InSilicoTool
    sp = InSilicoGeneSpec()
    assert sp.pp3("DDX41", _scores("DDX41", CT.MISSENSE, alphamissense=0.95))[0] == S.SUPPORTING
    assert sp.pp3("DDX41", _scores("DDX41", CT.MISSENSE, alphamissense=0.7))[0] is None
    assert sp.bp4("DDX41", _scores("DDX41", CT.MISSENSE, alphamissense=0.1))[0] == S.SUPPORTING
    cfg = MagicMock(insilico_tool=InSilicoTool.REVEL, use_cadd=False, use_bayesdel=False)
    assert combo_active(sp, "DDX41", cfg) and not combo_active(sp, "CEP290", cfg)
    cfg.insilico_tool = InSilicoTool.ESM1B
    assert not combo_active(sp, "DDX41", cfg)


# --------------------------------------------------------------- BP4/BP7 ----

@pytest.mark.parametrize("gene, window, c, hit", [
    ("DDX41", (2, 3), 28, True), ("DDX41", (2, 3), 29, True), ("DDX41", (2, 3), 30, False),
    ("DDX41", (2, 3), 135, False), ("DDX41", (2, 3), 136, True), ("DDX41", (2, 3), 138, True),
    ("DDX41", (2, 3), 3, False),                         # first exon: no acceptor
    ("DNAH5", (1, 3), 58, True), ("DNAH5", (1, 3), 59, False), ("DNAH5", (1, 3), 190, True),
    ("CEP290", (3, 3), 105, True), ("CEP290", (3, 3), 106, False), ("CEP290", (3, 3), 178, True),
])
def test_exon_edges(gene, window, c, hit):
    from acmg_classifier.criteria.exon_edges import exon_edge_hit
    pc = _pc(gene, CT.SYNONYMOUS, f"c.{c}C>T")
    assert bool(exon_edge_hit(pc, window)) is hit


def _bp(evaluator, gene, cq, hgvs=None, splice=0.0, dist=None, **kw):
    cfg = MagicMock()
    cfg.disease_prevalence_tsv = SHARED / "disease_prevalence.tsv"
    cfg.bp7_phylop_max = 2.0
    ev = evaluator(cfg)
    if hasattr(ev, "_phylop"):
        ev._phylop = MagicMock(is_available=lambda: False)
    pc = _pc(gene, cq, hgvs, dist=dist, **kw)
    return ev.evaluate(MagicMock(chrom="chr1", pos=1), _ann(pc, splice=splice))


def test_bp7_synonymous_edges():
    from acmg_classifier.criteria.benign.bp7 import BP7Evaluator
    assert not _bp(BP7Evaluator, "DDX41", CT.SYNONYMOUS, "c.28C>T").triggered
    assert _bp(BP7Evaluator, "DDX41", CT.SYNONYMOUS, "c.30C>T").triggered
    assert not _bp(BP7Evaluator, "DNAH5", CT.SYNONYMOUS, "c.58C>T").triggered
    assert _bp(BP7Evaluator, "DNAH5", CT.SYNONYMOUS, "c.60C>T", splice=0.09).triggered
    assert not _bp(BP7Evaluator, "DNAH5", CT.SYNONYMOUS, "c.60C>T", splice=0.1).triggered


def test_bp4_rules():
    from acmg_classifier.criteria.benign.bp4 import BP4Evaluator
    assert not _bp(BP4Evaluator, "CEP290", CT.SYNONYMOUS, "c.105C>T").triggered
    assert _bp(BP4Evaluator, "CEP290", CT.SYNONYMOUS, "c.140C>T").triggered
    assert not _bp(BP4Evaluator, "CEP290", CT.SPLICE_REGION, "c.180+5G>A", dist=5).triggered
    assert _bp(BP4Evaluator, "CEP290", CT.INTRON, "c.180+30G>A", dist=30).triggered
    r = _bp(BP4Evaluator, "DDC", CT.MISSENSE, "c.10A>G", pos=4, aa="K/E")
    assert not r.triggered and "missense" in r.evidence
    assert _bp(BP4Evaluator, "DDC", CT.INTRON, "c.100+40G>A", splice=0.2, dist=40).triggered
    assert not _bp(BP4Evaluator, "GFAP", CT.INTRON, "c.100+40G>A", dist=40).triggered


# ---------------------------------------------------------- classification --

def test_gfap_bs1_alone_likely_benign():
    from acmg_classifier.classification.classifier_2015 import Classifier2015
    from acmg_classifier.models.enums import Pathogenicity
    res = [CriteriaResult.met(C.BS1)]
    assert Classifier2015().classify(res, gene="GFAP")[0] == Pathogenicity.LIKELY_BENIGN


# ------------------------------------- VCEP decision-tree files (2026-11-30) --

def _vp(pc):
    from acmg_classifier.pvs1.vcep_pvs1 import evaluate_vcep_pvs1
    from acmg_classifier.pvs1.vcep_pvs1_exons import SpliceExonOverrides
    return evaluate_vcep_pvs1(pc, SpliceExonOverrides(SHARED / "vcep_pvs1_splice_exons.tsv"))[0]


@pytest.mark.parametrize("cq, hgvs_c, hgvs_p, pos, expected", [
    (CT.STOP_GAINED, "c.1675C>T", "p.Gln559Ter", 559, S.VERY_STRONG),   # last NMD codon
    (CT.STOP_GAINED, "c.1678C>T", "p.Gln560Ter", 560, S.MODERATE),      # c.1678-1682: escape
    (CT.START_LOST, "c.1A>G", None, 1, S.STRONG),
])
def test_ddx41_pvs1_tree(cq, hgvs_c, hgvs_p, pos, expected):
    assert _vp(_pc("DDX41", cq, hgvs_c, pos, hgvs_p)) == expected


@pytest.mark.parametrize("hgvs, cq, expected", [
    ("c.27+1G>A", CT.SPLICE_DONOR, S.STRONG),
    ("c.28-2A>G", CT.SPLICE_ACCEPTOR, S.MODERATE),
    ("c.298+1G>T", CT.SPLICE_DONOR, S.VERY_STRONG),
    ("c.572-1G>A", CT.SPLICE_ACCEPTOR, S.VERY_STRONG),
    ("c.1399+2T>G", CT.SPLICE_DONOR, S.VERY_STRONG),
    ("c.434+1G>A", CT.SPLICE_DONOR, S.MODERATE),
    ("c.434+2T>C", CT.SPLICE_DONOR, S.NOT_MET),
    ("c.1549+2T>C", CT.SPLICE_DONOR, S.NOT_MET),
    ("c.1733-1G>A", CT.SPLICE_ACCEPTOR, S.MODERATE),
])
def test_ddx41_splicing_table(hgvs, cq, expected):
    assert _vp(_pc("DDX41", cq, hgvs)) == expected


@pytest.mark.parametrize("cq, hgvs_c, hgvs_p, pos, intron, expected", [
    (CT.STOP_GAINED, "c.1171C>T", "p.Gln391Ter", 391, None, S.VERY_STRONG),
    (CT.STOP_GAINED, "c.1176G>A", "p.Trp392Ter", 392, None, S.MODERATE),
    (CT.FRAMESHIFT, "c.1300del", "p.Ala434ProfsTer?", 434, None, S.STRONG),   # extension
    (CT.STOP_LOST, "c.1311A>G", "p.Ter437TrpextTer?", 437, None, S.STRONG),
    (CT.START_LOST, "c.1A>G", None, 1, None, S.MODERATE),
    (CT.SPLICE_DONOR, "c.141+1G>A", None, None, "5/13", S.VERY_STRONG),      # exon 5 out of frame
    (CT.SPLICE_DONOR, "c.183+1G>A", None, None, "6/13", S.STRONG),           # exon 6 in frame
    (CT.SPLICE_DONOR, "c.-128+1G>A", None, None, "2/13", S.STRONG),          # UTR exon 2
    (CT.SPLICE_ACCEPTOR, "c.1226-1G>A", None, None, "13/13", S.MODERATE),    # exon 14
])
def test_pax6_pvs1_flowchart(cq, hgvs_c, hgvs_p, pos, intron, expected):
    assert _vp(_pc("PAX6", cq, hgvs_c, pos, hgvs_p, intron=intron)) == expected


@pytest.mark.parametrize("cq, hgvs_c, hgvs_p, pos, intron, expected", [
    (CT.STOP_GAINED, "c.1408C>T", "p.Gln470Ter", 470, None, S.VERY_STRONG),
    (CT.STOP_GAINED, "c.1411G>T", "p.Ala471Ter", 471, None, S.MODERATE),
    (CT.START_LOST, "c.2T>C", None, 1, None, S.MODERATE),
    (CT.SPLICE_DONOR, "c.201+1G>A", None, None, "2/14", S.VERY_STRONG),
    (CT.SPLICE_DONOR, "c.315+1G>A", None, None, "3/14", S.STRONG),
    (CT.SPLICE_ACCEPTOR, "c.715-2A>G", None, None, "6/14", S.VERY_STRONG),   # exon 7
    (CT.SPLICE_ACCEPTOR, "c.1243-1G>A", None, None, "13/14", S.STRONG),      # exon 14
    (CT.SPLICE_DONOR, "c.-28+1G>A", None, None, "1/14", S.NOT_MET),          # exon 1
    (CT.SPLICE_ACCEPTOR, "c.*19-1G>A", None, None, "14/14", S.NOT_MET),      # exon 15
])
def test_ddc_pvs1_tree(cq, hgvs_c, hgvs_p, pos, intron, expected):
    assert _vp(_pc("DDC", cq, hgvs_c, pos, hgvs_p, intron=intron)) == expected


def test_ddx41_pm4_stop_codon_indel():
    from acmg_classifier.criteria.pm4_regions import PM4Regions
    r = PM4Regions(SHARED / "pm4_regions.tsv")._by_gene["DDX41"]
    assert any(623 in res for st, rng, res in r.tiers)


def test_ddc_splice_rules():
    from acmg_classifier.criteria.benign.bp7 import BP7Evaluator
    from acmg_classifier.criteria.pathogenic.pp3 import _splice_cutoff
    assert _splice_cutoff("DDC") == (0.50, False)
    assert not _bp(BP7Evaluator, "DDC", CT.SYNONYMOUS, "c.202C>T", splice=0.1).triggered
    assert not _bp(BP7Evaluator, "DDC", CT.SYNONYMOUS, "c.199C>T", splice=0.1).triggered
    assert _bp(BP7Evaluator, "DDC", CT.SYNONYMOUS, "c.204C>T", splice=0.2).triggered
    assert not _bp(BP7Evaluator, "DDC", CT.INTRON, "c.201+7G>A", splice=0.0, dist=7).triggered
    assert _bp(BP7Evaluator, "DDC", CT.INTRON, "c.201+8G>A", splice=0.0, dist=8).triggered
    assert not _bp(BP7Evaluator, "DDC", CT.INTRON, "c.202-21G>A", splice=0.0, dist=-21).triggered


def test_ps3_gene_policies():
    from acmg_classifier.criteria.pathogenic import ps3
    assert "DDX41" in ps3._PS3_NOT_APPLICABLE
    assert "CEP290" in ps3._PS3_MAX_SUPPORTING
