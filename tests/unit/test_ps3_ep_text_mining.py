"""PS3 text mining reads the description of a functional study, never a cited
ACMG code, and includes the narrative of ClinGen expert-panel submissions
(sentence by sentence; PMIDs stored with the ``ep:`` prefix so the benchmark
mode can drop them)."""
from unittest.mock import MagicMock

import acmg_classifier.local_db.clinvar_sqlite as clinvar_sqlite
from acmg_classifier.criteria.pathogenic.ps3 import PS3Evaluator
from acmg_classifier.models.annotation import AnnotationData, ConsequenceInfo
from acmg_classifier.models.enums import Assembly, ConsequenceType
from acmg_classifier.models.variant import VariantRecord
from acmg_classifier.setup.clinvar_builder import functional_hit, strip_acmg_codes


def test_codes_removed():
    t = strip_acmg_codes("Criteria applied: PS3_Moderate, PM2_Supporting, PVS1, BS3 (RNA).")
    assert "PS3" not in t and "PM2" not in t and "PVS1" not in t and "BS3" not in t


def test_code_alone_is_not_evidence():
    assert not functional_hit(strip_acmg_codes("The variant meets PS3_Moderate (PMID: 12345678)."))


def test_ep_narrative_sentence_level():
    text = strip_acmg_codes(
        "The REVEL in silico predictor score is 0.95 (PP3). "
        "In vitro functional studies showed reduced enzyme activity to 5% of wild type "
        "(PMID: 23456789) (PS3_Supporting).")
    assert not functional_hit(text)                   # whole-text negation (in silico)
    assert functional_hit(text, by_sentence=True)     # the functional sentence counts


def test_ep_sentence_negated():
    text = strip_acmg_codes("Functional studies have not been reported (PS3 not met).")
    assert not functional_hit(text, by_sentence=True)


def _cfg(tmp_path, exclude):
    cfg = MagicMock()
    cfg.clinvar_sqlite = tmp_path / "c.sqlite"
    cfg.curated_evidence = True
    cfg.exclude_self_expert_panel = exclude
    cfg.use_tp53_functional = False
    cfg.functional_assays = False
    return cfg


def test_ep_pmids_dropped_in_benchmark_mode(tmp_path, monkeypatch):
    monkeypatch.setattr(clinvar_sqlite, "query_functional_pmids_by_source",
                        lambda *a, **k: (set(), {"23456789"}))
    monkeypatch.setattr(clinvar_sqlite, "query_expert_panel_criteria",
                        lambda *a, **k: {"PS3": "Strong"})
    v = VariantRecord(chrom="chr1", pos=100, ref="C", alt="T", assembly=Assembly.GRCH38)
    ann = AnnotationData(consequences=[ConsequenceInfo(
        transcript_id="NM_x", gene_id="E", gene_symbol="GAA",
        consequence=ConsequenceType.MISSENSE, biotype="protein_coding")])
    r = PS3Evaluator(_cfg(tmp_path, False)).evaluate(v, ann)
    assert r.triggered and r.strength.value == "Supporting"
    assert "[ClinVar text mining]" in r.evidence and "[ClinVar expert panel]" not in r.evidence
    assert not PS3Evaluator(_cfg(tmp_path, True)).evaluate(v, ann).triggered


def test_query_splits_sources(tmp_path):
    import sqlite3
    db = tmp_path / "c.sqlite"
    con = sqlite3.connect(db)
    con.execute("CREATE TABLE variants (chrom TEXT, pos INTEGER, ref TEXT, alt TEXT, functional_pmids TEXT)")
    con.execute("INSERT INTO variants VALUES ('1', 100, 'C', 'T', '111,ep:222,ep:111')")
    con.commit(); con.close()
    clinvar_sqlite._get_conn.cache_clear() if hasattr(clinvar_sqlite._get_conn, "cache_clear") else None
    assert clinvar_sqlite.query_functional_pmids(db, "chr1", 100, "C", "T") == {"111", "222"}
    assert clinvar_sqlite.query_functional_pmids(db, "chr1", 100, "C", "T",
                                                 include_expert_panel=False) == {"111"}
