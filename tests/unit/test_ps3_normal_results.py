"""PS3 text mining: sentences reporting a normal / conflicting result are not counted,
only the PMIDs of the functional sentences count, and a text-mined PS3 gives way to a
met BS3. The example sentences follow ClinGen Evidence Repository / ClinVar wording."""
import xml.etree.ElementTree as ET

import pytest

from acmg_classifier.criteria.curated_sources import SRC_TEXT_MINING
from acmg_classifier.criteria.registry import _apply_bs3_text_ps3_exclusion
from acmg_classifier.models.criteria import CriteriaResult
from acmg_classifier.models.enums import ACMGCriterion, CriterionStrength
from acmg_classifier.setup.clinvar_builder import (
    _parse_clinvarset, functional_hit, functional_sentences, functional_study_pmids, strip_acmg_codes,
)

NORMAL = [
    # RYR1 (malignant hyperthermia VCEP)
    "Functional studies in HEK293 cells do not show a significant increased sensitivity to RYR1 "
    "agonists, BS3_Supporting (PMID: 31903994).",
    "Functional studies in HEK293 cells show conflicting data regarding sensitivity to RYR1 "
    "agonists, PS3/BS3 were not implemented (PMID:9334205, PMID:26115329).",
    # APC
    "Functional study of β-catenin-regulated transcription assays indicate that this alteration "
    "suppresses CRT as effectively as wild type (BS3_Supporting; PMID: 18199528).",
    # GAMT
    "This variant was identified in the homozygous state in an individual with normal GAMT enzyme "
    "activity in fibroblasts (PMID:24415674).",
    "In fibroblasts, overexpressing the GAMT c.79T>C (p.Tyr27His) variant, restored GAMT activity "
    "to similar levels as the wild-type GAMT transfection (PMID:24415674)(BS3_Supporting).",
    # RUNX1
    "Transactivation assays demonstrating normal transactivation (80-115% of wt) (BS3_Supporting; "
    "PMID: 35026845).",
    "Transactivation assays in HeLa cells showed no significant decrease in transactivation compared "
    "to the WT allele (88.74% with luciferase reporter), indicating that this variant does not "
    "impact protein function (PMID 34166225) (BS3_supporting).",
    # MYOC
    "Previous in vitro studies (PMIDs: 16466712 and 35196929) demonstrated that the Gln48His protein "
    "had similar solubility and secretion levels to wild type myocilin protein.",
    # PTEN, LDLR
    "Massively parallel functional assay interrogating phosphatase activity showed no statistically "
    "significant difference from wild type (PMID: 29706350).",
    "Functional studies have shown that this variant does not have a significant impact on LDLR "
    "binding activity (PMID: 32015373).",
    "In vitro assays showed enzyme activity at 95% of wild type (PMID: 12345678).",
    "In vitro assays showed 80-115% of wild-type activity (PMID: 12345678).",
    "In vitro assays showed >90% of normal enzyme activity (PMID: 12345678).",
    "In vitro assays showed 100% activity compared to wild type (PMID: 12345678).",
    "Functional studies showed similar activity compared to wild-type activity (PMID: 12345678).",
    "In vitro assays showed activity not reduced compared to wild-type activity (PMID: 12345678).",
    "Functional assays gave inconclusive results (PMID: 12345678).",
]

DAMAGING = [
    "A functional study in HEK293 cells shows an increased sensitivity to RYR1 agonists PS3_Moderate "
    "(PMID: 16163667).",
    "GAMT-deficient fibroblasts transfected with the variant showed <15% wild-type enzyme activity "
    "(PMID: 24415674).",
    "In vitro assays showed <15% of wild-type activity (PMID: 12345678).",
    "In vitro assays showed 2-5% of normal enzyme activity (PMID: 12345678).",
    "Expression in COS-7 cells showed less than 10% of the normal enzyme activity (PMID: 12345678).",
    "In vitro phosphatase activity was <50% of wild-type activity (PMID: 12345678).",
    "Enzyme activity was 3.5% of wild-type levels (PMID: 12345678).",
    "In vitro assays showed 5% residual activity compared to wild-type activity (PMID: 12345678).",
    "Functional studies showed enzyme activity lower than normal enzyme activity (PMID: 12345678).",
    "PS3: In vitro phosphatase activity <50% of wild type (PMID 29706350, 9256433, 10866302).",
    "Transactivation assays demonstrate altered transactivation (<20% of wt) and data from secondary "
    "assays demonstrate altered DNA binding and CBFβ binding (PS3; PMID: 11830488).",
    "Level 2 assay - PMID:21865347 - study on hmz patient's lymphocytes, FACS, LDLR activity value "
    "range: 39-53%.",
    "Functional studies showed reduced enzyme activity compared to the wild type (PMID: 12345678).",
    "Enzyme assays showed 5% residual activity compared with normal controls (PMID: 12345678).",
    "Functional studies showed solubility similar to that of wild type but activity was reduced to 5% "
    "(PMID: 12345678).",
    "Functional studies show that the variant protein is not similar to wild type (PMID: 12345678).",
    "In vitro assays show that the variant failed to restore growth (PMID: 12345678).",
]


@pytest.mark.parametrize("text", NORMAL)
@pytest.mark.parametrize("by_sentence", [True, False])
def test_normal_or_conflicting_result_not_counted(text, by_sentence):
    assert not functional_hit(strip_acmg_codes(text), by_sentence=by_sentence)


@pytest.mark.parametrize("text", DAMAGING)
@pytest.mark.parametrize("by_sentence", [True, False])
def test_damaging_result_still_counted(text, by_sentence):
    s = functional_sentences(strip_acmg_codes(text), by_sentence=by_sentence)
    assert s and functional_study_pmids(s)


def _pmids(text, by_sentence=True):
    return functional_study_pmids(functional_sentences(strip_acmg_codes(text), by_sentence=by_sentence))


def test_only_pmids_of_the_functional_sentence():
    text = ("This variant was reported in an individual with an MH episode, PS4_Supporting "
            "(PMID:30236257). A functional study in HEK293 cells shows an increased sensitivity to RYR1 "
            "agonists, PS3_Moderate (PMID: 16163667). Criteria were combined as in PMID: 29300386.")
    assert _pmids(text) == {"16163667"}


def test_pmid_lists_and_detached_citation():
    assert _pmids("In vitro activity was <10% of wild type (PMIDs: 11786058, 34492281 and 9256433).") \
        == {"11786058", "34492281", "9256433"}
    assert _pmids("Functional studies showed a splicing defect. (PMID: 11786058)") == {"11786058"}
    assert _pmids("Functional studies showed a splicing defect (PubMed:18199528, PS3).") == {"18199528"}


def test_guideline_papers_are_not_functional_studies():
    text = "Functional studies showed reduced activity (PMID: 12345678), assessed as in PMID: 31892348."
    assert _pmids(text) == {"12345678"}
    assert _pmids("Functional studies support a damaging effect (PMID: 25741868).") == set()


def test_conflicting_classification_elsewhere_does_not_cancel():
    # Other submitters: "conflicting" about ClinVar, not about the assay.
    text = ("ClinVar contains conflicting evidence for this variant. "
            "Functional studies showed reduced activity (PMID: 12345678).")
    assert _pmids(text, by_sentence=False) == {"12345678"}


def _results(ps3_evidence, bs3=True):
    return [CriteriaResult.met(ACMGCriterion.PS3, CriterionStrength.SUPPORTING, ps3_evidence),
            CriteriaResult.met(ACMGCriterion.BS3, CriterionStrength.SUPPORTING, "[manual] eRepo") if bs3
            else CriteriaResult.not_met(ACMGCriterion.BS3, "No manual evidence provided")]


def test_text_ps3_suppressed_by_bs3():
    r = _results(f"{SRC_TEXT_MINING} 1 distinct cited publication(s)")
    _apply_bs3_text_ps3_exclusion(r)
    assert r[0].suppressed and "suppressed: BS3 met" in r[0].evidence and not r[1].suppressed


def test_other_ps3_or_no_bs3_kept():
    for r in (_results("[MaveDB] score"), _results("[manual] user"),
              _results(f"{SRC_TEXT_MINING} 1 distinct", bs3=False)):
        _apply_bs3_text_ps3_exclusion(r)
        assert not r[0].suppressed


_SCV = """<ClinVarAssertion><ClinicalSignificance><ReviewStatus>{status}</ReviewStatus>
<Description>Likely benign</Description></ClinicalSignificance>
<Comment>{text}</Comment>
<Citation><ID Source="PubMed">25741868</ID></Citation><Citation><ID Source="PubMed">99999999</ID></Citation>
</ClinVarAssertion>"""


def _functional_pmids_column(*scvs):
    """functional_pmids written by the builder for one record with these submissions."""
    import re
    from tests.unit import test_clinvar_builder_schema as t
    xml = next(v for v in vars(t).values() if isinstance(v, str) and "<ClinVarSet" in v)
    xml = re.sub(r"<ClinVarAssertion\b.*?</ClinVarAssertion>", "", xml, flags=re.S)
    body = "".join(_SCV.format(status=s, text=x) for s, x in scvs)
    row = _parse_clinvarset(ET.fromstring(xml.replace("</ClinVarSet>", body + "</ClinVarSet>")), "GRCh38")
    return row[19]  # _CREATE_TABLE order


def test_builder_column():
    ep, lab = "reviewed by expert panel", "criteria provided, single submitter"
    assert _functional_pmids_column((ep, NORMAL[0]), (lab, NORMAL[-1])) is None
    # Structured citations (25741868, 99999999) are not functional studies by themselves.
    assert _functional_pmids_column((lab, "Functional studies support a damaging effect.")) is None
    assert _functional_pmids_column((ep, DAMAGING[0]), (lab, DAMAGING[-1])) == "12345678,ep:16163667"


def test_intermediate_activity_unchanged():
    # 50-80%: as before, "... of wild-type activity" is not counted, "... of wild type" is.
    assert not functional_hit("In vitro assays showed 60% of wild-type activity (PMID: 12345678).")
    assert functional_hit("In vitro assays showed enzyme activity at 60% of wild type (PMID: 12345678).")


_IVCT = ("This variant has been reported in an individual with a personal or family history of an MH episode "
         "and a positive in vitro contracture test (IVCT) or caffeine halothane contracture test (CHCT) "
         "result, PS4_Supporting (PMID:30236257).")


@pytest.mark.parametrize("text", [
    _IVCT,
    "Seven individuals had positive IVCT or CHCT assays (PMID: 30236257).",
    "In vitro muscle contracture testing was positive in the proband (PMID: 30236257).",
    "The caffeine-halothane contracture assay was abnormal in two relatives (PMID: 30236257).",
])
@pytest.mark.parametrize("by_sentence", [True, False])
def test_contracture_test_is_a_diagnosis_not_a_functional_study(text, by_sentence):
    assert not functional_hit(strip_acmg_codes(text), by_sentence=by_sentence)


def test_functional_study_next_to_contracture_test_still_counted():
    text = _IVCT + " " + DAMAGING[0]
    assert _pmids(text) == {"16163667"}
    assert _pmids("A positive in vitro contracture test was found, and functional studies in HEK293 cells "
                  "showed increased sensitivity to agonists (PMID: 16163667).") == {"16163667"}
