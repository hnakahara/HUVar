"""Exon-edge and splice-region windows that some VCEPs place on BP4 / BP7.

Several VCEPs treat the nucleotides next to an exon boundary as part of the
splice consensus, so a synonymous change there is not eligible for the
splice-prediction-based benign codes, and restrict intronic BP4 to positions
beyond the splice region:

* DDX41 (Myeloid Malignancy VCEP, GN159) BP7: "Synonymous variants -- excluding
  the following last three and first two nucleotides in an exon".
* DNAH5 (Motile Ciliopathy VCEP, GN134) BP7: "Synonymous variants in the first
  nucleotide of an exon or the final 3 nucleotides of an exon are not eligible".
* CEP290 (LCA/eoRD VCEP, GN226) BP4: "For a silent / intronic variant outside the
  designated splice region (conservatively at or beyond positions +7/-21) and
  synonymous (silent) exonic variants located outside of the first and the last 3
  bases of the exon".

Only real exon boundaries count: the 5' end of the first exon and the 3' end of
the last exon are transcript ends, not splice sites. Exon structures come from
the packaged MANE table (``resources/shared/mane_exons.tsv``).
"""
from __future__ import annotations

import re
from typing import Optional

from acmg_classifier.models.annotation import ConsequenceInfo

# gene -> (first n nucleotides of an exon, last n nucleotides of an exon)
# DDC (GN163 PVS1 tree, part a): "Synonymous substitutions at the first base of an
# exon / at the last 3 bases of an exon" are excluded from BP7.
BP7_SYNONYMOUS_EDGE: dict[str, tuple[int, int]] = {"DDX41": (2, 3), "DNAH5": (1, 3),
                                                   "DDC": (1, 3)}
BP4_SYNONYMOUS_EDGE: dict[str, tuple[int, int]] = {"CEP290": (3, 3)}
# Intronic BP4 only at or beyond +7 / -21 (the Walker splice region).
BP4_INTRONIC_DEEP: frozenset[str] = frozenset({"CEP290"})

_EXONIC_C = re.compile(r"^c\.(\d+)[ACGT]>[ACGT]$")


def _cpos(pc: ConsequenceInfo) -> Optional[int]:
    m = _EXONIC_C.match((pc.hgvs_c or "").split(":")[-1])
    return int(m.group(1)) if m else None


def exon_edge_hit(pc: ConsequenceInfo, window: tuple[int, int]) -> Optional[str]:
    """Describe the exon edge a coding SNV lies on ("first 2 nt of exon 5") when
    it is within ``window`` = (first n, last n) nucleotides of an internal exon
    boundary, else None. None also when the position or the exon structure cannot
    be resolved (the caller keeps its default behaviour)."""
    from acmg_classifier.pvs1.nmd_predictor import transcript_structure
    first_n, last_n = window
    c = _cpos(pc)
    st = transcript_structure(pc.transcript_id)
    if c is None or st is None:
        return None
    tx = st.cds_start + c - 1          # 1-based cDNA position
    start = 1
    n = len(st.exon_lengths)
    for i, ln in enumerate(st.exon_lengths, start=1):
        end = start + ln - 1
        if start <= tx <= end:
            if i > 1 and tx - start < first_n:
                return f"first {first_n} nt of exon {i}"
            if i < n and end - tx < last_n:
                return f"last {last_n} nt of exon {i}"
            return None
        start = end + 1
    return None


def intronic_deep(pc: ConsequenceInfo) -> bool:
    """True when the intronic variant is at or beyond +7 / -21."""
    d = pc.intron_distance_from_splice
    return d is not None and (d >= 7 or d <= -21)
