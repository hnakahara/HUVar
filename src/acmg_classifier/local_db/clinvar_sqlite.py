"""SQLite query layer for ClinVar PS1/PM5/PS4 amino-acid-level lookups."""
from __future__ import annotations
import os
import re
import sqlite3
from functools import lru_cache
from pathlib import Path
from typing import Optional

import structlog

from acmg_classifier.models.annotation import ClinVarRecord
from acmg_classifier.utils.chrom import chrom_candidates, strip_chr

log = structlog.get_logger()

_P_LP = frozenset({
    "Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic",
})


# --- Connection cache -------------------------------------------------------
# Every query function used to open a fresh sqlite3 connection and close it.
# On a network filesystem (NFS/SMB) the open/close handshake alone costs a few
# milliseconds, and the classifier issues 6-7 ClinVar queries per variant — so
# for ~12k variants that is ~500k redundant connects. We cache one read-only
# connection per database path for the process lifetime instead.
#
# The URI uses mode=ro + immutable=1: immutable tells SQLite the file will not
# change, so it skips ALL locking and change-detection stat() calls. This is
# the single biggest NFS win and is safe here — the ClinVar DB is built once
# offline and only ever read at classification time.
_CONN_CACHE: dict[str, sqlite3.Connection] = {}
# Connections inherited from a parent process are parked here (never used, never
# closed) by the after-fork hook: an SQLite handle must not be carried across
# fork(), and letting the child close it could disturb the parent's handle.
_FORK_ORPHANS: list[sqlite3.Connection] = []
# Database files known to exist. Each query used to stat() its DB, which on a
# network mount cost a measurable slice of every classification; only positive
# answers are memoised, so a DB that is built later is still picked up.
_EXISTING: set[str] = set()


def _db_exists(db_path: Path) -> bool:
    key = str(db_path)
    if key in _EXISTING:
        return True
    if Path(db_path).exists():
        _EXISTING.add(key)
        return True
    return False


def _reset_after_fork() -> None:
    """Child side of fork(): drop inherited connections so each worker process
    opens its own (the parallel classification in pipeline.run_pipeline)."""
    _FORK_ORPHANS.extend(_CONN_CACHE.values())
    _CONN_CACHE.clear()


if hasattr(os, "register_at_fork"):
    os.register_at_fork(after_in_child=_reset_after_fork)


def _get_conn(db_path: Path) -> sqlite3.Connection:
    """Return a cached read-only connection for `db_path` (opened on first use)."""
    key = str(db_path)
    conn = _CONN_CACHE.get(key)
    if conn is None:
        # as_posix() normalises Windows backslashes to forward slashes, which
        # the SQLite URI parser requires. immutable=1 implies read-only.
        uri = "file:" + db_path.as_posix() + "?mode=ro&immutable=1"
        # check_same_thread=False: criterion evaluation currently runs on the
        # main thread, but read-only connections are safe to share, so this
        # keeps the cache valid if evaluation is ever parallelised.
        conn = sqlite3.connect(uri, uri=True, check_same_thread=False)
        _CONN_CACHE[key] = conn
    return conn


def _protein_change_only(hgvs_p: Optional[str]) -> Optional[str]:
    """Strip transcript prefix: 'NP_000298.6:p.Gly341Ala' -> 'p.Gly341Ala'."""
    if not hgvs_p:
        return None
    return hgvs_p.split(":", 1)[-1]


# A protein change in any HGVS-ish form, tolerant of an accession prefix and
# ClinVar's predicted-protein parentheses ("...:p.(Arg248Trp)").
_AA_CHANGE_RE = re.compile(r"p\.\(?([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|Ter|\*)")


def _aa_change_key(hgvs_p: Optional[str]) -> Optional[str]:
    """'NP_000537.3:p.Gly175Arg' (or 'p.Gly175Arg') -> 'G175R'.

    Produces the same one-letter key that clinvar_builder._parse_aa_change
    stores in the ``amino_acid_change`` column, so PS1 can match on that
    MANE-anchored column instead of a fragile ``hgvs_p`` substring. The old
    ``hgvs_p LIKE '%:p.Gly175Arg'`` missed every ClinVar entry stored in the
    predicted-protein form ``:p.(Gly175Arg)`` (the parenthesis breaks the
    match) and every entry whose hgvs_p carried a non-MANE transcript's
    residue numbering."""
    from acmg_classifier.criteria.grantham import AA3_TO_AA1
    if not hgvs_p:
        return None
    m = _AA_CHANGE_RE.search(hgvs_p)
    if not m:
        return None
    aa1 = AA3_TO_AA1.get(m.group(1))
    raw2 = m.group(3)
    aa2 = "*" if raw2 in ("Ter", "*") else AA3_TO_AA1.get(raw2)
    if aa1 is None or aa2 is None:
        return None
    return aa1 + m.group(2) + aa2


def query_paralog_aa_change(
    db_path: Path,
    gene_symbol: str,
    aa_change: str,
    min_stars: int = 1,
) -> list[ClinVarRecord]:
    """ClinVar P/LP records in *gene_symbol* whose MANE-anchored
    ``amino_acid_change`` equals *aa_change* (e.g. "R1234W"), for the PS1
    paralogue route — the same amino-acid change at the analogous residue of a
    paralogue gene (SCN1A/2A/3A/8A). No self-exclusion / proximity guard: the
    hit is in a different gene by construction."""
    if not _db_exists(db_path) or not aa_change:
        return []
    try:
        con = _get_conn(db_path)
        rows = con.execute(
            """
            SELECT variation_id, clinical_significance, review_status, star_rating,
                   gene_symbol, hgvs_c, hgvs_p, amino_acid_change
            FROM variants
            WHERE gene_symbol = ?
              AND amino_acid_change = ?
              AND star_rating >= ?
              AND clinical_significance IN (
                  'Pathogenic', 'Likely pathogenic', 'Pathogenic/Likely pathogenic'
              )
            """,
            (gene_symbol, aa_change, min_stars),
        ).fetchall()
    except Exception as exc:
        log.error("clinvar_sqlite_error", op="paralog_aa", error=str(exc))
        return []
    return [ClinVarRecord(
        variation_id=str(r[0]), clinical_significance=r[1], review_status=r[2],
        star_rating=r[3], gene_symbol=r[4], hgvs_c=r[5], hgvs_p=r[6],
        amino_acid_change=r[7],
    ) for r in rows]


def query_paralog_codon(
    db_path: Path,
    gene_symbol: str,
    ref_aa: str,
    position: int,
    min_stars: int = 1,
) -> list[ClinVarRecord]:
    """ClinVar P/LP missense records in *gene_symbol* at residue *position* with
    wild-type *ref_aa* (1-letter), for the SCN PM5 paralogue route."""
    if not _db_exists(db_path) or not ref_aa or not position:
        return []
    try:
        con = _get_conn(db_path)
        rows = con.execute(
            """
            SELECT variation_id, clinical_significance, review_status, star_rating,
                   gene_symbol, hgvs_c, hgvs_p, amino_acid_change
            FROM variants
            WHERE gene_symbol = ?
              AND amino_acid_change GLOB ?
              AND star_rating >= ?
              AND clinical_significance IN (
                  'Pathogenic', 'Likely pathogenic', 'Pathogenic/Likely pathogenic'
              )
            """,
            (gene_symbol, f"{ref_aa}{position}[A-Z]", min_stars),
        ).fetchall()
    except Exception as exc:
        log.error("clinvar_sqlite_error", op="paralog_codon", error=str(exc))
        return []
    return [ClinVarRecord(
        variation_id=str(r[0]), clinical_significance=r[1], review_status=r[2],
        star_rating=r[3], gene_symbol=r[4], hgvs_c=r[5], hgvs_p=r[6],
        amino_acid_change=r[7],
    ) for r in rows]


# Row-level memo for the per-gene / per-codon comparator queries. Every
# variant at a codon (up to 9 SNVs, and more in a saturation batch) asks the
# same (gene, codon) or (gene, amino-acid change) question; the variant-specific
# filtering (self-match, codon-proximity guard) still runs per call on the
# cached rows. The DB is opened immutable, so the rows cannot change mid-run.
@lru_cache(maxsize=65536)
def _rows_same_aa(db_path: Path, gene_symbol: str, aa_key: str, min_stars: int) -> tuple:
    return tuple(_get_conn(db_path).execute(
        """
        SELECT variation_id, clinical_significance, review_status, star_rating,
               gene_symbol, hgvs_c, hgvs_p, amino_acid_change, chrom, pos, ref, alt
        FROM variants
        WHERE gene_symbol = ?
          AND amino_acid_change = ?
          AND star_rating >= ?
          AND clinical_significance IN (
              'Pathogenic', 'Likely pathogenic', 'Pathogenic/Likely pathogenic'
          )
        """,
        (gene_symbol, aa_key, min_stars),
    ).fetchall())


@lru_cache(maxsize=65536)
def _rows_same_codon(db_path: Path, gene_symbol: str, codon_position: int,
                     not_like: str, min_stars: int) -> tuple:
    return tuple(_get_conn(db_path).execute(
        """
        SELECT variation_id, clinical_significance, review_status, star_rating,
               gene_symbol, hgvs_c, hgvs_p, amino_acid_change, chrom, pos, ref, alt
        FROM variants
        WHERE gene_symbol = ?
          AND codon_position = ?
          AND (hgvs_p IS NULL OR hgvs_p NOT LIKE ?)
          AND star_rating >= ?
          AND clinical_significance IN (
              'Pathogenic', 'Likely pathogenic', 'Pathogenic/Likely pathogenic'
          )
        """,
        (gene_symbol, codon_position, not_like, min_stars),
    ).fetchall())


@lru_cache(maxsize=65536)
def _rows_benign_at_codon(db_path: Path, gene_symbol: str, codon_position: int,
                          min_stars: int) -> tuple:
    return tuple(_get_conn(db_path).execute(
        """
        SELECT hgvs_p
        FROM variants
        WHERE gene_symbol = ?
          AND codon_position = ?
          AND star_rating >= ?
          AND clinical_significance IN (
              'Benign', 'Likely benign', 'Benign/Likely benign'
          )
        """,
        (gene_symbol, codon_position, min_stars),
    ).fetchall())


def query_same_aa_change(
    db_path: Path,
    gene_symbol: str,
    hgvs_p: Optional[str],
    exclude_chrom: Optional[str] = None,
    exclude_pos: Optional[int] = None,
    exclude_ref: Optional[str] = None,
    exclude_alt: Optional[str] = None,
    min_stars: int = 1,
    codon_window: int = 2,
) -> list[ClinVarRecord]:
    """
    Return ClinVar records with same AA change (PS1).

    Excludes rows matching exclude_* (PS1 requires a *different* nucleotide change
    producing the same AA change; otherwise the hit is the variant itself).

    Matches on the MANE-anchored ``amino_acid_change`` column ('G175R'), not on
    a ``hgvs_p`` substring. The old ``hgvs_p LIKE '%:p.Gly175Arg'`` silently
    missed comparators stored in ClinVar's predicted-protein form
    ``:p.(Gly175Arg)`` and those whose hgvs_p used a non-MANE transcript's
    numbering — which is why same-AA pathogenic siblings (e.g. APC p.Ser1028Arg,
    MECP2 p.Leu136Phe) were not found even though they exist.

    Codon-proximity guard (``codon_window``, default 2 bp): a true PS1 sibling
    arises from a DIFFERENT nucleotide in the SAME codon, so it lies within 2 bp
    of the candidate on the same chromosome. A comparator that shares the
    ``amino_acid_change`` *string* but sits far away is a transcript-numbering
    collision — e.g. PTEN p.Pro38Leu on MANE (NM_000314.8) vs p.Pro38Leu on the
    long isoform NM_001304718, which is a different residue (codon 211 on MANE).
    Such a comparator is rejected. The guard only fires when the candidate
    coordinate (``exclude_chrom``/``exclude_pos``) is known AND the comparator
    has a recorded position; a comparator with no stored position is kept (it
    cannot be disproven as same-codon).
    """
    aa_key = _aa_change_key(hgvs_p)
    if not _db_exists(db_path) or not aa_key:
        return []

    excl_chrom = strip_chr(exclude_chrom) if exclude_chrom else exclude_chrom
    proximity = excl_chrom is not None and exclude_pos is not None

    try:
        rows = _rows_same_aa(db_path, gene_symbol, aa_key, min_stars)
    except Exception as exc:
        log.error("clinvar_sqlite_error", op="same_aa", error=str(exc))
        return []

    results: list[ClinVarRecord] = []
    # Self-match exclusion: PS1 requires a DIFFERENT nucleotide change
    # producing the same AA. If a ClinVar row matches the input variant by
    # CHROM:POS:REF:ALT it is the variant itself and would let PS1 "vote
    # for itself". We strip the chr prefix on both sides because ClinVar
    # historically stored chromosomes both with and without the prefix.
    for r in rows:
        comp_chrom = strip_chr(str(r[8])) if r[8] is not None else None
        comp_pos = r[9]
        if (excl_chrom is not None and exclude_pos is not None
                and exclude_ref is not None and exclude_alt is not None
                and comp_chrom == excl_chrom and comp_pos == exclude_pos
                and r[10] == exclude_ref and r[11] == exclude_alt):
            continue
        # Codon-proximity guard: reject a far-away comparator that only shares
        # the amino_acid_change STRING (a transcript-numbering collision). A
        # comparator with no recorded position is kept (cannot be disproven).
        if (proximity and comp_pos is not None
                and (comp_chrom != excl_chrom
                     or abs(comp_pos - exclude_pos) > codon_window)):
            continue
        results.append(ClinVarRecord(
            variation_id=str(r[0]),
            clinical_significance=r[1],
            review_status=r[2],
            star_rating=r[3],
            gene_symbol=r[4],
            hgvs_c=r[5],
            hgvs_p=r[6],
            amino_acid_change=r[7],
            chrom=comp_chrom, pos=comp_pos, ref=r[10], alt=r[11],
        ))
    return results


def query_same_codon_different_aa(
    db_path: Path,
    gene_symbol: str,
    codon_position: Optional[int],
    hgvs_p: Optional[str],
    min_stars: int = 1,
    query_chrom: Optional[str] = None,
    query_pos: Optional[int] = None,
    codon_window: int = 2,
) -> list[ClinVarRecord]:
    """Return ClinVar records at same codon with different AA change (PM5).

    Codon-proximity guard (``query_chrom``/``query_pos``, ``codon_window``): like
    PS1, a genuine same-codon comparator lies within 2 bp of the candidate, so a
    far-away row that merely shares ``codon_position`` is a transcript-numbering
    collision (e.g. a PTEN long-isoform residue numbered the same as a MANE
    codon) and is rejected. The guard only fires when the candidate coordinate is
    supplied AND the comparator has a recorded position."""
    p_change = _protein_change_only(hgvs_p)
    if not _db_exists(db_path) or codon_position is None:
        return []
    try:
        rows = _rows_same_codon(db_path, gene_symbol, codon_position,
                                "%:" + (p_change or ""), min_stars)
    except Exception as exc:
        log.error("clinvar_sqlite_error", op="same_codon", error=str(exc))
        return []

    q_chrom = strip_chr(query_chrom) if query_chrom else None
    proximity = q_chrom is not None and query_pos is not None

    # PM5 compares to an established pathogenic *missense* at the same residue.
    # codon_position is also populated for truncating changes (p.ArgNNNTer / *),
    # so a pathogenic nonsense/frameshift at this residue would otherwise fire
    # PM5 spuriously. Restrict the comparator to genuine missense (hgvs_p ending
    # in a 3-letter amino acid, not Ter/*) via _is_missense_p.
    out: list[ClinVarRecord] = []
    for r in rows:
        if not _is_missense_p(r[6]):
            continue
        comp_chrom = strip_chr(str(r[8])) if r[8] is not None else None
        comp_pos = r[9]
        if (proximity and comp_pos is not None
                and (comp_chrom != q_chrom
                     or abs(comp_pos - query_pos) > codon_window)):
            continue
        out.append(ClinVarRecord(
            variation_id=str(r[0]),
            clinical_significance=r[1],
            review_status=r[2],
            star_rating=r[3],
            gene_symbol=r[4],
            hgvs_c=r[5],
            hgvs_p=r[6],
            amino_acid_change=r[7],
            chrom=comp_chrom, pos=comp_pos, ref=r[10], alt=r[11],
        ))
    return out


# _GENE_FILTER_NOTE: in the position-anchored queries below the gene filter is
# written ``+gene_symbol = ?``. The unary ``+`` stops SQLite from using an index
# for that term; without it the planner (no ANALYZE statistics) chose the
# gene_symbol index and scanned every ClinVar row of the gene (~70 ms per query
# for BRCA2, 93% of the classification time of a BRCA saturation batch) instead
# of the (chrom, pos) index (~0.01 ms). The result is unchanged.


def query_same_splice_site(
    db_path: Path,
    gene_symbol: str,
    chrom: str,
    pos: int,
    ref: str,
    alt: str,
    min_stars: int = 1,
) -> list[ClinVarRecord]:
    """P/LP ClinVar variants at the SAME genomic position with a DIFFERENT alt —
    the splicing counterpart of PS1.

    PS1's amino-acid rule cannot fire for intronic/splice variants (they have no
    protein change). The ClinGen SVI splicing extension instead recognises a
    different nucleotide change at the same splice-site position as having the
    same predicted effect. A shared genomic position is highly specific, so this
    matches on chrom+pos (different alt), restricted to the same gene and to
    reviewed (>=min_stars) P/LP submissions. Excludes the variant itself."""
    if not _db_exists(db_path) or pos is None:
        return []
    c1, c2 = chrom_candidates(chrom)
    try:
        con = _get_conn(db_path)
        rows = con.execute(
            """
            SELECT variation_id, clinical_significance, review_status, star_rating,
                   gene_symbol, hgvs_c, hgvs_p, amino_acid_change, chrom, pos, ref, alt
            FROM variants
            WHERE chrom IN (?, ?)
              AND pos = ?
              AND NOT (ref = ? AND alt = ?)
              AND +gene_symbol = ?  -- '+': use idx_chrom_pos (see _GENE_FILTER_NOTE)
              AND star_rating >= ?
              AND clinical_significance IN (
                  'Pathogenic', 'Likely pathogenic', 'Pathogenic/Likely pathogenic'
              )
            """,
            (c1, c2, pos, ref, alt, gene_symbol, min_stars),
        ).fetchall()
    except Exception as exc:
        log.error("clinvar_sqlite_error", op="same_splice_site", error=str(exc))
        return []
    return [
        ClinVarRecord(
            variation_id=str(r[0]),
            clinical_significance=r[1],
            review_status=r[2],
            star_rating=r[3],
            gene_symbol=r[4],
            hgvs_c=r[5],
            hgvs_p=r[6],
            amino_acid_change=r[7],
            chrom=strip_chr(str(r[8])) if r[8] is not None else None,
            pos=r[9], ref=r[10], alt=r[11],
        )
        for r in rows
    ]


_CANON_OFFSET_RE = re.compile(r"c\.[-*]?\d+([+-])([12])(?![0-9])")


def query_splice_dinucleotide_partner(
    db_path: Path,
    gene_symbol: str,
    chrom: str,
    pos: int,
    sign: str,
    offset: int,
    min_stars: int = 1,
) -> list[ClinVarRecord]:
    """P/LP ClinVar variants at the OTHER position of the same canonical ±1,2
    dinucleotide (ClinGen SVI splicing, Walker et al. 2023, Table 2: "within the
    same splice donor/acceptor ±1,2 dinucleotide").

    The variant under assessment sits at intronic offset ``sign``+``offset``
    (e.g. ``+1``); the partner is the adjacent genomic base (pos−1 or pos+1,
    depending on the strand) carrying the complementary offset (``+2``). A
    record is accepted when it lies at pos±1 and its HGVS c. name has the
    partner offset, which identifies the same dinucleotide without needing the
    strand or the transcript numbering."""
    if not _db_exists(db_path) or pos is None or offset not in (1, 2) or sign not in "+-":
        return []
    partner = f"{sign}{3 - offset}"
    c1, c2 = chrom_candidates(chrom)
    try:
        con = _get_conn(db_path)
        rows = con.execute(
            """
            SELECT variation_id, clinical_significance, review_status, star_rating,
                   gene_symbol, hgvs_c, hgvs_p, amino_acid_change, chrom, pos, ref, alt
            FROM variants
            WHERE chrom IN (?, ?)
              AND pos IN (?, ?)
              AND +gene_symbol = ?  -- '+': use idx_chrom_pos (see _GENE_FILTER_NOTE)
              AND star_rating >= ?
              AND clinical_significance IN (
                  'Pathogenic', 'Likely pathogenic', 'Pathogenic/Likely pathogenic'
              )
            """,
            (c1, c2, pos - 1, pos + 1, gene_symbol, min_stars),
        ).fetchall()
    except Exception as exc:
        log.error("clinvar_sqlite_error", op="splice_dinucleotide", error=str(exc))
        return []
    out = []
    for r in rows:
        m = _CANON_OFFSET_RE.search(r[5] or "")
        if not m or f"{m.group(1)}{m.group(2)}" != partner:
            continue
        out.append(ClinVarRecord(
            variation_id=str(r[0]), clinical_significance=r[1], review_status=r[2],
            star_rating=r[3], gene_symbol=r[4], hgvs_c=r[5], hgvs_p=r[6],
            amino_acid_change=r[7],
            chrom=strip_chr(str(r[8])) if r[8] is not None else None,
            pos=r[9], ref=r[10], alt=r[11],
        ))
    return out


def query_plp_window(
    db_path: Path,
    gene_symbol: str,
    chrom: str,
    pos: int,
    flank: int = 30,
    min_stars: int = 1,
) -> list[ClinVarRecord]:
    """P/LP ClinVar variants of *gene_symbol* within ``pos ± flank`` (used for the
    BMPR2 splice-motif PS1 rule, where the comparator may lie anywhere in the
    same donor/acceptor motif)."""
    if not _db_exists(db_path) or pos is None:
        return []
    c1, c2 = chrom_candidates(chrom)
    try:
        con = _get_conn(db_path)
        rows = con.execute(
            """
            SELECT variation_id, clinical_significance, review_status, star_rating,
                   gene_symbol, hgvs_c, hgvs_p, amino_acid_change, chrom, pos, ref, alt
            FROM variants
            WHERE chrom IN (?, ?)
              AND pos BETWEEN ? AND ?
              AND +gene_symbol = ?  -- '+': use idx_chrom_pos (see _GENE_FILTER_NOTE)
              AND star_rating >= ?
              AND clinical_significance IN (
                  'Pathogenic', 'Likely pathogenic', 'Pathogenic/Likely pathogenic'
              )
            """,
            (c1, c2, pos - flank, pos + flank, gene_symbol, min_stars),
        ).fetchall()
    except Exception as exc:
        log.error("clinvar_sqlite_error", op="plp_window", error=str(exc))
        return []
    return [
        ClinVarRecord(
            variation_id=str(r[0]), clinical_significance=r[1], review_status=r[2],
            star_rating=r[3], gene_symbol=r[4], hgvs_c=r[5], hgvs_p=r[6],
            amino_acid_change=r[7],
            chrom=strip_chr(str(r[8])) if r[8] is not None else None,
            pos=r[9], ref=r[10], alt=r[11],
        )
        for r in rows
    ]


def has_benign_at_codon(
    db_path: Path,
    gene_symbol: str,
    codon_position: Optional[int],
    min_stars: int = 1,
) -> bool:
    """True if any Benign/Likely benign variant is recorded at this codon.

    Several PM5-Grantham VCEPs (PIK3CD, PIK3R1, GALT, …) bar PM5 at a codon where
    *any* benign variant is known. Restricted to genuine missense comparators
    (via ``_is_missense_p``) for parity with the same-codon pathogenic query."""
    if not _db_exists(db_path) or codon_position is None:
        return False
    try:
        rows = _rows_benign_at_codon(db_path, gene_symbol, codon_position, min_stars)
    except Exception as exc:
        log.error("clinvar_sqlite_error", op="benign_at_codon", error=str(exc))
        return False
    return any(_is_missense_p(r[0]) for r in rows)


@lru_cache(maxsize=1024)
def _rows_truncating(db_path: Path, gene_symbol: str, min_stars: int) -> tuple:
    return tuple(_get_conn(db_path).execute(
        """
        SELECT variation_id, clinical_significance, review_status, star_rating,
               gene_symbol, hgvs_c, hgvs_p, amino_acid_change, chrom, pos, ref, alt
        FROM variants
        WHERE gene_symbol = ?
          AND star_rating >= ?
          AND clinical_significance IN (
              'Pathogenic', 'Likely pathogenic', 'Pathogenic/Likely pathogenic',
              'Benign', 'Likely benign', 'Benign/Likely benign'
          )
          AND (hgvs_p LIKE '%Ter%' OR hgvs_p LIKE '%fs%' OR hgvs_p LIKE '%*%')
        """,
        (gene_symbol, min_stars),
    ).fetchall())


def query_truncating_variants(
    db_path: Path, gene_symbol: Optional[str], min_stars: int = 1,
) -> list[ClinVarRecord]:
    """P/LP and B/LB nonsense / frameshift records of a gene (>= ``min_stars``):
    the informative variants of the SCID VCEP PM5 point table."""
    if not _db_exists(db_path) or not gene_symbol:
        return []
    try:
        rows = _rows_truncating(db_path, gene_symbol, min_stars)
    except Exception as exc:
        log.error("clinvar_sqlite_error", op="truncating", error=str(exc))
        return []
    out = []
    for r in rows:
        hp = (r[6] or "").split(":")[-1]
        if not hp or "ext" in hp or not _TRUNC_P_RE.search(hp):
            continue
        out.append(ClinVarRecord(
            variation_id=str(r[0]), clinical_significance=r[1], review_status=r[2],
            star_rating=r[3], gene_symbol=r[4], hgvs_c=r[5], hgvs_p=r[6],
            amino_acid_change=r[7],
            chrom=strip_chr(str(r[8])) if r[8] is not None else None,
            pos=r[9], ref=r[10], alt=r[11],
        ))
    return out


def query_pm4_deletion_content(
    db_path: Path,
    gene_symbol: str,
    chrom: str,
    start: int,
    end: int,
    min_stars: int = 1,
) -> Optional[str]:
    """Highest-significance ClinVar variant within a deleted genomic region, for
    the SCID-panel PM4 rule ("the deleted region must contain a known P/LP
    [→Moderate] or VUS [→Supporting] variant").

    Returns ``"pathogenic"`` when a Pathogenic / Likely pathogenic variant lies
    in ``[start, end]`` on *chrom* for *gene_symbol*; else ``"vus"`` when an
    Uncertain-significance variant does; else ``None``. (The spec's "not
    predicted/observed to alter splicing" qualifier is not modelled here — the
    presence of a curated P/LP or VUS in the deleted span is the signal.)"""
    if not _db_exists(db_path):
        return None
    q_chrom = strip_chr(chrom)
    try:
        con = _get_conn(db_path)
        rows = con.execute(
            """
            SELECT clinical_significance
            FROM variants
            WHERE gene_symbol = ?
              AND star_rating >= ?
              AND pos BETWEEN ? AND ?
              AND (chrom = ? OR chrom = ?)
            """,
            (gene_symbol, min_stars, start, end, q_chrom, "chr" + q_chrom),
        ).fetchall()
    except Exception as exc:
        log.error("clinvar_sqlite_error", op="pm4_deletion_content", error=str(exc))
        return None
    sigs = {(r[0] or "").lower() for r in rows}
    if sigs & {"pathogenic", "likely pathogenic", "pathogenic/likely pathogenic"}:
        return "pathogenic"
    if "uncertain significance" in sigs:
        return "vus"
    return None


def _sum_column(db_path: Path, column: str, chrom: str, pos: int, ref: str, alt: str) -> int:
    """Return SUM(column) across SCV rows for a variant; 0 if column/DB missing.

    Shared helper for the three text-mined evidence counters (PS3, PS4, PP1).
    Each counter column is populated by the clinvar_builder when scanning
    SCV free text — see local_db/clinvar_builder. Returning 0 on missing
    column (OperationalError) lets us read older databases built before a
    given counter was added, without forcing a full rebuild."""
    if not _db_exists(db_path):
        return 0
    # chrom_candidates returns both "1" and "chr1" forms because the ClinVar
    # build pipeline sometimes loaded one or the other depending on source
    # file. Searching both forms avoids relying on a normalised schema.
    c1, c2 = chrom_candidates(chrom)
    try:
        con = _get_conn(db_path)
        row = con.execute(
            f"""
            SELECT COALESCE(SUM({column}), 0)
            FROM variants
            WHERE chrom IN (?, ?) AND pos = ? AND ref = ? AND alt = ?
            """,
            (c1, c2, pos, ref, alt),
        ).fetchone()
        return int(row[0]) if row and row[0] is not None else 0
    except sqlite3.OperationalError:
        # Old ClinVar build without this column — backward-compatible no-op.
        return 0
    except Exception as exc:
        log.error("clinvar_sqlite_error", op=column, error=str(exc))
        return 0


def query_affected_cases(db_path: Path, chrom: str, pos: int, ref: str, alt: str) -> int:
    """Total SCV submissions reporting this variant in affected cases (PS4)."""
    return _sum_column(db_path, "affected_cases", chrom, pos, ref, alt)


def query_functional_evidence(db_path: Path, chrom: str, pos: int, ref: str, alt: str) -> int:
    """Total SCV submissions describing damaging functional studies (PS3)."""
    return _sum_column(db_path, "functional_evidence", chrom, pos, ref, alt)


def query_functional_pmids(db_path: Path, chrom: str, pos: int, ref: str, alt: str,
                           include_expert_panel: bool = True) -> Optional[set[str]]:
    """Distinct PMIDs cited by SCVs describing a damaging functional study (PS3
    text mining; ACMG codes are removed from the texts at build time). PMIDs from
    expert-panel / practice-guideline narratives are stored with the ``ep:`` prefix:
    returned as plain PMIDs, or dropped when ``include_expert_panel`` is False.
    ``None`` for an old ClinVar build without the ``functional_pmids`` column
    (caller falls back to the SCV count)."""
    d = query_functional_pmids_by_source(db_path, chrom, pos, ref, alt)
    if d is None:
        return None
    other, ep = d
    return other | ep if include_expert_panel else other


def query_functional_pmids_by_source(db_path: Path, chrom: str, pos: int, ref: str,
                                     alt: str) -> Optional[tuple[set[str], set[str]]]:
    """(PMIDs from other SCVs, PMIDs from expert-panel SCV narratives); see
    query_functional_pmids."""
    if not _db_exists(db_path):
        return set(), set()
    c1, c2 = chrom_candidates(chrom)
    try:
        con = _get_conn(db_path)
        rows = con.execute(
            """
            SELECT functional_pmids FROM variants
            WHERE chrom IN (?, ?) AND pos = ? AND ref = ? AND alt = ?
            """,
            (c1, c2, pos, ref, alt),
        ).fetchall()
    except sqlite3.OperationalError:
        return None
    except Exception as exc:
        log.error("clinvar_sqlite_error", op="functional_pmids", error=str(exc))
        return set(), set()
    other: set[str] = set()
    ep: set[str] = set()
    for (v,) in rows:
        for x in (v or "").split(","):
            if x.startswith("ep:"):
                ep.add(x[3:])
            elif x:
                other.add(x)
    return other, ep


def query_expert_panel_criteria(db_path: Path, chrom: str, pos: int, ref: str, alt: str) -> dict[str, str]:
    """Criteria (PS3/PS4/PP1) applied by a ClinGen expert panel to this variant in
    ClinVar (review status >= 3 stars), as ``{code: strength}``. PS3 is stored but
    not used by the PS3 evaluator (only PS4 / PP1 are imported). Empty for an old
    build without the ``ep_criteria`` column."""
    if not _db_exists(db_path):
        return {}
    c1, c2 = chrom_candidates(chrom)
    try:
        con = _get_conn(db_path)
        rows = con.execute(
            """
            SELECT ep_criteria FROM variants
            WHERE chrom IN (?, ?) AND pos = ? AND ref = ? AND alt = ?
              AND star_rating >= 3 AND ep_criteria IS NOT NULL
            """,
            (c1, c2, pos, ref, alt),
        ).fetchall()
    except sqlite3.OperationalError:
        return {}
    except Exception as exc:
        log.error("clinvar_sqlite_error", op="ep_criteria", error=str(exc))
        return {}
    rank = {"Supporting": 1, "Moderate": 2, "Strong": 3, "VeryStrong": 4}
    out: dict[str, str] = {}
    for (v,) in rows:
        for item in (v or "").split(";"):
            code, _, st = item.partition(":")
            if code and st and rank.get(st, 0) > rank.get(out.get(code, ""), 0):
                out[code] = st
    return out


def query_segregation_evidence(db_path: Path, chrom: str, pos: int, ref: str, alt: str) -> int:
    """Total SCV submissions describing cosegregation with disease (PP1)."""
    return _sum_column(db_path, "segregation_evidence", chrom, pos, ref, alt)


# Benign-direction strength rank — strongest cited BS2 wins across the (possibly
# several, per-condition) expert-panel RCVs for one variant. Mirrors the
# clinvar_builder rank so the same ordering is used on both write and read.
_BS2_STRENGTH_RANK = {"Supporting": 1, "Moderate": 2, "Strong": 3, "VeryStrong": 4}


def query_bs2_benign_evidence(
    db_path: Path, chrom: str, pos: int, ref: str, alt: str
) -> tuple[bool, Optional[str]]:
    """Expert-panel (>=3 star) ClinVar BS2 for this variant: ``(has_bs2, strength)``.

    ``strength`` is the strongest cited label (``VeryStrong``/``Strong``/
    ``Moderate``/``Supporting``); a bare "BS2" was normalised to ``Strong`` at
    build time. Used as the BS2 fallback for genes whose VCEP bars gnomAD
    population data (CDH1, TP53, SERPINC1, ...) but whose 3-star review already
    applied BS2 from an internal cohort. Returns ``(False, None)`` for an old DB
    built before the bs2 columns existed (OperationalError) — backward
    compatible, no rebuild forced for callers that don't need BS2."""
    if not _db_exists(db_path):
        return False, None
    c1, c2 = chrom_candidates(chrom)
    try:
        con = _get_conn(db_path)
        rows = con.execute(
            """
            SELECT bs2_strength
            FROM variants
            WHERE chrom IN (?, ?) AND pos = ? AND ref = ? AND alt = ?
              AND bs2_evidence > 0 AND star_rating >= 3
            """,
            (c1, c2, pos, ref, alt),
        ).fetchall()
    except sqlite3.OperationalError:
        return False, None  # old ClinVar build without the bs2 columns
    except Exception as exc:
        log.error("clinvar_sqlite_error", op="bs2_benign", error=str(exc))
        return False, None
    if not rows:
        return False, None
    best: Optional[str] = None
    best_rank = -1
    for (strength,) in rows:
        label = strength or "Strong"  # bare BS2 applies at its Strong default
        rank = _BS2_STRENGTH_RANK.get(label, 3)
        if rank > best_rank:
            best, best_rank = label, rank
    return True, best


def query_hotspot_cluster(
    db_path: Path,
    gene_symbol: str,
    protein_position: Optional[int],
    window: int = 25,
    min_path_variants: int = 3,
    chrom: Optional[str] = None,
    pos: Optional[int] = None,
    ref: Optional[str] = None,
    alt: Optional[str] = None,
    min_stars: int = 1,
) -> tuple[bool, str]:
    """
    Return (is_hotspot, evidence) for the former PM1 ClinVar hotspot heuristic
    (genes without VCEP-curated hotspot definitions). No longer used for
    classification (PM1 for such genes comes from curated evidence only); kept
    for the calibration analysis against the VCEP-defined PM1 regions.

    The region is a hotspot when it contains >= ``min_path_variants`` distinct
    P/LP *missense* changes (>= ``min_stars``) within +/- ``window`` amino acids
    and no B/LB missense change. Only missense changes are counted (nonsense,
    frameshift and synonymous records that share a codon number are a different
    mechanism), and the query variant itself is excluded when its coordinates are
    given, so a variant cannot contribute to its own hotspot (Genome Medicine
    revision, Reviewer 3).
    """
    if not _db_exists(db_path) or protein_position is None:
        return False, "No protein position or DB unavailable"
    try:
        con = _get_conn(db_path)
        rows = con.execute(
            """
            SELECT chrom, pos, ref, alt, hgvs_p, amino_acid_change, clinical_significance
            FROM variants
            WHERE gene_symbol = ?
              AND codon_position BETWEEN ? AND ?
              AND star_rating >= ?
              AND clinical_significance IN (?,?,?,?,?,?)
            """,
            (gene_symbol, protein_position - window, protein_position + window,
             min_stars, *_PP2_PATH, *_PP2_BENIGN),
        ).fetchall()
    except Exception as exc:
        log.error("clinvar_sqlite_error", op="hotspot", error=str(exc))
        return False, str(exc)

    q_chrom = _strip_chr_prefix(chrom) if chrom is not None else None
    path_changes: set[str] = set()
    benign_changes: set[str] = set()
    for r_chrom, r_pos, r_ref, r_alt, hgvs_p, aa_change, sig in rows:
        if not _is_missense_p(hgvs_p):
            continue
        if (q_chrom is not None and pos is not None
                and _strip_chr_prefix(str(r_chrom)) == q_chrom and r_pos == pos
                and r_ref == ref and r_alt == alt):
            continue  # the query variant itself
        key = aa_change or hgvs_p
        if sig in _PP2_PATH:
            path_changes.add(key)
        else:
            benign_changes.add(key)

    count = len(path_changes)
    benign_count = len(benign_changes)
    if benign_count > 0:
        return False, (
            f"Benign missense variation present within {window} aa of position "
            f"{protein_position} in {gene_symbol} ({benign_count} B/LB variant(s)) "
            "— PM1 not applicable"
        )
    if count >= min_path_variants:
        return True, (
            f"Hotspot cluster (heuristic): {count} other P/LP missense variants "
            f"within {window} aa of position {protein_position} in {gene_symbol}, "
            "no B/LB missense"
        )
    return False, (
        f"No hotspot cluster ({count} other P/LP missense in +/-{window} aa; "
        f"needs >= {min_path_variants})"
    )


def _strip_chr_prefix(c: str) -> str:
    return c[3:] if c.lower().startswith("chr") else c


# --- PP2: missense is a common disease mechanism with low benign missense rate ---
_PP2_PATH = ("Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic")
_PP2_BENIGN = ("Benign", "Likely benign", "Benign/Likely benign")
# Eligibility thresholds, selected against the VCEP PP2 decisions (gene-level
# train/test split; see Config.pp2_* and reviewer3/pm1_pp2_calibration.py).
_PP2_MIN_PATH = 5            # missense must be a *recurrent* pathogenic mechanism
_PP2_MAX_BENIGN_FRAC = 0.05  # gene must have a low rate of benign missense
_PP2_MIN_MIS_Z = 3.09        # gnomAD missense Z-score qualifying a constrained gene
# The Z-score rescue must still see a modest benign-missense rate: a gene with
# many benign missense variants is not PP2-eligible no matter how constrained
# gnomAD says it is. Without this ceiling the Z branch let such genes through.
_PP2_Z_MAX_BENIGN_FRAC = 0.30

# Match a missense protein change (p.Val377Ile); the trailing AA must not be
# Ter (stop). We use the 3-letter HGVS form because ClinVar normalises to it.
# The ``(?![a-z])`` lookahead rejects a frameshift (``p.Pro38LeufsTer5``) or
# extension (``...ext...``): without it the regex consumed only the leading
# "Pro38Leu" and a frameshift read as the missense P38L (the PTEN PS1 false
# positive, ClinVar 8376184).
_MISSENSE_RE = re.compile(r"p\.[A-Z][a-z]{2}\d+([A-Z][a-z]{2})(?![a-z])")


def _is_missense_p(hgvs_p: Optional[str]) -> bool:
    """Recognise true missense (not stop-gain, frameshift, or synonymous).
    Used to filter ClinVar P/LP rows so PP2 / PVS1-cap counts include only
    missense changes — counting truncating variants here would mix
    mechanisms and break the missense-dominant heuristic."""
    if not hgvs_p:
        return False
    m = _MISSENSE_RE.search(hgvs_p)
    return bool(m) and m.group(1) != "Ter"


# PP2 eligibility is a pure function of (gene, mis_z) — it scans every P/LP
# and B/LB missense record for the gene, which is the single most expensive
# ClinVar query (the `fetchall` hotspot in profiling). Genes recur constantly
# across a panel/exome, so caching per-gene collapses thousands of repeated
# full-gene scans into one per unique gene. Results are identical to the
# uncached version — this is memoisation, not a logic change.
@lru_cache(maxsize=8192)
def query_pp2_eligible(
    db_path: Path,
    gene_symbol: Optional[str],
    mis_z: float | None = None,
    min_stars: int = 1,
    common_missense: int = 0,
    min_path: int = _PP2_MIN_PATH,
    max_benign_frac: float = _PP2_MAX_BENIGN_FRAC,
    min_mis_z: float = _PP2_MIN_MIS_Z,
    z_max_benign_frac: float = _PP2_Z_MAX_BENIGN_FRAC,
) -> tuple[bool, str]:
    """PP2 eligibility (ClinVar + gnomAD missense constraint).

    The gene qualifies when missense is a recurrent pathogenic mechanism
    (>= min_path P/LP missense, >=1 star) AND at least one of:
      (a) ClinVar benign missense rate <= max_benign_frac, OR
      (b) gnomAD missense Z-score >= min_mis_z (constrained gene).

    The Z-score branch matches Franklin's PP2 logic and rescues genes with a
    slightly elevated benign-missense rate that are nonetheless strongly
    constrained against missense (e.g. clean tumour-suppressor / kinase genes).

    ``common_missense`` is the number of gnomAD missense variants in the gene
    whose allele frequency meets the gene's BS1 threshold (precomputed by
    scripts/build_pp2_gene_stats.py). They are added to the benign side, because
    ClinVar under-reports benign missense variation for genes that are rarely
    tested (Genome Medicine revision, Reviewer 3). Thresholds are parameters so
    that they can be set from Config.
    """
    if not _db_exists(db_path) or not gene_symbol:
        return False, "No gene or DB unavailable"
    try:
        con = _get_conn(db_path)
        rows = con.execute(
            """
            SELECT hgvs_p, clinical_significance
            FROM variants
            WHERE gene_symbol = ?
              AND star_rating >= ?
              AND clinical_significance IN (?,?,?,?,?,?)
            """,
            (gene_symbol, min_stars, *_PP2_PATH, *_PP2_BENIGN),
        ).fetchall()
    except Exception as exc:
        log.error("clinvar_sqlite_error", op="pp2", error=str(exc))
        return False, str(exc)

    path = sum(1 for hp, sig in rows if sig in _PP2_PATH and _is_missense_p(hp))
    benign_clinvar = sum(1 for hp, sig in rows if sig in _PP2_BENIGN and _is_missense_p(hp))
    benign = benign_clinvar + max(0, int(common_missense or 0))
    total = path + benign
    src = (f"ClinVar B/LB {benign_clinvar} + gnomAD common {common_missense}"
           if common_missense else f"ClinVar B/LB {benign_clinvar}")

    if path < min_path:
        return False, (
            f"{gene_symbol}: only {path} P/LP missense (<{min_path}) — PP2 not applicable"
        )

    frac = benign / total if total else 0.0
    benign_ok = frac <= max_benign_frac
    z_ok = (
        mis_z is not None
        and mis_z >= min_mis_z
        and frac <= z_max_benign_frac
    )

    if benign_ok:
        return True, (
            f"{gene_symbol}: {path} P/LP missense, benign missense rate {frac:.0%} "
            f"({benign}/{total}; {src}) — missense is a common disease mechanism"
        )
    if z_ok:
        return True, (
            f"{gene_symbol}: {path} P/LP missense, missense Z={mis_z:.2f} "
            f">= {min_mis_z} (constrained against missense; benign rate {frac:.0%} "
            f"{benign}/{total} <= {z_max_benign_frac:.0%} permitted via Z-score branch)"
        )
    # Neither branch qualifies — report why, distinguishing a low Z-score from a
    # high-Z gene blocked by the benign-rate ceiling on the rescue branch.
    if mis_z is None:
        z_note = ", missense Z unavailable"
    elif mis_z < min_mis_z:
        z_note = f", missense Z={mis_z:.2f} < {min_mis_z}"
    else:
        z_note = (
            f", missense Z={mis_z:.2f} but benign rate {frac:.0%} "
            f"> {z_max_benign_frac:.0%} Z-rescue ceiling"
        )
    return False, (
        f"{gene_symbol}: benign missense rate {frac:.0%} > {max_benign_frac:.0%} "
        f"({benign}/{total}; {src}){z_note} — PP2 not applicable"
    )


# --- PVS1: is loss-of-function an established disease mechanism for the gene? ---
# Both PVS1 helpers are per-gene aggregates, so they are memoised for the same
# reason as query_pp2_eligible: a gene's ClinVar null/missense counts do not
# change within a run, and panels hit the same genes repeatedly.
@lru_cache(maxsize=8192)
def query_pathogenic_null_count(
    db_path: Path,
    gene_symbol: Optional[str],
    min_stars: int = 1,
) -> int:
    """Count P/LP null variants reported in ClinVar for a gene.

    Used by PVS1's LoF-mechanism gate. Counts >=min_stars Pathogenic/Likely-
    pathogenic records that are nonsense or frameshift (HGVS p. contains
    Ter / fs / *) or canonical ±1/2 splice-site changes (HGVS c. ``+1``, ``+2``,
    ``-1``, ``-2`` intronic offsets).
    """
    if not _db_exists(db_path) or not gene_symbol:
        return 0
    try:
        con = _get_conn(db_path)
        rows = con.execute(
            """
            SELECT hgvs_c, hgvs_p
            FROM variants
            WHERE gene_symbol = ?
              AND star_rating >= ?
              AND clinical_significance IN (?,?,?)
            """,
            (gene_symbol, min_stars, *_PP2_PATH),
        ).fetchall()
    except Exception as exc:
        log.error("clinvar_sqlite_error", op="pvs1_null", error=str(exc))
        return 0
    return sum(1 for hc, hp in rows if _is_null_change(hc, hp))


@lru_cache(maxsize=8192)
def query_pathogenic_null_stats(
    db_path: Path,
    gene_symbol: Optional[str],
    min_stars: int = 1,
) -> tuple[int, int]:
    """``(P/LP null variants, all P/LP variants)`` reported in ClinVar for a gene
    (>= ``min_stars``). PVS1's LoF-mechanism gate uses the proportion of null
    variants among the gene's P/LP variants (see ``lof_mechanism_reason``)."""
    if not _db_exists(db_path) or not gene_symbol:
        return 0, 0
    try:
        con = _get_conn(db_path)
        rows = con.execute(
            """
            SELECT hgvs_c, hgvs_p
            FROM variants
            WHERE gene_symbol = ?
              AND star_rating >= ?
              AND clinical_significance IN (?,?,?)
            """,
            (gene_symbol, min_stars, *_PP2_PATH),
        ).fetchall()
    except Exception as exc:
        log.error("clinvar_sqlite_error", op="pvs1_null_stats", error=str(exc))
        return 0, 0
    return sum(1 for hc, hp in rows if _is_null_change(hc, hp)), len(rows)


_TRUNC_P_RE = re.compile(r"(Ter|fs|\*)")
_CANON_SPLICE_RE = re.compile(r"c\.[-*]?\d+[+-][12](?!\d)")


def _is_null_change(hgvs_c: Optional[str], hgvs_p: Optional[str]) -> bool:
    """Nonsense / frameshift (protein HGVS) or canonical ±1/2 splice (cDNA HGVS)."""
    hp = (hgvs_p or "").split(":")[-1]
    if hp and "ext" not in hp and _TRUNC_P_RE.search(hp):
        return True
    return bool(hgvs_c and _CANON_SPLICE_RE.search(hgvs_c))


@lru_cache(maxsize=8192)
def query_pathogenic_missense_count(
    db_path: Path,
    gene_symbol: Optional[str],
    min_stars: int = 1,
) -> int:
    """Count P/LP missense variants reported in ClinVar for a gene.

    Used by PVS1's strength cap (ClinGen SVI): when a gene has few P/LP null
    variants but many P/LP missense, the disease mechanism is missense-dominant
    and a new null variant may not act via the same mechanism, so PVS1 strength
    is limited to Moderate.
    """
    if not _db_exists(db_path) or not gene_symbol:
        return 0
    try:
        con = _get_conn(db_path)
        rows = con.execute(
            """
            SELECT hgvs_p FROM variants
            WHERE gene_symbol = ?
              AND star_rating >= ?
              AND clinical_significance IN (?,?,?)
            """,
            (gene_symbol, min_stars, *_PP2_PATH),
        ).fetchall()
    except Exception as exc:
        log.error("clinvar_sqlite_error", op="pvs1_miss", error=str(exc))
        return 0
    return sum(1 for (hp,) in rows if _is_missense_p(hp))


def query_aa_change_at(
    db_path: Path, chrom: str, pos: int, ref: str, alt: str,
) -> Optional[tuple[str, Optional[str], Optional[str]]]:
    """(gene_symbol, amino_acid_change, hgvs_p) of the ClinVar record at this
    allele, whatever its germline classification, or None."""
    if not _db_exists(db_path):
        return None
    try:
        con = _get_conn(db_path)
        row = con.execute(
            "SELECT gene_symbol, amino_acid_change, hgvs_p FROM variants "
            "WHERE chrom IN (?, ?) AND pos = ? AND ref = ? AND alt = ? LIMIT 1",
            (strip_chr(chrom), "chr" + strip_chr(chrom), pos, ref, alt),
        ).fetchone()
    except Exception as exc:
        log.error("clinvar_sqlite_error", op="aa_change_at", error=str(exc))
        return None
    return tuple(row) if row else None


def has_oncogenicity(db_path: Path) -> bool:
    """True when the ClinVar DB was built with the somatic oncogenicity columns."""
    if not _db_exists(db_path):
        return False
    try:
        cols = {r[1] for r in _get_conn(db_path).execute("PRAGMA table_info(variants)")}
    except Exception:
        return False
    return "oncogenicity" in cols


def query_oncogenic_at_codon(
    db_path: Path,
    gene_symbol: str,
    codon_position: Optional[int],
    chrom: Optional[str] = None,
    pos: Optional[int] = None,
    codon_window: int = 2,
) -> Optional[list[dict]]:
    """ClinVar records classified Oncogenic / Likely oncogenic (somatic
    oncogenicity) at ``codon_position`` of ``gene_symbol``: dicts with
    variation_id, chrom, pos, ref, alt, hgvs_p, aa (e.g. 'V600E'),
    oncogenicity, review_status, stars (best RCV per allele). ``None`` when the
    DB predates the oncogenicity columns. Rows more than ``codon_window`` bp
    from ``pos`` are dropped (transcript-numbering collisions, as for PM5)."""
    if not has_oncogenicity(db_path) or codon_position is None:
        return None
    try:
        rows = _get_conn(db_path).execute(
            """
            SELECT variation_id, chrom, pos, ref, alt, hgvs_p, amino_acid_change,
                   oncogenicity, onc_review_status, onc_stars
            FROM variants
            WHERE gene_symbol = ? AND codon_position = ?
              AND lower(oncogenicity) IN ('oncogenic', 'likely oncogenic',
                                          'oncogenic/likely oncogenic')
            """,
            (gene_symbol, codon_position),
        ).fetchall()
    except Exception as exc:
        log.error("clinvar_sqlite_error", op="oncogenic_at_codon", error=str(exc))
        return None
    q_chrom = strip_chr(chrom) if chrom else None
    best: dict[tuple, dict] = {}
    for r in rows:
        c = strip_chr(str(r[1])) if r[1] is not None else None
        if (q_chrom is not None and pos is not None and r[2] is not None
                and (c != q_chrom or abs(r[2] - pos) > codon_window)):
            continue
        d = {"variation_id": str(r[0]), "chrom": c, "pos": r[2], "ref": r[3], "alt": r[4],
             "hgvs_p": r[5], "aa": r[6], "oncogenicity": r[7], "review_status": r[8] or "",
             "stars": int(r[9] or 0)}
        k = (c, r[2], r[3], r[4])
        if k not in best or d["stars"] > best[k]["stars"]:
            best[k] = d
    return list(best.values())


def query_somatic_impact(db_path: Path, chrom: str, pos: int, ref: str, alt: str
                         ) -> Optional[list[dict]]:
    """ClinVar Somatic Clinical Impact records (one per RCV) of this allele: dicts
    with variation_id, sci, sci_review_status, sci_stars, sci_type, conditions.
    ``None`` when the DB predates these columns."""
    if not _db_exists(db_path):
        return None
    try:
        con = _get_conn(db_path)
        cols = {r[1] for r in con.execute("PRAGMA table_info(variants)")}
        if "sci" not in cols:
            return None
        rows = con.execute(
            "SELECT variation_id, sci, sci_review_status, sci_stars, sci_type, conditions "
            "FROM variants WHERE chrom IN (?, ?) AND pos = ? AND ref = ? AND alt = ? "
            "AND sci IS NOT NULL",
            (strip_chr(chrom), "chr" + strip_chr(chrom), pos, ref, alt),
        ).fetchall()
    except Exception as exc:
        log.error("clinvar_sqlite_error", op="somatic_impact", error=str(exc))
        return None
    return [{"variation_id": str(r[0]), "sci": r[1], "sci_review_status": r[2] or "",
             "sci_stars": int(r[3] or 0), "sci_type": r[4] or "", "conditions": r[5] or ""}
            for r in rows]
