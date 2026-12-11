"""
Local VEP subprocess runner.

Runs Ensembl VEP as a child process with --offline --json and parses
the JSON output into VEPConsequence / AnnotationData structures.
Supports batched execution (default 5000 variants per VEP invocation), with
several invocations run concurrently for large batches.
"""
from __future__ import annotations

import re
import json
import math
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

import structlog

from acmg_classifier.exceptions import VEPRunError
from acmg_classifier.models.annotation import ConsequenceInfo
from acmg_classifier.models.enums import ConsequenceType
from acmg_classifier.models.variant import VariantRecord

log = structlog.get_logger()

# Ensembl VEP consequence term -> internal ConsequenceType.
# Order matters: _SEVERITY_ORDER (derived below) uses dict insertion order
# to define a severity ranking, which transcript-level sorting and
# _most_severe() both rely on. Keep most-severe entries at the top.
_CONSEQUENCE_MAP: dict[str, ConsequenceType] = {
    "frameshift_variant": ConsequenceType.FRAMESHIFT,
    "stop_gained": ConsequenceType.STOP_GAINED,
    "stop_lost": ConsequenceType.STOP_LOST,
    "start_lost": ConsequenceType.START_LOST,
    "splice_acceptor_variant": ConsequenceType.SPLICE_ACCEPTOR,
    "splice_donor_variant": ConsequenceType.SPLICE_DONOR,
    "missense_variant": ConsequenceType.MISSENSE,
    "synonymous_variant": ConsequenceType.SYNONYMOUS,
    "inframe_insertion": ConsequenceType.INFRAME_INSERTION,
    "inframe_deletion": ConsequenceType.INFRAME_DELETION,
    "protein_altering_variant": ConsequenceType.PROTEIN_ALTERING,
    # Sequence Ontology: stop_retained_variant is_a synonymous_variant (a silent
    # change at the stop codon, e.g. p.Ter1864=). Ranked below the in-frame terms
    # so "inframe_deletion&stop_retained_variant" stays an in-frame deletion.
    "stop_retained_variant": ConsequenceType.SYNONYMOUS,
    "splice_region_variant": ConsequenceType.SPLICE_REGION,
    "intron_variant": ConsequenceType.INTRON,
    "5_prime_UTR_variant": ConsequenceType.FIVE_PRIME_UTR,
    "3_prime_UTR_variant": ConsequenceType.THREE_PRIME_UTR,
    "upstream_gene_variant": ConsequenceType.UPSTREAM,
    "downstream_gene_variant": ConsequenceType.DOWNSTREAM,
    "intergenic_variant": ConsequenceType.INTERGENIC,
    "transcript_ablation": ConsequenceType.TRANSCRIPT_ABLATION,
}

_SEVERITY_ORDER = list(_CONSEQUENCE_MAP.keys())
# Map ConsequenceType -> rank (lower = more severe). Used to pick the most impactful
# transcript when multiple MANE Select transcripts overlap the variant.
# First occurrence wins: stop_retained_variant maps to SYNONYMOUS further down,
# which must not move SYNONYMOUS itself below the in-frame types.
_SEVERITY_INDEX: dict[ConsequenceType, int] = {}
for _i, _ct in enumerate(_CONSEQUENCE_MAP.values()):
    _SEVERITY_INDEX.setdefault(_ct, _i)


def _most_severe(terms: list[str]) -> ConsequenceType:
    for term in _SEVERITY_ORDER:
        if term in terms:
            return _CONSEQUENCE_MAP[term]
    return ConsequenceType.OTHER


def _parse_intron_distance(hgvs_c: str | None) -> int | None:
    """Extract the +/- intron distance from an HGVS coding-DNA string.

    HGVS encodes intronic positions as "<exonic_pos>+<n>" or
    "<exonic_pos>-<n>" (e.g. c.123+5, c.123-21). BP7 needs this number to
    decide whether an intronic variant is "deep" enough to be benign by
    distance alone. Returns None when the variant is purely exonic (no
    +/- suffix) so callers can distinguish "no intronic position" from
    "intronic but near the splice site"."""
    import re
    if hgvs_c is None:
        return None
    m = re.search(r"[*]?[\d]+([+-]\d+)", hgvs_c)
    if m:
        try:
            return int(m.group(1))
        except ValueError:
            pass
    return None


# HGVS intronic indel: c.<anchor><+|-><offset>[_<anchor><+|-><offset>]<op>
_INTRONIC_INDEL_RE = re.compile(
    r"^c\.([-*]?\d+)([+-])(\d+)(?:_([-*]?\d+)([+-])(\d+))?(del|dup|ins|delins)")
_SPLICE_RECHECK = frozenset({
    ConsequenceType.SPLICE_DONOR, ConsequenceType.SPLICE_ACCEPTOR,
    ConsequenceType.FRAMESHIFT, ConsequenceType.INFRAME_DELETION,
    ConsequenceType.INFRAME_INSERTION, ConsequenceType.STOP_GAINED,
})


def hgvs_splice_correction(consequence: ConsequenceType,
                           hgvs_c: str | None) -> ConsequenceType:
    """Re-read a splice-site indel from its HGVS (3'-shifted) position.

    VEP calls the consequence at the input position, which the VCF gives
    left-aligned, but writes the HGVS 3'-shifted. A duplication or deletion in
    a repeat next to an exon boundary (c.138+2dup, c.1678+3_1678+6del,
    c.604+3_604+6dup) is then placed over the +1/+2 dinucleotide (or into the
    exon) by left alignment, and VEP reports splice_donor_variant or a
    frameshift although the HGVS-normalised event keeps the GT / AG intact.
    Such indels -- every named position at intronic offset >= 3, a single-base
    duplication of +2 (GT -> GTT) or an insertion after +2 -- are reported as
    splice_region_variant (offset <= 8) or intron_variant instead. Indels that
    name +1 / +2 / -1 / -2 in a range (c.351+1_351+2dup) keep VEP's call: the
    VCEPs treat them as canonical."""
    if consequence not in _SPLICE_RECHECK or not hgvs_c:
        return consequence
    m = _INTRONIC_INDEL_RE.match(hgvs_c.split(":")[-1])
    if not m:
        return consequence
    a1, s1, o1 = m.group(1), m.group(2), int(m.group(3))
    a2, s2, o2 = (m.group(4), m.group(5), int(m.group(6))) if m.group(5) else (a1, s1, o1)
    # Both ends must sit in the same intron on the same side of the same exon
    # boundary; c.377+53_1059+87del spans exons (a multi-exon deletion).
    if s1 != s2 or a1 != a2:
        return consequence
    op = m.group(7)
    lo = min(o1, o2)
    spared = lo >= 3
    if not spared and s1 == "+" and o1 == o2 == 2 and op == "dup":
        spared = True                       # c.N+2dup: GT -> GTT
    if not spared and s1 == "+" and op == "ins" and m.group(5) and lo == 2:
        spared = True                       # c.N+2_N+3insX
    if not spared:
        return consequence
    return ConsequenceType.SPLICE_REGION if lo <= 8 else ConsequenceType.INTRON


def _is_mane_plus_clinical(tc: dict[str, Any]) -> bool:
    """True when VEP (``--mane``) flags the transcript as MANE Plus Clinical.

    VEP's JSON carries the Plus Clinical accession in ``mane_plus_clinical``;
    some releases also list the MANE status in a ``mane`` array
    (e.g. ``["MANE_Plus_Clinical"]``). Both forms are accepted."""
    if tc.get("mane_plus_clinical"):
        return True
    mane = tc.get("mane")
    if isinstance(mane, str):
        mane = [mane]
    if isinstance(mane, (list, tuple)):
        return any("plus" in str(m).lower() and "clinical" in str(m).lower() for m in mane)
    return False


def _parse_transcript(tc: dict[str, Any]) -> ConsequenceInfo | None:
    terms = tc.get("consequence_terms", [])
    gene_id = tc.get("gene_id", "")
    gene_symbol = tc.get("gene_symbol", "")
    transcript_id = tc.get("transcript_id", "")
    biotype = tc.get("biotype", "")
    if not transcript_id:
        return None

    consequence = _most_severe(terms)
    is_canonical = bool(tc.get("canonical"))
    is_mane = bool(tc.get("mane_select"))
    is_mane_pc = _is_mane_plus_clinical(tc)

    hgvs_c = tc.get("hgvsc")
    hgvs_p = tc.get("hgvsp")
    consequence = hgvs_splice_correction(consequence, hgvs_c)
    exon = tc.get("exon")
    intron = tc.get("intron")
    amino_acids = tc.get("amino_acids")

    protein_pos = None
    pp = tc.get("protein_start")
    if pp is not None:
        try:
            protein_pos = int(pp)
        except (TypeError, ValueError):
            pass
    protein_end = None
    pe = tc.get("protein_end")
    if pe is not None:
        try:
            protein_end = int(pe)
        except (TypeError, ValueError):
            pass
    if protein_end is None or (protein_pos is not None and protein_end < protein_pos):
        protein_end = protein_pos

    domains_raw = tc.get("domains", [])
    domains = []
    for d in domains_raw:
        if isinstance(d, dict):
            domains.append(str(d.get("db", "")) + ": " + str(d.get("name", "")))

    # NOTE: aa_change is computed but the ConsequenceInfo model has no
    # `amino_acid_change` field (that field lives on ClinVarRecord). With
    # Pydantic v2 default extra="ignore" this assignment is silently
    # dropped. See docs/cleanup-candidates.md.
    aa_change = None
    if amino_acids and protein_pos:
        parts = amino_acids.split("/")
        if len(parts) == 2:
            aa_change = parts[0] + str(protein_pos) + parts[1]

    # VEP --uniprot emits "swissprot" (preferred) and "trembl" fields. Both can
    # be a single string or a list; the version suffix (e.g. "P38398.4") is
    # stripped to match Brandes 2023 ESM1b filenames ("P38398_LLR.csv").
    # SwissProt is preferred because it is the manually-curated subset that
    # the Brandes archive is built against — TrEMBL is the unreviewed
    # fallback only.
    uniprot_id = None
    sp = tc.get("swissprot") or tc.get("trembl")
    if sp:
        first = sp[0] if isinstance(sp, list) and sp else sp
        if isinstance(first, str) and first:
            uniprot_id = first.split(".", 1)[0]

    return ConsequenceInfo(
        transcript_id=transcript_id,
        gene_id=gene_id,
        gene_symbol=gene_symbol,
        consequence=consequence,
        biotype=biotype,
        is_canonical=is_canonical,
        is_mane_select=is_mane,
        is_mane_plus_clinical=is_mane_pc,
        hgvs_c=hgvs_c,
        hgvs_p=hgvs_p,
        exon=exon,
        intron=intron,
        domains=domains,
        amino_acids=amino_acids,
        protein_position=protein_pos,
        protein_end=protein_end,
        amino_acid_change=aa_change,
        uniprot_id=uniprot_id,
        intron_distance_from_splice=_parse_intron_distance(hgvs_c),
    )


def _apply_mane_fallback(
    consequences: list[ConsequenceInfo],
    mane_map: dict[str, tuple[str, str]] | None,
) -> None:
    """Recover the MANE Select flag when VEP provides none (GRCh37 cache).

    VEP only sets ``mane_select`` in the GRCh38 cache. When no consequence is
    flagged, mark the one whose transcript base accession matches the gene's
    MANE Select RefSeq/Ensembl accession, so the existing MANE-first ordering
    and ``primary_consequence`` pick the MANE-equivalent transcript on GRCh37.
    Mutates ``consequences`` in place; no-op when a real flag already exists."""
    if not mane_map or any(c.is_mane_select for c in consequences):
        return
    for c in consequences:
        mane = mane_map.get(c.gene_symbol)
        if not mane:
            continue
        refseq_base, ensembl_base = mane
        tx_base = c.transcript_id.split(".", 1)[0]
        if tx_base and (tx_base == refseq_base or tx_base == ensembl_base):
            c.is_mane_select = True


def _apply_mane_plus_clinical_fallback(
    consequences: list[ConsequenceInfo],
    pc_map: dict[str, list[tuple[str, str]]] | None,
) -> None:
    """Recover the MANE Plus Clinical flag when VEP provides none (GRCh37).

    Same idea as :func:`_apply_mane_fallback`: match the version-stripped
    RefSeq/Ensembl accession against the gene's Plus Clinical transcripts
    (a gene can have more than one, e.g. GNAS). No-op when VEP already flagged
    a Plus Clinical transcript, or when the map is empty."""
    if not pc_map or any(c.is_mane_plus_clinical for c in consequences):
        return
    for c in consequences:
        tx_base = c.transcript_id.split(".", 1)[0]
        if not tx_base:
            continue
        for refseq_base, ensembl_base in pc_map.get(c.gene_symbol, ()):
            if tx_base == refseq_base or tx_base == ensembl_base:
                c.is_mane_plus_clinical = True
                break


def _parse_vep_record(
    record: dict[str, Any],
    mane_map: dict[str, tuple[str, str]] | None = None,
    pc_map: dict[str, list[tuple[str, str]]] | None = None,
) -> tuple[str, list[ConsequenceInfo]]:
    """Translate one VEP JSON line into (variant_key, [consequences]).

    The 3-step key resolution is defensive: VEP can drop or rename the
    ID column depending on input format, and we MUST recover the original
    CHROM:POS:REF:ALT key because that is the join key the pipeline uses
    to attach VEP results to the input VariantRecord."""
    # 1. VEP echoes back the VCF ID column value as `id` when present —
    #    this is the fastest path and works for variants written by us.
    raw_id = record.get("id", "")
    key = raw_id if raw_id and raw_id != "." else ""

    # 2. If the JSON `id` is missing, parse the original input line that
    #    VEP preserves in `input` (tab-separated VCF fields).
    if not key:
        input_line = record.get("input", "")
        fields = input_line.split("\t") if input_line else []
        if len(fields) >= 3 and fields[2] not in (".", ""):
            key = fields[2]

    # 3. Last resort — reconstruct from VEP's parsed coordinates. This is
    #    SNV-safe but may not exactly match indel keys because VEP can
    #    left-align differently than the input. Used only when both
    #    preferred paths fail.
    if not key:
        chrom = record.get("seq_region_name", "")
        if not chrom.startswith("chr"):
            chrom = "chr" + chrom
        pos = record.get("start", 0)
        alleles = record.get("allele_string", "/").split("/")
        ref = alleles[0] if alleles else ""
        alt = alleles[1] if len(alleles) > 1 else ""
        key = chrom + ":" + str(pos) + ":" + ref + ":" + alt

    consequences: list[ConsequenceInfo] = []
    for tc in record.get("transcript_consequences", []):
        c = _parse_transcript(tc)
        if c:
            consequences.append(c)

    # GRCh37 has no VEP mane_select flag — recover it by accession before sorting.
    _apply_mane_fallback(consequences, mane_map)
    _apply_mane_plus_clinical_fallback(consequences, pc_map)

    # Per-gene most-severe consequence rank. This is the TOP sort key so the gene
    # whose transcript actually overlaps the variant wins across genes, BEFORE the
    # MANE/canonical transcript attributes. Without it, a variant sitting in one
    # gene's coding region but within VEP's default 5 kb of a *neighbouring* gene
    # (e.g. MUTYH/HPDL, PTEN/KLLN, PMS2/RSPH10B/AIMP2) could pick the neighbour's
    # MANE+canonical transcript — a mere upstream/downstream call — over the target
    # gene's coding transcript, because is_mane_select/canonical outranked severity.
    gene_best: dict[str, int] = {}
    for c in consequences:
        idx = _SEVERITY_INDEX.get(c.consequence, 999)
        if idx < gene_best.get(c.gene_symbol, 999):
            gene_best[c.gene_symbol] = idx

    # Pre-sort so AnnotationData.primary_consequence (which picks the first
    # match) sees the clinically-preferred transcript first:
    #   0. Gene with the most-severe consequence (keeps the overlapping gene)
    #   1. MANE Select before non-MANE          } transcript choice WITHIN that gene
    #   2. RefSeq (NM_) before Ensembl (ENST)    }
    #   3. Canonical before non-canonical        }
    #   4. Most-severe consequence within the same rank
    # Using `not` on the booleans inverts True→False so True (preferred)
    # sorts ahead under Python's ascending sort.
    consequences.sort(key=lambda c: (
        gene_best.get(c.gene_symbol, 999),
        not c.is_mane_select,
        not c.transcript_id.startswith("NM_"),
        not c.is_canonical,
        _SEVERITY_INDEX.get(c.consequence, 999),
    ))
    return key, consequences


def vep_process_count(n_chunks: int, workers: int, processes: int = 0) -> int:
    """Concurrent VEP invocations for a batch of ``n_chunks`` chunks.

    ``processes`` > 0 is an explicit cap; 0 picks ``workers // 8`` (each
    invocation keeps at least 8 forks, so VEP's per-fork overhead stays small).
    Never more than the number of chunks, never less than 1."""
    if n_chunks <= 1:
        return 1
    want = processes if processes and processes > 0 else max(1, int(workers or 1) // 8)
    return max(1, min(n_chunks, want))


class LocalVEPRunner:
    def __init__(
        self,
        vep_cmd: str,
        cache_dir: Path,
        fasta: Path,
        assembly: str,
        workers: int = 4,
        mane_map: dict[str, tuple[str, str]] | None = None,
        mane_plus_clinical_map: dict[str, list[tuple[str, str]]] | None = None,
    ) -> None:
        self._vep_cmd = vep_cmd
        self._cache_dir = cache_dir
        self._fasta = fasta
        self._assembly = assembly
        self._workers = workers
        # gene -> (refseq_base, ensembl_base) for recovering the MANE flag on
        # caches that don't provide it (GRCh37). None disables the fallback.
        self._mane_map = mane_map
        # gene -> [(refseq_base, ensembl_base)] of MANE Plus Clinical
        # transcripts, for the same GRCh37 fallback.
        self._pc_map = mane_plus_clinical_map

    def annotate_batch(
        self,
        variants: list[VariantRecord],
        batch_size: int = 5000,
        processes: int = 0,
    ) -> dict[str, list[ConsequenceInfo]]:
        """Annotate a list of variants by chunking them into VEP subprocess calls.

        VEP startup cost (cache load, FASTA index, plugin init) is large —
        typically several seconds — so it is amortised over ``batch_size``
        variants per invocation (input goes through a file, so there is no
        argv/stdin limit). When the batch has several chunks, up to
        ``processes`` invocations run at once (0 = ``workers // 8``), each with
        ``--fork workers // processes`` so the total fork count stays at
        ``workers``. The chunks are sized evenly so the last one does not run
        alone at the end."""
        results: dict[str, list[ConsequenceInfo]] = {}
        if not variants:
            return results
        batch_size = max(1, int(batch_size or 1))
        n_chunks = math.ceil(len(variants) / batch_size)
        n_proc = vep_process_count(n_chunks, self._workers, processes)
        if n_proc > 1:
            # Round the chunk count up to a multiple of the process count and
            # even out the sizes.
            n_chunks = math.ceil(n_chunks / n_proc) * n_proc
        size = math.ceil(len(variants) / n_chunks)
        chunks = [variants[i : i + size] for i in range(0, len(variants), size)]
        forks = max(1, self._workers // n_proc)
        if n_proc <= 1:
            for chunk in chunks:
                results.update(self._run_vep(chunk, forks))
            return results
        log.info("vep_parallel", chunks=len(chunks), processes=n_proc,
                 forks_per_process=forks, chunk_size=size)
        with ThreadPoolExecutor(max_workers=n_proc) as pool:
            for part in pool.map(lambda c: self._run_vep(c, forks), chunks):
                results.update(part)
        return results

    def _run_vep(self, variants: list[VariantRecord],
                 forks: int | None = None) -> dict[str, list[ConsequenceInfo]]:
        with tempfile.TemporaryDirectory() as tmpdir:
            input_path = Path(tmpdir) / "input.vcf"
            output_path = Path(tmpdir) / "output.json"
            self._write_input_vcf(variants, input_path)
            self._exec_vep(input_path, output_path, forks)
            parsed = self._parse_output(output_path)
            annotatable = [v for v in variants if self._is_annotatable(v)]
            # Compare against the DEDUPLICATED key set, not len(annotatable):
            # duplicate CHROM:POS:REF:ALT rows in the batch (repeated VCF lines,
            # multi-allelic splits collapsing to the same key, multi-sample
            # duplicates) collapse to a single VEP output record. That is
            # correct behaviour, so a genuine drop is only a *unique* input key
            # that never appears in `parsed`.
            input_keys = {v.key for v in annotatable}
            missing = [k for k in input_keys if k not in parsed]
            if missing:
                log.warning(
                    "vep_batch_undercount",
                    unique_input=len(input_keys),
                    output=len(parsed),
                    missing=len(missing),
                    missing_sample=missing[:5],
                )
            elif len(annotatable) != len(input_keys):
                # Pure duplicates — no variant was lost. Debug-only so it is
                # suppressed at the default INFO log level.
                log.debug(
                    "vep_batch_duplicate_keys",
                    rows=len(annotatable),
                    unique=len(input_keys),
                )
            return parsed

    @staticmethod
    def _is_annotatable(v: VariantRecord) -> bool:
        """Skip records without a real ALT allele (e.g. ALT='.' no-variant sites)."""
        return bool(v.alt) and v.alt != "."

    def _write_input_vcf(self, variants: list[VariantRecord], path: Path) -> None:
        with path.open("w") as fh:
            fh.write("##fileformat=VCFv4.2\n")
            fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            for v in variants:
                if not self._is_annotatable(v):
                    continue
                chrom = v.chrom[3:] if v.chrom.startswith("chr") else v.chrom
                fh.write(chrom + "\t" + str(v.pos) + "\t" + v.key + "\t" + v.ref + "\t" + v.alt + "\t.\t.\t.\n")

    def _exec_vep(self, input_path: Path, output_path: Path,
                  forks: int | None = None) -> None:
        cmd = [
            self._vep_cmd,
            "--input_file", str(input_path),
            "--output_file", str(output_path),
            "--format", "vcf", "--json",
            "--cache", "--offline",
            "--cache_version", "111",
            "--dir_cache", str(self._cache_dir),
            "--assembly", self._assembly,
            "--merged",
            "--fasta", str(self._fasta),
            # --mane adds the MANE Plus Clinical flag on top of MANE Select.
            "--hgvs", "--hgvsg", "--canonical", "--mane_select", "--mane",
            "--numbers", "--domains", "--symbol", "--biotype",
            "--uniprot",
            "--no_progress",
            "--fork", str(forks or self._workers),
            "--force_overwrite",
        ]
        log.debug("vep_exec", cmd=" ".join(cmd))
        result = subprocess.run(cmd, capture_output=True, text=True)
        if result.returncode != 0:
            raise VEPRunError(
                "VEP exited " + str(result.returncode) + ":\n" + result.stderr[:2000]
            )
        # VEP often emits useful warnings on stderr (skipped variants, missing contigs, etc.)
        if result.stderr.strip():
            log.info("vep_stderr", message=result.stderr.strip()[:2000])

    def _parse_output(self, output_path: Path) -> dict[str, list[ConsequenceInfo]]:
        if not output_path.exists():
            return {}
        results: dict[str, list[ConsequenceInfo]] = {}
        with output_path.open() as fh:
            for line in fh:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                try:
                    record = json.loads(line)
                except json.JSONDecodeError:
                    continue
                key, consequences = _parse_vep_record(record, self._mane_map, self._pc_map)
                results[key] = consequences
        return results
