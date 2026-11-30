#!/usr/bin/env python3
"""Build the eRepo benchmark inputs from an eRepo download.

Input: the tab-delimited eRepo export (``Download`` button of
https://erepo.genome.network/evrepo/ = ``/evrepo/api/summary/classifications/download``).

Outputs (``--out-dir``, file names carry ``--tag``):

* ``erepo-original_<tag>.csv`` -- one row per eRepo record in the format the
  benchmark scripts read (``Gene``, ``RefSeq (NM_)`` without version, ``HGVSc``,
  ``HGVSp``, ``Assertion``, ``Applied Evidence Codes (Met)``) plus provenance
  columns (Allele Registry Id, ClinVar Variation Id, Expert Panel, Approval Date,
  Retracted, Uuid). The transcript / c. change come from ``Variation``
  (``NM_x.v(GENE):c.... (p....)``); records without a parseable Variation take the
  first NM_ c. expression of ``HGVS Expressions``. Retracted records are dropped.
* ``erepo_hg38_<tag>.vcf`` / ``erepo_hg19_<tag>.vcf`` -- one record per
  ``GENE:HGVSc`` (``ID`` and ``INFO NAME``), built from the ClinGen Allele Registry
  genomic HGVS of the record (GRCh38 = highest ``NC_`` version, GRCh37 = second)
  with the reference FASTA, left-normalised (vt). This replaces the TransVar
  conversion + ``fix_vcf_from_erepo_hgvs.py`` correction of earlier snapshots.
  Without ``--fasta37`` the GRCh37 record is the GRCh38 one shifted by the offset
  between the two genomic HGVS starts (the local sequence is the same); an SNV
  whose GRCh37 HGVS reference base differs from the GRCh38 one is dropped.
* ``build_log_<tag>.tsv`` -- records without coordinates and why.

Usage::

    python build_erepo_inputs.py --tabbed erepo-tabbed.tsv --fasta38 GRCh38.fa \\
        [--fasta37 GRCh37.fa] --out-dir inputs --tag nov_2026
"""
from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fix_vcf_from_erepo_hgvs import Fasta, g_to_vcf, _CHR  # noqa: E402

csv.field_size_limit(sys.maxsize)

_VAR = re.compile(r"^(N[MR]_\d+)\.\d+(?:\(([^)]+)\))?:([cn]\.\S+)(?: \((p\.[^)]*)\))?\s*$")
_EXPR_C = re.compile(r"^(NM_\d+)\.\d+:(c\.\S+)$")
_NC = re.compile(r"^(NC_0000\d\d)\.(\d+):(g\.\S+)$")
_G = re.compile(r"g\.(\d+)")

ORIG_COLS = ["Gene", "RefSeq (NM_)", "HGVSc", "HGVSp", "Assertion",
             "Applied Evidence Codes (Met)", "Allele Registry Id", "ClinVar Variation Id",
             "Expert Panel", "Approval Date", "Retracted", "Uuid"]


_PREVALENCE = Path(__file__).resolve().parents[2] / "resources" / "shared" / "disease_prevalence.tsv"


def _vcep_genes() -> frozenset[str]:
    """Genes with a HUVar VCEP row (resources/shared/disease_prevalence.tsv)."""
    try:
        with _PREVALENCE.open(encoding="utf-8") as fh:
            return frozenset(l.split("\t", 1)[0] for l in fh
                             if l.strip() and not l.startswith(("#", "gene_symbol\t")))
    except OSError:
        return frozenset()


VCEP_GENES = _vcep_genes()
_MANE = Path(__file__).resolve().parents[2] / "resources" / "shared" / "mane_exons.tsv"


def _mane_genes() -> dict[str, str]:
    """MANE RefSeq accession (no version) -> gene, for HUVar VCEP genes only."""
    out: dict[str, str] = {}
    try:
        with _MANE.open(encoding="utf-8") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) > 2 and f[0].startswith("NM_") and f[2] in VCEP_GENES:
                    out[f[0].split(".")[0]] = f[2]
    except OSError:
        pass
    return out


MANE_VCEP = _mane_genes()


def choose_gene(hgnc: str, variation_gene: str) -> str:
    """Gene of a record. The eRepo ``HGNC Gene Symbol`` column sometimes names an
    overlapping gene instead of the one the VCEP curated (``NM_005343.3(HRAS)``
    labelled LRRC56, RS1 intronic variants labelled CDKL5, a CAPN3 transcript
    labelled DYSF, RMRP labelled IL7R). Prefer the gene of the ``Variation``
    transcript when it has a HUVar VCEP rule set, then the HGNC symbol when it
    has one, then the ``Variation`` gene."""
    if not variation_gene or variation_gene == hgnc:
        return hgnc or variation_gene
    if variation_gene in VCEP_GENES:
        return variation_gene
    if hgnc in VCEP_GENES:
        return hgnc
    return variation_gene


def parse_record(r: dict) -> dict | None:
    gene = (r.get("HGNC Gene Symbol") or "").strip()
    var = (r.get("Variation") or "").strip()
    nm = c = p = ""
    m = _VAR.match(var)
    relabel = False
    if m:
        nm, c, p = m.group(1), m.group(3), m.group(4) or ""
        vgene = (m.group(2) or "").strip()
        gene = choose_gene(gene, vgene)
        # The HGNC gene replaced a Variation gene of another locus: the c. of the
        # Variation transcript does not describe the VCEP gene.
        relabel = bool(vgene) and gene != vgene
    else:
        for x in (r.get("HGVS Expressions") or "").split(","):
            mm = _EXPR_C.match(x.strip())
            if mm:
                nm, c = mm.group(1), mm.group(2)
                break
    if gene not in VCEP_GENES or relabel:
        # Neither name is a VCEP gene: the Variation transcript belongs to an
        # overlapping gene (ACADVL c.-64T>C given as NM_001365.4(DLG4):c.-1072A>G;
        # IDUA c.299+6C>T as NM_022042.4(SLC26A1):c.*878G>A). Take the MANE
        # transcript of a VCEP gene from HGVS Expressions (highest version). The
        # same when the HGNC gene was kept over a Variation gene of another locus
        # (IDUA c.299+6C>T, not NM_022042.4(SLC26A1):c.*878G>A).
        best: dict[str, tuple[int, str]] = {}
        for x in (r.get("HGVS Expressions") or "").split(","):
            mm = re.match(r"^(NM_\d+)\.(\d+):(c\.\S+)$", x.strip())
            if mm and mm.group(1) in MANE_VCEP and (not relabel or MANE_VCEP[mm.group(1)] == gene):
                ver = int(mm.group(2))
                if mm.group(1) not in best or ver > best[mm.group(1)][0]:
                    best[mm.group(1)] = (ver, mm.group(3))
        if len({MANE_VCEP[a] for a in best}) == 1:
            acc = next(iter(best))
            gene, nm, c, p = MANE_VCEP[acc], acc, best[acc][1], ""
    return {"Gene": gene, "RefSeq (NM_)": nm, "HGVSc": c, "HGVSp": p,
            "Assertion": (r.get("Assertion") or "").strip(),
            "Applied Evidence Codes (Met)": (r.get("Applied Evidence Codes (Met)") or "").strip(),
            "Allele Registry Id": (r.get("Allele Registry Id") or "").strip(),
            "ClinVar Variation Id": (r.get("ClinVar Variation Id") or "").strip(),
            "Expert Panel": (r.get("Expert Panel") or "").strip(),
            "Approval Date": (r.get("Approval Date") or "").strip(),
            "Retracted": (r.get("Retracted") or "").strip(),
            "Uuid": (r.get("Uuid") or "").strip()}


def genomic(r: dict) -> dict[str, tuple[str, str]]:
    """{'38': (chrom, g.), '37': (chrom, g.)} from the NC_ expressions."""
    by: dict[str, dict[int, str]] = {}
    for x in (r.get("HGVS Expressions") or "").split(","):
        m = _NC.match(x.strip())
        if m:
            by.setdefault(m.group(1), {})[int(m.group(2))] = m.group(3)
    if len(by) != 1:
        return {}
    acc, vers = next(iter(by.items()))
    chrom = _CHR.get(acc)
    if chrom is None:
        return {}
    v = sorted(vers, reverse=True)
    out = {"38": (chrom, vers[v[0]])}
    if len(v) > 1:
        out["37"] = (chrom, vers[v[1]])
    return out


def normalize(chrom: str, pos: int, ref: str, alt: str, fa: Fasta) -> tuple[int, str, str]:
    """vt normalisation: right-trim, extend left, left-trim to one anchor base."""
    if len(ref) == 1 and len(alt) == 1:
        return pos, ref, alt
    while True:
        changed = False
        if ref and alt and ref[-1] == alt[-1]:
            ref, alt = ref[:-1], alt[:-1]
            changed = True
        if not ref or not alt:
            pos -= 1
            b = fa.seq(chrom, pos, pos)
            ref, alt = b + ref, b + alt
            changed = True
        if not changed:
            break
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return pos, ref, alt


def _read_vcf(path: str | None) -> dict[str, tuple[str, int, str, str]]:
    out: dict[str, tuple[str, int, str, str]] = {}
    if not path:
        return out
    with open(path, encoding="utf-8") as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            f = ln.rstrip("\r\n").split("\t")
            if f[3] != f[4]:
                out.setdefault(f[2], (f[0], int(f[1]), f[3], f[4]))
    return out


def _start(g: str) -> int | None:
    m = _G.match(g)
    return int(m.group(1)) if m else None


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tabbed", required=True)
    ap.add_argument("--fasta38", required=True)
    ap.add_argument("--fasta37", default=None)
    ap.add_argument("--fallback-vcf38", default=None,
                    help="previous benchmark VCF (GRCh38): records whose eRepo entry has no "
                         "genomic HGVS keep their earlier coordinate")
    ap.add_argument("--fallback-vcf37", default=None)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--tag", required=True)
    a = ap.parse_args()
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    fa38 = Fasta(a.fasta38)
    fa37 = Fasta(a.fasta37) if a.fasta37 else None

    with open(a.tabbed, encoding="utf-8", newline="") as fh:
        raw = list(csv.DictReader(fh, delimiter="\t"))
    orig, recs, log = [], {}, []
    for r in raw:
        if (r.get("Retracted") or "").strip().lower() == "true":
            continue
        o = parse_record(r)
        orig.append(o)
        if not o["HGVSc"] or not o["Gene"]:
            log.append((o["Gene"], o["HGVSc"], o["Allele Registry Id"], "no transcript c. expression"))
            continue
        key = f"{o['Gene']}:{o['HGVSc']}"
        recs.setdefault(key, (o, r))

    with (out / f"erepo-original_{a.tag}.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=ORIG_COLS, lineterminator="\n")
        w.writeheader()
        w.writerows(orig)

    fallback = {"38": _read_vcf(a.fallback_vcf38), "37": _read_vcf(a.fallback_vcf37)}
    vcf = {"38": [], "37": []}
    for key, (o, r) in recs.items():
        g = genomic(r)
        if "38" not in g:
            kept = [asm for asm in ("38", "37") if key in fallback[asm]]
            for asm in kept:
                vcf[asm].append((*fallback[asm][key][:2], key, *fallback[asm][key][2:]))
            log.append((o["Gene"], o["HGVSc"], o["Allele Registry Id"],
                        "no genomic HGVS" + ("; coordinate kept from the previous VCF" if kept else "")))
            continue
        chrom, g38 = g["38"]
        try:
            v = g_to_vcf(chrom, g38, fa38)
        except (ValueError, KeyError) as exc:
            log.append((o["Gene"], o["HGVSc"], o["Allele Registry Id"], f"GRCh38 {g38}: {exc}"))
            continue
        if v is None:
            log.append((o["Gene"], o["HGVSc"], o["Allele Registry Id"], f"GRCh38 {g38}: unsupported"))
            continue
        p38, ref, alt = normalize(chrom, *v, fa38)
        vcf["38"].append((chrom, p38, key, ref, alt))
        if "37" not in g:
            log.append((o["Gene"], o["HGVSc"], o["Allele Registry Id"], "no GRCh37 genomic HGVS"))
            continue
        c37, g37 = g["37"]
        if fa37 is not None:
            try:
                v37 = g_to_vcf(c37, g37, fa37)
            except (ValueError, KeyError) as exc:
                log.append((o["Gene"], o["HGVSc"], o["Allele Registry Id"], f"GRCh37 {g37}: {exc}"))
                continue
            if v37 is None:
                continue
            p37, r37, a37 = normalize(c37, *v37, fa37)
            vcf["37"].append((c37, p37, key, r37, a37))
            continue
        s38, s37 = _start(g38), _start(g37)
        # same event on both assemblies: the HGVS text after the start coordinate(s)
        tail38 = re.sub(r"^g\.\d+(?:_\d+)?", "", g38)
        tail37 = re.sub(r"^g\.\d+(?:_\d+)?", "", g37)
        span38 = re.match(r"g\.(\d+)(?:_(\d+))?", g38)
        span37 = re.match(r"g\.(\d+)(?:_(\d+))?", g37)
        len38 = int(span38.group(2) or span38.group(1)) - int(span38.group(1))
        len37 = int(span37.group(2) or span37.group(1)) - int(span37.group(1))
        if tail38 != tail37 or len38 != len37:
            log.append((o["Gene"], o["HGVSc"], o["Allele Registry Id"],
                        f"GRCh37 {g37} differs from GRCh38 {g38} (needs --fasta37)"))
            continue
        vcf["37"].append((c37, p38 + (s37 - s38), key, ref, alt))

    order = {f"chr{i}": i for i in range(1, 23)} | {"chrX": 23, "chrY": 24}
    for asm, name in (("38", "hg38"), ("37", "hg19")):
        rows = sorted(vcf[asm], key=lambda t: (order.get(t[0], 99), t[1], t[3], t[4]))
        with (out / f"erepo_{name}_{a.tag}.vcf").open("w", encoding="utf-8", newline="") as fh:
            fh.write("##fileformat=VCFv4.2\n")
            fh.write(f"##source=eRepo download ({a.tabbed}); ClinGen Allele Registry genomic HGVS; "
                     f"GRCh{asm}{'' if asm == '38' or fa37 else ' (offset from GRCh38)'}\n")
            fh.write('##INFO=<ID=NAME,Number=1,Type=String,Description="GENE:HGVSc of the eRepo record">\n')
            fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            for chrom, pos, key, ref, alt in rows:
                fh.write(f"{chrom}\t{pos}\t{key}\t{ref}\t{alt}\t.\tPASS\tNAME={key}\n")
        print(f"GRCh{asm}: {len(rows)} VCF records")
    with (out / f"build_log_{a.tag}.tsv").open("w", encoding="utf-8", newline="") as fh:
        fh.write("gene\thgvs_c\tallele_registry_id\treason\n")
        for row in log:
            fh.write("\t".join(row) + "\n")
    print(f"eRepo records (not retracted): {len(orig)} | GENE:HGVSc keys: {len(recs)} | "
          f"log rows: {len(log)}")


if __name__ == "__main__":
    main()
