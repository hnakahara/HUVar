# HUVar

**Hiroshima University Hospital Variant classification tool** (package name:
`acmg-classifier`)


[![License](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](LICENSE)
[![Python](https://img.shields.io/badge/python-%3E=3.11-blue.svg)](pyproject.toml)
[![Status](https://img.shields.io/badge/status-research_use_only-orange.svg)]()

**Fully local ACMG/AMP variant pathogenicity classifier** implementing both the
original 2015 combinatorial rules (Richards et al., *Genet Med* 2015) and the
Bayesian point-based framework (Tavtigian et al., *Genet Med* 2018/2020;
Bergquist et al., 2024).

The tool annotates each variant in an input VCF using only on-disk databases
(no network calls at classification time), evaluates all 28 ACMG criteria, and
writes a TSV containing per-criterion strength, supporting evidence, and the
final classification under both frameworks side-by-side.

> ⚠️ **Research use only.**
> **This software is intended for research use only and not for clinical
> diagnostic purposes.** It is not a medical device and must not be used for
> primary clinical diagnosis without independent expert review.
> See [Disclaimer](#disclaimer).

---

## Table of Contents

- [Quick start](#quick-start)
- [Features](#features)
- [Requirements](#requirements)
- [Installation](#installation)
- [Data setup](#data-setup)
- [Usage](#usage)
  - [classify — bulk VCF classification](#classify--bulk-vcf-classification)
  - [explain — single-variant detail](#explain--single-variant-detail)
  - [validate / status / setup](#validate--status--setup)
  - [Manual evidence supplement](#manual-evidence-supplement)
- [Somatic oncogenicity (experimental)](#somatic-oncogenicity-experimental)
- [Output format](#output-format)
- [Classification model](#classification-model)
- [Commercial use](#commercial-use)
- [Project layout](#project-layout)
- [Configuration via environment variables](#configuration-via-environment-variables)
- [Known limitations](#known-limitations)
- [Citing](#citing)
- [Contributing](#contributing)
- [License](#license)
- [Disclaimer](#disclaimer)

---

## Quick start

**Step 1: Create conda environment and install dependencies**

```bash
conda create -n acmg python=3.12
conda activate acmg
conda install -c bioconda -c conda-forge samtools tabix bcftools htslib ensembl-vep=111
```

**Step 2: Clone and install HUVar**

```bash
git clone https://github.com/hnakahara/HUVar.git
cd HUVar
pip install -e .
```

**Step 3: Download and build annotation databases**

> ⏱️ This step downloads **~1.5 TB** (the gnomAD per-chromosome VCFs dominate)
> and builds local indexes. **Expect 1–2 days to complete** depending on network
> throughput and CPU; run it in `tmux` / `screen` or as a background job.
>
> 💾 The raw gnomAD VCFs are only needed to **build** the local DuckDB — once
> setup finishes you can reclaim most of that space by deleting them. See
> [Reclaiming disk space after setup](#reclaiming-disk-space-after-setup).

```bash
python scripts/setup_data.py --data-dir /path/to/download/directory/data --assembly GRCh38 --workers 12
```

**Step 4: Install the curated gene-rule tables**

Copy the curated tables into `data/shared/` (the criteria evaluators read them
from there). This is two groups: the assembly-independent gene-rule tables in
`resources/shared/`, plus the **assembly-specific** eRepo manual-evidence
supplement from `resources/<assembly>/`:

```bash
mkdir -p /path/to/download/directory/data/shared

# 1) Assembly-independent gene-rule tables (auto-loaded by the evaluators)
cp resources/shared/*.tsv /path/to/download/directory/data/shared/

# 2) Manual-evidence supplement for your assembly (used via --supplement; see below)
#    GRCh38:
cp resources/GRCh38/erepo_manual_criteria_hg38.tsv /path/to/download/directory/data/shared/
#    GRCh37:
# cp resources/GRCh37/erepo_manual_criteria_hg19.tsv /path/to/download/directory/data/shared/
```

The `resources/shared/` tables are read **automatically** from `data/shared/`
on every run:

| File | Used by |
|------|---------|
| `disease_prevalence.tsv` | per-gene VCEP rules for BA1/BS1/BS2, PM2/PM4/PM5, PP2, PVS1 applicability, PS1 splice, BP1/BP3, BP7, REVEL cutoffs |
| `gene_inheritance.tsv` | inheritance-aware PM2 / BS1 thresholds |
| `pm1_hotspots.tsv` | PM1 hotspot residues / regions |
| `pm4_regions.tsv` | per-gene PM4 region/strength rules (Strong residues, allow/deny regions, stop-loss strength, conservation / deletion-content gates, ABCA4 nucleotide-phyloP) |
| `ps1_paralog_map.tsv` | PS1 cross-gene paralogue residue map (SCN1A/2A/3A/8A, KCNQ1↔KCNQ2) |
| `vcep_pvs1_splice_exons.tsv` | optional per-skipped-exon PVS1 splice strengths (absent → flat per-gene splice defaults) |

Read directly from `resources/` (no copy needed): `shared/mane_exons.tsv` (MANE
v1.5 exon structures for the PVS1 NMD rule), `shared/vcep_comparator_rules.tsv`
(genes whose VCEP requires VCEP-classified PS1/PM5 comparators),
`<assembly>/erepo_classifications_*.tsv` (eRepo snapshot used for those
comparators), `<assembly>/pp2_gene_stats.tsv` (gnomAD common missense per gene for
PP2), `shared/vcep_functional_codes.tsv` (VCEP variant-level PS3/BS3 tables),
`shared/vcep_pvs1_splice_sites.tsv` / `shared/enigma_pvs1_splice_sites.tsv`
(per-allele PVS1 splice codes) and `shared/bundled_data_versions.tsv`.

The eRepo file is **not** auto-loaded — it is a ready-made manual-evidence
supplement (ClinGen Evidence Repository curated calls for criteria the tool
cannot derive automatically, e.g. PS4 / PP4). Pass it with `--supplement` at
classify/explain time — see [Manual evidence supplement](#manual-evidence-supplement).
It is assembly-specific, so use the `hg38` file for GRCh38 and the `hg19` file
for GRCh37.

**Step 5: Verify installation**

```bash
acmg-classify status --data-dir /path/to/download/directory/data
```

**Step 6: Classify variants**

```bash
acmg-classify classify input.vcf -o results.tsv --assembly GRCh38 --data-dir /path/to/download/directory/data --workers 12
```

---

## Features

- **Two classifiers in parallel**: ACMG 2015 Table 5 combinatorial rules and
  Tavtigian 2020 Bayesian point system reported side-by-side, so reviewers can
  spot disagreements at a glance.
- **All 28 ACMG criteria** supported, with ClinGen SVI strength adjustments and
  the Bergquist-2024 3-point extension. Criteria fall into three groups:
  - **Automated** from local data: PVS1, PS1, PM1, PM2, PM4, PM5, PP2, PP3,
    BA1, BS1, BS2, BP1, BP3, BP4, BP7, plus PS3 at **Supporting** from ClinVar
    submission text (counted by distinct cited PMIDs), and — opt-in with
    `--with-tp53-functional` — PS3/BS3 for **TP53** missense variants from the VCEP
    functional flowchart on systematic assay data (NCI TP53 Database; non-commercial).
  - **Curated evidence only**: PS4 and PP1 are applied only from curated sources —
    the [manual supplement](#manual-evidence-supplement) (your own curation or the
    bundled ClinGen eRepo supplement) or the criterion as applied by a ClinGen expert
    panel (ClinVar ≥3★) to the same variant. PS3 above Supporting comes from the
    manual supplement or calibrated functional assays; the expert panel's own PS3 for
    the variant is **not** imported.
    Expert-panel criteria (PS4/PP1/BS2) are imported **only when curated
    evidence is in use** (`classify --supplement`, or `explain --evidence` /
    `--supplement`); without it the classification is purely automated.
    ClinVar case/segregation counts are shown for information but never scored.
  - **Manual only**: PS2, PM3, PM6, PP4, BS3 (except TP53), BS4, BP2, BP5. PP5/BP6 are disabled
    per ClinGen SVI.

  Every curated call carries its source in the evidence text
  (`[curated supplement]`, `[ClinVar expert panel]`, `[ClinVar text mining]`).
  See [Per-criterion decision basis](#per-criterion-decision-basis).
- **PVS1 decision tree** (Abou Tayoun et al. 2018) applied for LoF variants,
  gated on LoF being an established disease mechanism (VCEP, ClinGen
  haploinsufficiency score 3, or null variants ≥20% of ≥5 ClinVar P/LP variants). NMD is predicted
  from the premature-stop position against the MANE exon structure (50-nt rule).
- **Gene-disease validity check**: P/LP calls in genes whose ClinGen
  gene-disease validity curations are all Limited or weaker are capped at VUS
  (`GENE_VALIDITY_LIMITED` warning); genes without a ClinGen curation are flagged
  (`GENE_VALIDITY_NOT_CURATED`). Genes with an implemented VCEP specification are
  not capped (the VCEP's disease relationship is established; their ClinGen
  curations may concern other diseases, e.g. PIK3CA, POLG) and get a
  `GENE_VALIDITY_NOTE` instead.
- **Input variant types**: SNVs, MNVs and indels written with explicit bases.
  Symbolic CNV/SV alleles (`<DEL>`, `<DUP>`, `<CNV>`…), breakends and `*` are not
  classified and are listed with the reason in `<output>.not_annotated.tsv`;
  indels > 50 bp are classified but flagged (`LARGE_INDEL`).
- **Data provenance**: every run writes `<output>.provenance.json` with the
  release dates / versions of ClinVar, VEP, gnomAD, ClinGen and the bundled
  tables, plus the run options; `acmg-classify status` prints the same.
- **Inheritance-aware PM2** (BS1 also) thresholds switch between dominant
  and recessive frequencies using a per-gene inheritance table.
- **Per-gene ClinGen VCEP rules** mined from the cspec specifications
  (`resources/shared/disease_prevalence.tsv`, `pm1_hotspots.tsv`): disease-
  specific BA1/BS1 cutoffs, PVS1 applicability (gain-of-function genes decline
  it) and the APC-specific PVS1 tree, PP2 applicability, PM5 Grantham-distance
  gating, PM1 hotspot regions, BS2 from gnomAD only where the VCEP applies BS2
  with population data (VCEP counts, genotypes and strength tiers; otherwise
  curated evidence or a ≥3★ ClinVar expert-panel assertion), VCEP-classified PS1/PM5 comparators
  where the VCEP requires them, the PS1 splice extension
  (canonical vs non-canonical), BP1/BP3 applicability, per-gene BP7 phyloP /
  intronic-range policy, and PM2 subpopulation / homozygote-count rules. Only
  specifications with ClinGen status **Released** are used.
  X-linked "in males" genes are compared against the gnomAD male (XY) allele
  frequency; a homozygote/hemizygote-count BA1 rule (`ba1_hom_count`, e.g.
  SLC6A8/OTC ≥10) fires independently of frequency. See `resources/clingen/README.md`.
- **gnomAD frequencies** use the v4.1 **joint** (combined exome+genome) release
  on GRCh38; on GRCh37 (no joint release) the exome and genome callsets are both
  loaded and merged per-field. BA1/BS1/PM2 compare against the GrpMax filtering
  allele frequency (FAF95) by default; genes whose VCEP defines the cutoff on the
  point grpmax/popmax allele frequency instead use that (`af_basis=popmax`,
  globally revertible via `ACMG_POPMAX_AF_BASIS=false`); CDH1 and F8 / F9 ("99.99% CI")
  use the filtering AF at 99.99% confidence computed from the GrpMax AC/AN (`af_basis=faf9999`). PM2 can additionally
  require a minimum gnomAD read depth (`pm2_min_depth`, ENIGMA BRCA1/2 ≥25) and
  judge absence on the non-cancer subset (`pm2_subset=non_cancer`). On GRCh38 the
  v4.1 release dropped the non-cancer subset, so it is backfilled from a small
  v3.1.2 genomes companion DB built **only for the BRCA1/2 contigs (chr13/chr17)**
  by default — the only genes that use it; GRCh37's v2.1.1 build carries the
  subset inline. The read-depth gate comes from the optional gnomAD coverage
  build (see [Data setup](#data-setup)).
- **In silico prediction**: **ESM1b** (default; Brandes 2023, MIT-licensed,
  commercial-use ready), **AlphaMissense** (predictions CC BY 4.0), **REVEL**
  (Ioannidis 2016; free for non-commercial use, commercial use needs a separate
  licence), or **FuncVEP-CTI** (Kayaalp 2026; PolyForm Strict, non-commercial)
  for missense. Splice prediction defaults to **OpenSpliceAI** (Chao
  2025, GPL-3.0; runtime inference via the `openspliceai` CLI); **SpliceAI**
  (Illumina-licensed) is an opt-in alternative. The splice predictor overrides
  the missense call — including on missense variants — when its score crosses
  the high-impact threshold (≥ 0.20). The missense predictors use Bergquist 2024
  Table 2 strengths; for REVEL a VCEP-specified gene cutoff (mined from cspec
  into `disease_prevalence.tsv`) overrides the genome-wide default when present.
  > _**Opt-in auxiliary predictors (BayesDel, CADD).** A few VCEPs define PP3/BP4
  > on BayesDel (ENIGMA BRCA1/2, TP53) or on an agreement of REVEL with CADD /
  > AlphaMissense (CTLA4, PIK3CD, PIK3R1, BMPR2, ABCA4). Both are academic /
  > non-commercial-licensed, so they are **licence-gated**: consulted only when
  > `--insilico-tool` is `revel` or `alphamissense` **and** the data is staged
  > (`--with-bayesdel` / `--with-cadd`); they are **never read under the
  > commercial-safe `esm1b` default**. When active, the per-gene VCEP rule is
  > authoritative (e.g. CTLA4 cannot meet PP3 on REVEL alone — REVEL∧CADD must
  > agree). TP53 uses the VCEP's published per-missense code table
  > (`resources/shared/tp53_pp3_bp4_codes.tsv`, which bakes in the Align-GVGD
  > class this tool does not compute); the assigned code plus its Align-GVGD and
  > BayesDel values are carried into the PP3/BP4 evidence._
  > _OpenSpliceAI reuses SpliceAI's 0–1 delta scale; lacking an OddsPath
  > calibration of its own, its PP3 is awarded at the conservative Supporting
  > tier (vs SpliceAI's Moderate). SQUIRLS and MMSplice are retained in the
  > code but disabled (SQUIRLS' precomputed DB is no longer downloadable;
  > MMSplice has a dependency conflict)._
- **Fully offline** at classification time (OpenSpliceAI runs locally too).
  Local databases include: Ensembl reference genome, VEP cache, gnomAD
  (DuckDB), ClinVar (VCF + derived SQLite for PS1/PM5), ESM1b / AlphaMissense,
  RepeatMasker, optional SpliceAI (opt-in, Illumina-licensed), and optional
  CADD / BayesDel (opt-in auxiliary PP3/BP4 predictors).
- **Manual evidence supplement**: per-variant TSV that can **override any
  criterion** (functional studies, family segregation, expert strength
  adjustments, etc.). Two combination modes (`--supplement-mode`): `merge`
  (default — curator entries override/add on top of the tool's calls) or
  `manual-only` (listed variants are classified purely from the supplement;
  variants not listed fall back to the tool's automated calls).
- **GRCh37 and GRCh38** both supported with separate database trees.
- **Batched annotation for scale**: database lookups reuse persistent per-batch
  connections/handles rather than opening one per variant — a single gnomAD
  DuckDB JOIN is computed up front, thread-local tabix (ClinVar / AlphaMissense /
  REVEL / RepeatMasker / opt-in BayesDel / CADD) and ESM1b SQLite handles are
  reused across the batch, and reference-DB file-existence checks are memoized.
  This is a large speedup on ~10⁵-variant VCFs and on network-mounted databases,
  with byte-identical output.
- **Deterministic / reproducible**: no remote API calls, no randomness in the
  scoring logic; output is byte-stable for a fixed (code, data) pair.

---

## Requirements

### System

| Component | Version | Notes |
|-----------|---------|-------|
| Linux / WSL2 | — | Tested on Rocky Linux 9.6; Windows native is **not** supported (uses bash & POSIX tools) |
| Python | ≥ 3.11 | 3.12 recommended |
| Disk | ~ 500 GB after setup; ~ 3 TB free during setup | The raw gnomAD VCFs (~ 1.0 TB for the v4.1 joint release on GRCh38) and intermediate files dominate during setup; they are deletable after the 85 GB DuckDB build — see [Reclaiming disk space](#reclaiming-disk-space-after-setup). The gnomAD build takes ~ 2–4 days, mostly download time |
| RAM | ≥ 8 GB (16 GB recommended) | See [Measured resource usage](#measured-resource-usage) |
| CPU | ≥ 2 cores (4–8 recommended) | `--workers` defaults to 4. The measurements below predate the parallel criteria evaluation and concurrent VEP chunks (see [Large batches](#large-batches)); large batches now scale further with more cores |

### Measured resource usage

Classification of the 11,545 ClinGen eRepo variants (GRCh38; `--insilico-tool revel --splice-tool spliceai --with-bayesdel --with-cadd --with-tp53-functional` with the eRepo supplement) on a Linux server, measured with GNU `time`. Memory limits were imposed with `systemd-run --scope -p MemoryMax=…`.

| `--workers` | Wall time (no limit / 16 GB / 8 GB) | CPU used (no limit) |
|---|---|---|
| 1 | 12:38 / 12:31 / 12:49 | 1.2 cores |
| 2 | 8:05 / 8:04 / 8:23 | 1.9 cores |
| 4 | 5:51 / 5:52 / 6:01 | 2.7 cores |
| 8 | 4:41 / 4:39 / 4:53 | 3.4 cores |
| 16 | 4:17 / 4:13 / 4:35 | 3.9 cores |

| Memory limit | Peak resident memory (max RSS) | Major page faults | Effect on run time |
|---|---|---|---|
| None | 40.5 GB | 0 | — |
| 16 GB | 15.5 GB | 0 | none |
| 8 GB | 8.0 GB | 14,000–45,000 | ≤ 7% slower |

Peak RSS was nearly identical for 1–16 workers. Most of it consists of file-backed pages of the memory-mapped local databases, which the kernel caches when memory is available and evicts under a limit; the RSS therefore grows to the available memory rather than reflecting a hard requirement. With 16 GB no data had to be re-read from disk, and with 8 GB re-reading slowed the run only slightly. About 35 s of each run is classification; the rest is Ensembl VEP annotation.

### Large batches

For tens of thousands of variants (e.g. a saturation VCF) the run is split as follows; all
settings are environment variables (`ACMG_…`) and none of them changes a classification.

| Stage | How it is parallelised | Setting |
|---|---|---|
| VEP | Chunks of `vep_batch_size` variants (default 5000); with several chunks, up to `workers // 8` VEP processes at once, each `--fork workers // processes` | `ACMG_VEP_BATCH_SIZE`, `ACMG_VEP_PROCESSES` |
| OpenSpliceAI / gnomAD batch fetch | Run on a helper thread while VEP runs | `ACMG_OVERLAP_PRECOMPUTE=false` to run them after VEP |
| Per-variant lookups | `--workers` threads | — |
| Criteria evaluation | `--workers` processes (Linux); the first record of each gene is evaluated first so the tables are loaded once and shared copy-on-write | `--classify-workers N` / `ACMG_CLASSIFY_WORKERS` (`1` = one process) |

Each evaluation worker starts with the parent's memory shared, but the pages it touches are
copied, so the resident memory grows with the number of workers; lower
`--classify-workers` if the machine runs short. `--limit 2000 --profile prof.out` prints the
evaluation time per criterion evaluator (that run evaluates in one process).

### External binaries (must be in `PATH`)

Install via `conda` / `mamba` (recommended):

```bash
conda create -n acmg -c bioconda -c conda-forge \
    python=3.12 \
    samtools tabix bcftools htslib \
    ensembl-vep=111
conda activate acmg
```

Required:

- **samtools** (>= 1.17) — FASTA indexing
- **tabix / bgzip** (htslib) — VCF indexing
- **bcftools** (>= 1.17) — VCF normalisation
- **vep** (Ensembl Variant Effect Predictor 111) — transcript annotation

Optional:

- **wget** or **curl** — data download (one of them is required)

### Python dependencies

Declared in `pyproject.toml`:

```
click pydantic pydantic-settings structlog rich tenacity
cyvcf2 pysam duckdb
```

`pip install -e .` installs everything in one step.

---

## Installation

```bash
# 1. Clone
git clone https://github.com/hnakahara/HUVar.git
cd HUVar

# 2. Create & activate environment (conda example)
conda create -n acmg -c bioconda -c conda-forge \
    python=3.12 samtools tabix bcftools htslib ensembl-vep=111
conda activate acmg

# 3. Install the package (editable install for development).
# This pulls in OpenSpliceAI (the default splice predictor, GPL-3.0) and its
# bundled grch37/grch38 gene annotations as a regular dependency.
pip install -e .
```

---

## Data setup

A one-shot setup script downloads and builds everything required. The gnomAD
per-chromosome VCFs are fetched from the **Google Cloud and AWS mirrors in
parallel** (one concurrent download from each, byte-identical), and interrupted
downloads **resume** on re-run (size-verified against the remote, so a partial
file left by Ctrl+C is completed rather than skipped):

```bash
# Default: GRCh38 only, downloads everything (~ 1.5 TB, takes hours–days)
python scripts/setup_data.py --data-dir /path/to/download/directory/data --assembly GRCh38 --workers 12

# Both assemblies
python scripts/setup_data.py --data-dir /path/to/download/directory/data --assembly GRCh38 --workers 12
python scripts/setup_data.py --data-dir /path/to/download/directory/data --assembly GRCh37 --workers 12

# If you already have a reference genome / gnomAD VCFs locally, point to them
python scripts/setup_data.py --data-dir /path/to/download/directory/data \
    --genome-fasta /db/reference/GRCh38/hg38.fa \
    --gnomad-vcf-dir /db/gnomad/v4.1/joint/vcf \
    --workers 12

# Skip the gigantic gnomAD download (~1.5 TB)
python scripts/setup_data.py --data-dir /path/to/download/directory/data --skip-gnomad --workers 12

# Pick specific chromosomes for gnomAD (testing/partial setup)
python scripts/setup_data.py --data-dir /path/to/download/directory/data \
    --gnomad-chromosomes chr1 chr2 chrX

# The GRCh38 non-cancer companion (PM2 BRCA1/2) builds ONLY chr13+chr17 by
# default. Rebuild it genome-wide if a future VCEP adds a non-cancer gene:
python scripts/setup_data.py --data-dir /path/to/download/directory/data \
    --gnomad-noncancer-full --only gnomad-noncancer --workers 12

# Refresh ClinVar to the latest weekly release (re-download VCF + XML, rebuild SQLite)
python scripts/setup_data.py --data-dir /path/to/download/directory/data \
    --force-clinvar --only clinvar-vcf clinvar-sqlite --workers 12

# Refresh the ClinGen Dosage Sensitivity / Gene-Disease Validity tables
python scripts/setup_data.py --data-dir /path/to/download/directory/data \
    --only clingen --force-clingen

# Opt-in auxiliary predictors — CADD (downloads the ~80 GB GRCh38 SNV file and
# normalises it) and BayesDel (staged from a manually-downloaded raw file):
python scripts/setup_data.py --data-dir /path/to/download/directory/data --only cadd --with-cadd
python scripts/setup_data.py --data-dir /path/to/download/directory/data --only bayesdel \
    --with-bayesdel --bayesdel-raw /path/to/BayesDel_noAF.tsv
```

### `setup_data.py` options

| Flag | Description |
|------|-------------|
| `--data-dir PATH` | Root data directory (default `./data`) |
| `--assembly {GRCh38,GRCh37}` | Genome assembly |
| `--genome-fasta PATH` | Use an existing FASTA instead of downloading |
| `--gnomad-vcf-dir PATH` | Use existing gnomAD `*.vcf.bgz` files |
| `--gnomad-chromosomes CHR ...` | Subset of chromosomes (default all 24) |
| `--workers N` | Build parallelism for the ClinVar (XML parse, max 24) and gnomAD (DuckDB) steps (default = CPU - 1) |
| `--force-clinvar` | Force a fresh ClinVar download/rebuild even when local files exist (ClinVar is a rolling weekly release at a fixed URL). Re-acquires the VCF, the source RCV XML, and the PS1/PM5 SQLite. Combine with `--only clinvar-vcf clinvar-sqlite` to refresh ClinVar alone. |
| `--force-clingen` | Re-download the ClinGen Dosage Sensitivity (`ClinGen_gene_curation_list_GRCh38.tsv`) and Gene-Disease Validity (`clingen_gene_disease_validity.csv`) tables into `data/shared/`. Downloaded once by default. Combine with `--only clingen`. |
| `--mavedb-dump PATH` / `--force-mavedb` | `--only mavedb`: build `data/shared/mavedb_functional.tsv.gz` from a local MaveDB dump, or re-download the dump (~1.9 GB) and rebuild. Without a data copy the packaged table is used. |
| `--force-mane-summary` | Re-download the MANE v1.5 summary (`MANE.GRCh38.v1.5.summary.txt.gz`, MANE Select + MANE Plus Clinical) into `data/shared/`. Downloaded once by default. Combine with `--only mane-summary`. |
| `--only STEP ...` | Run only the named steps (e.g. `clingen`, `clinvar-vcf clinvar-sqlite`). Always pass `--data-dir` as well. |
| `--skip-gnomad` | Skip gnomAD download (~ 1.5 TB) |
| `--skip-gnomad-coverage` | Skip the gnomAD exomes coverage summary download + DuckDB build (per-locus mean read depth; used by the PM2 read-depth gate for ENIGMA BRCA1/2). Downloaded by default. |
| `--skip-gnomad-noncancer` | Skip the gnomAD v3.1.2 non-cancer companion DB (GRCh38). PM2 for ENIGMA BRCA1/2 then falls back to the overall AF. |
| `--gnomad-noncancer-chromosomes CHR ...` | Contigs to build the non-cancer companion DB from. **Default: only the BRCA1/2 contigs (`chr13 chr17`)** — the sole genes whose VCEP judges PM2 absence on the non-cancer subset, so the full v3.1.2 genomes download is avoided. GRCh37 ignores this (its v2.1.1 build carries the subset inline). |
| `--gnomad-noncancer-full` | Build the non-cancer companion DB genome-wide (all 24 contigs) instead of just `chr13`/`chr17`. Use when a future VCEP adds a non-cancer-subset gene outside the BRCA loci. |
| `--skip-genome` | Skip reference FASTA download (~ 880 MB) |
| `--skip-vep-cache` | Skip VEP cache download (~ 14 GB) |
| `--skip-esm1b` | Skip ESM1b LLR archive download / SQLite build (~ 1.34 GB) |
| `--skip-openspliceai` | Skip the OSAI_MANE model download (all 4 flanking sizes). Default tool, so skip only when supplying models another way. The `openspliceai` CLI itself ships as a package dependency. |
| `--with-revel` | Download REVEL (~ 600 MB zip) and build the per-assembly TSV for `--insilico-tool revel` (opt-in; ESM1b is the default tool) |
| `--with-funcvep` | Stage the FuncVEP precomputed scores (Zenodo 18432730) and build the per-assembly FuncVEP-CTI TSV for `--insilico-tool funcvep`. Opt-in: PolyForm Strict 1.0.0, non-commercial use only, not redistributable |
| `--funcvep-raw PATH` | Use a local FuncVEP source instead of downloading. Three layouts are auto-detected: the Zenodo zip / its TSV, a VCF with `CTI=`/`GENE=` in INFO (the layout VEP `--custom` reads — e.g. a GRCh38 build or its liftover to GRCh37), or an already-normalised 6-column TSV (`chrom pos ref alt CTI gene`) |
| `--with-cadd` | Build the per-assembly CADD TSV (opt-in auxiliary PP3/BP4 predictor for CTLA4/PIK3CD/PIK3R1/BMPR2/ABCA4). Downloads the CADD whole-genome SNV file (**GRCh38 v1.7 ~80 GB**) and normalises it. Consulted only under `--insilico-tool revel/alphamissense`. |
| `--cadd-raw PATH` | Use an already-downloaded CADD `whole_genome_SNVs.tsv.gz` (`Chrom Pos Ref Alt RawScore PHRED`) instead of downloading. |
| `--with-bayesdel` | Build the per-assembly BayesDel TSV (opt-in auxiliary PP3/BP4 predictor for ENIGMA BRCA1/2). Requires `--bayesdel-raw`. Consulted only under `--insilico-tool revel/alphamissense`. _(TP53 uses the shipped VCEP code table and only needs this flag toggled on at classification time — see below.)_ |
| `--bayesdel-raw PATH` | Path to a raw BayesDel score file (download the **no-AF** scores from <https://fenglab.chpc.utah.edu/BayesDel/BayesDel.html>). Layout: `chrom pos ref alt … score(last column)`. |

> **TP53 PP3/BP4** uses the ClinGen TP53 VCEP's published per-missense code table
> (`resources/shared/tp53_pp3_bp4_codes.tsv`, shipped with the repo and copied to
> `data/shared/` like the other curated tables — no download needed). It encodes
> the Align-GVGD class this tool does not compute. It is gated with the BayesDel
> family, so enable it at classification time with `--with-bayesdel` under
> `--insilico-tool revel/alphamissense`. Rebuild the table from a newer VCEP
> spreadsheet with `python scripts/build_tp53_codes.py --xlsx <file>`.

After setup, the expected layout is:

```
data/
├── shared/                          # curated gene-rule tables (copied from resources/)
│   ├── gene_inheritance.tsv         #   gene → AD/AR/XL
│   ├── disease_prevalence.tsv       #   per-gene VCEP rules (BA1/BS1, PP2, PM5, BS2, PS1, BP1/BP3, …)
│   ├── pm1_hotspots.tsv             #   per-gene PM1 hotspot residues/regions
│   ├── pm4_regions.tsv              #   per-gene PM4 region/strength rules
│   ├── ps1_paralog_map.tsv          #   PS1 cross-gene paralogue residue map
│   ├── vcep_pvs1_splice_exons.tsv   #   per-skipped-exon PVS1 splice strengths
│   ├── tp53_pp3_bp4_codes.tsv       #   ClinGen TP53 VCEP per-missense PP3/BP4 codes (aGVGD+BayesDel)
│   ├── ClinGen_gene_curation_list_GRCh38.tsv  # ClinGen Dosage Sensitivity (PVS1 LoF mechanism)
│   ├── clingen_gene_disease_validity.csv      # ClinGen Gene-Disease Validity (VUS cap)
│   └── MANE.GRCh38.v1.5.summary.txt.gz        # MANE summary (Select + Plus Clinical; read by HUVar_app's TransVar service)
├── data_manifest.json               # source / release recorded by setup_data.py
├── vep_cache/                       # VEP indexed cache, both assemblies
├── esm1b/                           # (optional) protein-coordinate, shared across assemblies
│   └── esm1b_llr.sqlite             #   built from Brandes 2023 archive
└── GRCh38/                          # (mirror at GRCh37/)
    ├── genome/GRCh38.p14.fa(+.fai)
    ├── clinvar/clinvar_GRCh38.vcf.gz(+.tbi)
    ├── clinvar/clinvar_ps1_pm5_GRCh38.sqlite
    ├── gnomad/gnomad_v4.1_joint.duckdb   # GRCh37: gnomad_v2.1.1_exome_genome.duckdb
    ├── gnomad/vcf/                       # raw downloaded VCFs (~1.5 TB) — DELETABLE after build
    ├── gnomad/gnomad_v4.1_constraint.tsv
    ├── gnomad/gnomad_v4.0_exomes_coverage.duckdb   # per-locus mean DP (PM2 read-depth gate); GRCh37: v2.1
    ├── gnomad/gnomad_v3.1.2_non_cancer.duckdb      # GRCh38 only: PM2 BRCA1/2 non-cancer AF overlay (chr13/chr17 by default)
    ├── alphamissense/AlphaMissense_hg38.tsv.gz
    ├── (optional) revel/revel_grch38.tsv.gz(+.tbi)       # built with --with-revel
    ├── (optional) cadd/cadd_grch38.tsv.gz(+.tbi)         # built with --with-cadd (~80 GB source)
    ├── (optional) bayesdel/bayesdel_grch38.tsv.gz(+.tbi) # built with --with-bayesdel (--bayesdel-raw)
    ├── repeats/repeatmasker_dfam_hg38.bed.gz
    ├── (default splice) openspliceai/{80,400,2000,10000}nt/   # OSAI_MANE 5-model ensembles
    └── (optional)        spliceai/spliceai_scores.raw.{snv,indel}.hg38.vcf.gz
```

> **OpenSpliceAI is set up automatically.** The `openspliceai` CLI is a package
> dependency (installed by `pip install -e .`), and it bundles the grch37/grch38
> gene annotations the `-A` flag resolves — so no annotation file is downloaded.
> `setup_data.py` then downloads the OSAI_MANE 5-model ensemble for **all four
> flanking sizes** (80 / 400 / 2000 / 10000 nt) from the JHU CCB FTP into
> `data/<asm>/openspliceai/<flanking-size>nt/`. The classifier uses the
> `--openspliceai-flanking-size` model (default `2000`); the OpenSpliceAI authors
> recommend `10000` for best accuracy. Opt out of the model download with
> `--skip-openspliceai` (e.g. when supplying models via `--openspliceai-model-dir`).

### Reclaiming disk space after setup

Most of the ~1.5 TB is the **raw gnomAD VCFs**, which are only consumed while
building the local DuckDB. Once `setup_data.py` reports the gnomAD DuckDB as
built (`gnomad/gnomad_v4.1_joint.duckdb` exists), the raw VCFs are no longer read
at runtime and can be deleted:

```bash
# Safe to remove once the DuckDB build is complete — frees ~1.5 TB
rm -rf /path/to/download/directory/data/GRCh38/gnomad/vcf
# (and likewise data/GRCh37/gnomad/vcf if you built GRCh37)
```

If you later need to rebuild or add chromosomes, re-run `setup_data.py` (it will
re-download only what is missing; the existing DuckDB is reused as-is).

**ClinVar VCF** (`clinvar/clinvar_<assembly>.vcf.gz`) is *optional* at runtime:
PS1/PM5 read the separate `clinvar_ps1_pm5_<assembly>.sqlite`, and the VCF is
used only to add the public ClinVar classification to the output for human
review. You may delete it if you don't need that annotation column — classification
results are unaffected:

```bash
# Optional: removes the ClinVar classification column from output, not the calls
rm -f /path/to/download/directory/data/GRCh38/clinvar/clinvar_GRCh38.vcf.gz*
```

Keep everything else (DuckDB, ClinVar SQLite, VEP cache, ESM1b, OpenSpliceAI
models, constraint/AlphaMissense tables) — those are read on every run.
> If the model directory is absent, splice scoring is skipped.

> **Keeping ClinVar current.** ClinVar is published as a rolling weekly release at
> a fixed URL, so a normal re-run *skips* an existing ClinVar VCF/SQLite and they
> grow stale. Use `--force-clinvar` to re-download the VCF + source RCV XML and
> rebuild the PS1/PM5 SQLite from the latest release; pair it with
> `--only clinvar-vcf clinvar-sqlite` to refresh ClinVar without touching the
> large gnomAD/VEP/ESM1b data.

Validate the install at any time:

```bash
acmg-classify validate --data-dir /path/to/download/directory/data --assembly GRCh38
acmg-classify status   --data-dir /path/to/download/directory/data
```

---

## Usage

### `classify` — bulk VCF classification

```bash
acmg-classify classify input.vcf -o results.tsv --assembly GRCh38
```

Full option list:

| Option | Type | Default | Description |
|--------|------|---------|-------------|
| `VCF` (positional) | path | — | Input VCF (`.vcf`, `.vcf.gz`); must exist |
| `-o, --output PATH` | path | stdout | Output TSV path |
| `--data-dir PATH` | path | `./data` | Data root |
| `--assembly {GRCh37,GRCh38}` | str | auto-detect from VCF header → fallback `GRCh38` | Force a specific assembly |
| `--insilico-tool {esm1b,alphamissense,revel,funcvep}` | str | `esm1b` | Missense predictor used for PP3/BP4 (`revel` needs `setup_data.py --with-revel`; `funcvep` needs `--with-funcvep` and is non-commercial) |
| `--funcvep-path PATH` | path | — | FuncVEP-CTI score file (tabix-indexed `.tsv.gz`, or `.vcf.gz` with `CTI=`/`GENE=` in INFO) when it is not under `<data-dir>/<assembly>/funcvep/`. Applies to the run's `--assembly` only; same as `ACMG_FUNCVEP_GRCH38` / `ACMG_FUNCVEP_GRCH37`. Read only under `--insilico-tool funcvep` |
| `--with-bayesdel` | flag | off | **Required at classification time** to consult BayesDel for the VCEPs that define PP3/BP4 on it (ENIGMA BRCA1/2, TP53). Without it these genes fall through to the single-tool path and BayesDel is **never queried**. Applied only under `--insilico-tool revel/alphamissense`; the data must also be staged with `setup_data.py --with-bayesdel`. |
| `--with-cadd` | flag | off | **Required at classification time** to consult CADD for the VCEPs that define PP3/BP4 on it (CTLA4/PIK3CD/PIK3R1/BMPR2/ABCA4). Without it CADD is **never queried**. Applied only under `--insilico-tool revel/alphamissense`; the data must also be staged with `setup_data.py --with-cadd`. |
| `--splice-tool {openspliceai,spliceai}` | str | `openspliceai` | Splice predictor used for PP3/BP4/PVS1. `openspliceai` (default, GPL-3.0) runs OSAI_MANE at inference time; `spliceai` (Illumina-licensed) uses precomputed VCFs. The splice call takes precedence over the missense call — including on missense variants — when its score ≥ 0.20. |
| `--openspliceai-model-dir PATH` | path | `<data-dir>/<asm>/openspliceai/<flank>nt/` | OSAI_MANE model directory |
| `--openspliceai-flanking-size N` | int | `2000` | Model context length (must match the downloaded model: 80/400/2000/10000) |
| `--spliceai-dir PATH` | path | `<data-dir>/<asm>/spliceai/` | Override SpliceAI VCF directory (only when `--splice-tool spliceai`) |
| `--supplement PATH` | path | — | Manual evidence TSV (see below) |
| `--supplement-mode {merge,manual-only}` | str | `merge` | How `--supplement` combines with the tool's calls (see [Manual evidence supplement](#manual-evidence-supplement)) |
| `--with-mavedb-research` | flag | off | Also use MaveDB calibrations flagged research-use-only (ExCALIBR) for PS3/BS3: clinical calibrations still win, RUO ones are used only for score sets without one (conservatively); for BRCA1/2 only variants absent from ENIGMA Table 9 are evaluated. Every RUO-based call is labelled "research use only". Env: `ACMG_MAVEDB_RESEARCH_USE=true`. See [Functional assays](#functional-assays-ps3bs3). |
| `--with-tp53-functional` | flag | off | TP53 PS3/BS3 from the VCEP functional flowchart on the bundled NCI TP53 Database assay classes (`resources/shared/tp53_functional.tsv`). Off by default because the database terms prohibit any use that results in direct or indirect monetization; turn it on for non-commercial use. Env: `ACMG_USE_TP53_FUNCTIONAL=true`. Recorded in the provenance sidecar. |
| `--cspec GENE=CSPEC_ID` | repeatable | — | Evaluate a gene with several released ClinGen specifications for clinically distinct diseases under the chosen one (as in HUVar_app): RYR1 `malignant_hyperthermia` / `congenital_myopathy_ad` / `congenital_myopathy_ar`; ACTA1 `congenital_myopathy_ad` / `congenital_myopathy_ar`; VWF `vwd_ad` / `vwd_ar` (`resources/shared/disease_prevalence_multispec.tsv`). Without it, the conservative merged specification is used. Also for `explain`. Shown in the warnings column (`CSPEC:`) and recorded in the provenance. |
| `--transcript ACCESSION` | str | — | `explain` only. Evaluate the criteria on this transcript instead of MANE Select, e.g. the gene's MANE Plus Clinical (`--transcript NM_033360.4`). VCEP position rules and ClinVar codon comparisons keep MANE Select numbering (see *Output format*); the report shows the numbering used and a `TRANSCRIPT:` warning. |
| `--exclude-self-expert-panel` | flag | off | Benchmark mode: do not import PS4/PP1/BS2 from the ClinVar expert-panel (≥3★) record of the variant itself, so an evaluation against the eRepo does not read the reference curation. Expert-panel criteria are in any case imported only when `--supplement` is given; this flag also turns them off in that case. Recorded in the provenance sidecar (with `curated_evidence`). |
| `--workers N` | int | `4` | Parallelism: VEP `--fork` total, annotation lookup threads and, by default, criteria-evaluation processes (see [Large batches](#large-batches)) |
| `--classify-workers N` | int | `--workers` | Criteria-evaluation worker processes (Linux); `1` = single process. Env: `ACMG_CLASSIFY_WORKERS` |
| `--limit N` / `--profile PATH` | int / path | — | Classify only the first N variants / write cProfile stats and print the top functions and the time per criterion evaluator |

> ⚠️ **BayesDel / CADD are opt-in at classification time too.** `--with-bayesdel`
> and `--with-cadd` must be passed to **`classify`** (and `explain`), not only to
> `setup_data.py`. Staging the data alone does **not** enable them — without the
> flag the BayesDel/CADD-based VCEP rules (BRCA1/2 & TP53; CTLA4/PIK3CD/PIK3R1/
> BMPR2/ABCA4) are skipped and those genes fall through to the single-tool PP3/BP4
> path. Both flags are licence-gated to `--insilico-tool revel/alphamissense` and
> ignored under `esm1b`.

Example for a BRCA1/2 + TP53 panel using REVEL with the auxiliary predictors:

```bash
acmg-classify classify panel.vcf.gz \
    -o panel_results.tsv \
    --assembly GRCh38 --data-dir /path/to/download/directory/data \
    --insilico-tool revel --with-bayesdel --with-cadd \
    --splice-tool openspliceai --openspliceai-flanking-size 2000 \
    --workers 12
```

Example for a panel sequencing run with manual segregation evidence:

```bash
acmg-classify classify panel.vcf.gz \
    -o panel_results.tsv \
    --assembly GRCh38 \
    --insilico-tool esm1b \
    --splice-tool openspliceai --openspliceai-flanking-size 2000 \
    --supplement manual_evidence.tsv --supplement-mode merge \
    --workers 12
```

### `explain` — single-variant detail

Print a human-readable breakdown of one variant without writing to disk:

```bash
acmg-classify explain chr17 7674221 G A --assembly GRCh38 --data-dir /path/to/download/directory/data
```

Useful for debugging a specific classification or for ad-hoc review.

**Adding manual evidence.** `explain` accepts curator evidence the same way
`classify` does — inline via `--evidence` (repeatable, most convenient for a
single variant) and/or from a `--supplement` TSV — combined with the automated
calls per `--supplement-mode` (`merge` default, or `manual-only`):

```bash
# Inline: add a functional-study PS3 and a hotspot PM1
acmg-classify explain chr17 7674221 G A \
  --evidence PS3:strong \
  --evidence PM1:moderate:"PMID 12345 hotspot"

# From a supplement TSV (only rows matching this variant are applied)
acmg-classify explain chr17 7674221 G A --supplement manual_evidence.tsv
```

- `--evidence` format is `CRITERION:STRENGTH[:NOTE]`. Criterion (`PVS1`, `PS3`,
  `PM1`, `BA1`, …) and strength are **case-insensitive**; strength accepts the
  canonical values (`VeryStrong`, `Strong`, `ThreePoint`, `Moderate`,
  `Supporting`) or friendly aliases (`very_strong`, `strong`, `three_point`,
  `moderate`, `supporting`, plus `stand_alone` for BA1). The optional third
  field is a free-text note (it may itself contain `:`).
- See [Manual evidence supplement](#manual-evidence-supplement) for the TSV
  format and how `merge` / `manual-only` behave.

### `validate` / `status` / `setup`

```bash
# Check that all required data files exist
acmg-classify validate --data-dir /path/to/download/directory/data --assembly GRCh38
acmg-classify validate --data-dir /path/to/download/directory/data --assembly both

# Show local files and the recorded data versions (ClinVar release, VEP, gnomAD,
# ClinGen downloads, bundled CSpec / eRepo snapshots). Warns when ClinVar is
# older than 90 days.
acmg-classify status --data-dir /path/to/download/directory/data

# (Re)run downloads — same effect as scripts/setup_data.py without
# the advanced flags
acmg-classify setup --data-dir /path/to/download/directory/data --assembly GRCh38
```

### Manual evidence supplement

A tab-separated file with these columns:

```
variant_id	criterion	strength	evidence
chr17:43044295:G:A	PS3	Strong	PMID:12345678 functional study showing loss of BRCA1 HR activity
chr17:43044295:G:A	PP1	Supporting	3 affected family members segregating variant
```

> 📦 **Ready-made eRepo supplement.** A curated supplement of ClinGen Evidence
> Repository manual criteria ships per assembly at
> `resources/<assembly>/erepo_manual_criteria_{hg38,hg19}.tsv` (copied to
> `data/shared/` in [Step 4](#quick-start)). It carries calls the tool cannot
> derive automatically for variants in the eRepo: PS2, PS4, PM3, PM6, PP1, PP4,
> BS3, BS4, BP2, BP5, and BS2 for genes whose VCEP does not allow population
> (gnomAD) data for BS2 (internal-cohort / clinical BS2, e.g. TP53, CDH1, MECP2).
> For genes without a VCEP specification, BS2 must be supplied by the user. Use it as-is —
> match the file to your assembly:
> ```bash
> acmg-classify classify input.vcf -o results.tsv --assembly GRCh38 \
>   --data-dir /path/to/download/directory/data \
>   --supplement /path/to/download/directory/data/shared/erepo_manual_criteria_hg38.tsv
> ```
> Combine it with your own curation by concatenating rows into one TSV (or keep
> separate files and run in stages).

- `variant_id` must match the canonical `chrom:pos:ref:alt` used in the output (the
  normalised form; the VCF's own representation, shown as `input_variant`, is accepted too).
- `criterion` is any ACMG code (e.g. `PVS1`, `PS1`, `PS3`, `PM2`, `PP1`, `BP1`).
- `strength` is one of `VeryStrong`, `Strong`, `ThreePoint`, `Moderate`,
  `Supporting`.
- `evidence` is a free-text rationale shown in the `*_evidence` column.
- `source` (optional) is `user` or `erepo`. Without it, rows whose evidence
  starts with "eRepo" are treated as `erepo`, all others as `user`. When both
  name the same criterion for a variant, **your own curation wins** over the
  eRepo row (a warning notes the duplicate).

Manual entries can override **any** criterion — including ones the tool
evaluates automatically (PVS1, PS1, PM2, BP1, …), not just the curation-only
ones. How they combine with the tool's calls is controlled by
`--supplement-mode`:

| Mode | Behaviour |
|------|-----------|
| `merge` (default) | Keep the tool's automated calls; for every criterion a curator names, **override its strength** (e.g. PVS1 Strong → Moderate) or **add it** if the tool left it not-met. Other criteria are untouched. |
| `manual-only` | For variants **listed** in the supplement, discard all automated evidence and classify **purely from the supplement**. Variants **not listed** fall back to the tool's automated calls. |

The override is applied **before** the ACMG combination rules (PVS1↔PP3
mutual exclusion, BA1/BS1/PM2 exclusivity, PP2 / PM5 gene gating), so those
rules operate on the curator-adjusted evidence. The audit trail records the
change (e.g. `[manual override Strong→Moderate] …`).

This is the recommended path for incorporating unpublished functional data,
segregation analysis, expert-panel de novo assessments (PS2/PM6), or expert
strength adjustments to any automated criterion.

The same supplement TSV works with `acmg-classify explain` (single variant) via
`--supplement`, and for a single variant you can skip the file entirely and pass
evidence inline with one or more `--evidence CRITERION:STRENGTH[:NOTE]` flags —
see [`explain`](#explain--single-variant-detail). Both honour `--supplement-mode`.

A reference example lives at `tests/fixtures/sample_supplement.tsv`.

---

## Functional assays (PS3/BS3)

PS3 and BS3 are also taken from calibrated functional assays
(`criteria/functional_assays.py`; off with `ACMG_FUNCTIONAL_ASSAYS=false`), after the
curated supplement and ClinGen expert-panel calls and before ClinVar text mining:

- **BRCA1 / BRCA2** — the ENIGMA VCEP Specifications Table 9 V1.2
  (`resources/shared/enigma_brca12_table9.tsv`, 4,731 variants): the listed PS3/BS3
  code and strength, matched by c. on the MANE Select transcript. Variants coded
  `None`, or not in the table, get no functional code from assays.
- **Other genes** — MaveDB score sets with a *clinical* calibration (by default not
  research-use-only; ExCALIBR is opt-in, see below): `resources/shared/mavedb_functional.tsv.gz`,
  built from the MaveDB dump of 2026-06-24 (CC0). Genomic (SGE) data are matched by
  GRCh38 coordinate, protein-level data by the NP_ accession + p. change of any of
  the gene's transcripts. Per score set the MaveDB **primary** calibration is used
  (`ACMG_MAVEDB_CALIBRATION=conservative` takes the weakest of its clinical
  calibrations instead); the strength is re-derived from the range's OddsPath with
  Brnich et al. 2019 Table 3 (PS3 >2.1 / >4.3 / >18.7 / >350; BS3 <0.48 / <0.23 /
  <0.053) and capped at Strong unless a gene rule says otherwise. Several score sets
  are not stacked: the strongest call is used, and PS3 vs BS3 of equal strength
  cancel. Null consequences are skipped (PVS1), and BS3 from protein-level assays
  is withheld when the splice predictor gives ≥ 0.2 or no prediction.
- **VCEP variant-level functional tables** (`resources/shared/vcep_functional_codes.tsv`,
  built by `scripts/build_vcep_functional_codes.py` from the files the VCEPs attach to
  their CSpec pages; matched by p. change, or c. change for PAH, on the MANE Select
  transcript):
  - **TP53**: the VCEP pre-assigned code of every missense variant (Functional
    worksheet, Table S3: Kato, Funk 2025, Giacomelli, Kotler, Kawaguchi). Codes that
    depend on the nucleotide change are matched with the HGVS c. or VEP codons.
  - **OTC**: Lo et al. 2023 yeast complementation (1,570 missense variants), coded
    with the VCEP thresholds: growth ≤50% PS3_Moderate, 50–65% PS3_Supporting,
    65–80% BS3_Supporting, ≥80% BS3_Moderate. Not applied to the SMG motif
    (aa 264–276), to variants the study flags for splicing, or with a splice score
    ≥ 0.2.
  - **GALT**: the VCEP activity table (≤20% PS3_Supporting, >50% BS3_Supporting;
    discordant duplicate entries get no code).
  - **PAH**: Kanavy et al. 2019 Table S8. Variants the VCEP has classified in the eRepo
    take the PS3/BS3 code and strength of that classification (including none); for
    the others a pilot PS3 is stored as PS3_Moderate, since the current specification
    makes PS3_Strong not applicable.
  - **IDUA**: Appendix 3 activities with the study thresholds. PS3_Supporting is
    <1% (Yu) or <2% (Beesley, Yogalingam, Matte); the Matte Western-blot variants
    get PS3_Moderate. BS3_Supporting is >10% (Yu: ~10%, the pseudodeficiency
    range). A variant studied in several papers needs all of them to agree.

  A listed code (including "no evidence") is used as is, before the NCI flowchart and
  MaveDB. BS3 is withheld without a splice score below 0.2, as for MaveDB.
- **Per-gene rules** (`resources/shared/functional_evidence_rules.tsv`): genes with a
  VCEP specification use MaveDB only where the VCEP accepts OddsPath-calibrated
  assays (MYOC, CYP1B1, InSiGHT MMR genes; PTEN capped at PS3_Supporting with no
  BS3). VCEPs with an approved-assay list or decision tree (e.g. GCK kinetics,
  Hearing Loss) and every other VCEP gene get nothing from MaveDB. **TP53**: the VCEP
  Table S3 above; for variants absent from it, the NCI TP53 Database flowchart when
  `--with-tp53-functional` is on, then the calibrated MaveDB TP53 data (TP53 VCEP
  caveats with PVS1 and splice-based PP3 apply to all three).
- **Research-use-only calibrations (opt-in)** — `--with-mavedb-research`
  (`ACMG_MAVEDB_RESEARCH_USE=true`) also uses MaveDB calibrations flagged
  research-use-only, i.e. the ExCALIBR calibrations ("ExCALIBR calibration" and
  "ExCALIBR calibration (ClinVar 2018)"; 86 calibrations on 61 score sets in the
  2026-06-24 dump, 46 of which have no clinical calibration — e.g. BRCA2 SGE of
  exon 13 (incl. cisplatin/olaparib) and exons 15–26, CHEK2, PTEN, TP53). All three
  BRCA1 score sets (Findlay SGE, growth and multiplexed assays) and the BRCA2 arrayed
  HDR screen also have a clinical calibration, which is the one used. MaveDB flags them as not reviewed for clinical use, so
  they are off by default and every call based on them is labelled
  "research use only" in the evidence. Rules: a score set's **clinical calibration
  always wins**; RUO calibrations are used only for score sets without one, and
  then conservatively (all RUO calibrations of the set must agree on PS3 vs BS3,
  the weakest strength is taken; the strength comes from the calibration's label —
  ExCALIBR gives points rather than an OddsPath — and is capped by the gene rule).
  For **BRCA1/BRCA2**, ENIGMA Table 9 stays authoritative: a listed variant
  (including `None`) keeps the VCEP code, and only variants **absent from Table 9**
  are evaluated with MaveDB (clinical calibrations first, e.g. the Fayer
  calibration of the Findlay SGE, then ExCALIBR), labelled as outside the VCEP
  specification. Genes whose VCEP excludes multiplexed assays (`not_applicable`)
  are unaffected. Recorded in the provenance (`run_options.mavedb_research_use`).

Refresh the MaveDB table from a newer dump with
`python scripts/setup_data.py --data-dir <data> --only mavedb` (downloads ~1.9 GB;
`--mavedb-dump PATH` uses a local file). Calibrations use ClinVar P/LP and B/LB
variants as controls, so benchmarks against ClinVar/eRepo classifications partly
re-use those variants.

## Somatic oncogenicity (experimental)

`acmg-classify somatic VCF -o out.tsv` and `acmg-classify somatic-explain CHROM POS
REF ALT` classify the **oncogenicity** of somatic variants with the points-based
ClinGen/CGC/VICC SOP (Horak et al., Genet Med 2022;24:986-998 and its erratum):
Oncogenic ≥ 10, Likely oncogenic 6–9, VUS 0–5, Likely benign −1 to −6, Benign ≤ −7.
Clinical-significance tiers (AMP/ASCO/CAP 2017, Tier I–IV) are **not** assigned.
Only licence-free data are used (no OncoKB / COSMIC / CKB):

| Code | Points | Automated rule (data) |
|---|---|---|
| OVS1 | +8 | Null variant in a tumour suppressor: NCG canonical driver whose majority role is TSG only (`somatic_gene_roles.tsv`); stop/frameshift must be NMD-predicted or remove > 10% of the protein |
| OS1 | +4 | Same amino-acid change, **different nucleotide change**, as a ClinVar somatic-oncogenicity Oncogenic / Likely oncogenic variant (≥ 1 star, `ACMG_SOMATIC_OS1_ONC_MIN_STARS`); germline P/LP classifications are not used. The variant's own ClinVar oncogenicity is shown in the evidence but not counted (as PS1) |
| OS2 | +4 | Calibrated assay (MaveDB / ENIGMA Table 9 / TP53 VCEP data) at PS3_Strong or above, tumour suppressors only; or **CIViC**: an accepted Oncogenic assertion coded OS2, or accepted Functional evidence items supporting Gain of Function / Neomorphic (oncogenes) or Loss of Function / Dominant Negative (TSGs), rating ≥ 3 from ≥ 2 publications (`ACMG_SOMATIC_CIVIC_MIN_RATING`, `_MIN_SOURCES`); or the **laboratory-curated table** `somatic_functional_curated.tsv` (rows with `status=approved`; an approved row overrides a conflicting automated call) |
| OS3 | +4 | cancerhotspots.org v2 residue with ≥ 50 samples, ≥ 10 with this change |
| OM1 | +2 | HUVar PM1 (VCEP hotspot/domain tables or ClinVar P/LP cluster without benign variation); not with OS1/OS3 |
| OM2 | +2 | In-frame indel in an oncogene/TSG, or stop-loss in a TSG; not with OVS1 |
| OM3 | +2 | Hotspot residue with < 50 samples, ≥ 10 with this change; not with OM1/OM4 |
| OM4 | +2 | Different missense at a residue with a ClinVar oncogenic / likely oncogenic missense (≥ 2 stars, `ACMG_SOMATIC_CLINVAR_MIN_STARS`; germline P/LP not used), Grantham ≥ 0.9 × the comparator's; not with OS1/OS3/OM1 |
| OP1 | +1 | HUVar PP3 (not counted with OVS1) |
| OP2 | +1 | Manual only (needs the tumour type) |
| OP3 | +1 | Hotspot residue / in-frame indel region, this change in < 10 samples |
| OP4 | +1 | Absent from gnomAD or grpmax AF ≤ 0.01% (`ACMG_SOMATIC_OP4_MAX_AF`); ≤ 0.05% for known oncogenic variants (OS1/OS3/OM3 met; clonal haematopoiesis / mosaic outliers, `ACMG_SOMATIC_OP4_OUTLIER_MAX_AF`) |
| SBVS1 / SBS1 | −8 / −4 | gnomAD grpmax AF > 5% / > 1% |
| SBS2 | −4 | Calibrated assay at BS3_Strong or above, tumour suppressors only; or CIViC Unaltered Function evidence (same thresholds) / an assertion coded SBS2. Opposite calls from the two sources cancel |
| SBP1 / SBP2 | −1 / −1 | HUVar BP4 / synonymous with HUVar BP7 |

The CIViC table (`data/shared/civic_somatic.tsv`, CC0) is built at setup with
`python scripts/setup_data.py --data-dir <data> --only civic` (this month's CIViC release,
else last month's; `--civic-release 01-Oct-2026` / `nightly`, `--civic-dir DIR` for
downloaded TSVs, `--force-civic` to refresh); CIViC records are matched by gene and protein
change (single-variant molecular profiles). `resources/shared/somatic_functional_curated.tsv` ships as a **draft** of well-established functional studies for common oncogene hotspots (BRAF, KRAS/NRAS, EGFR, ERBB2, PIK3CA, IDH1/2, JAK2, FGFR2/3, CTNNB1, GNAS) with PubMed IDs; every row is `status=draft` and is shown but not counted until the laboratory reviews it and sets `approved` (with `curator` and `reviewed`). Put a reviewed copy in `<data>/shared/` to keep local edits outside the repository. OS1 and OS3 may both count (SOP Table 2). ClinVar oncogenicity classifications are read
from the ClinVar SQLite (`oncogenicity`, `onc_review_status`, `onc_stars` columns, from
the RCV `OncogenicityClassification`); a database built before this version lacks them —
rebuild it with `python scripts/setup_data.py --data-dir <data> --only clinvar-sqlite
--force-clinvar` (re-downloads the RCV XML; or delete `clinvar_ps1_pm5_<asm>.sqlite` and
run `--only clinvar-sqlite` to reuse a kept XML). Without the columns the ClinVar VCF
`ONC` field is used when the VCF is present. Dual-role
genes (NOTCH1/2, GATA3, WT1, …) and canonical genes without an NCG majority role get no
OVS1/OS2; edit `resources/shared/somatic_gene_role_overrides.tsv` and rebuild with
`scripts/build_somatic_resources.py` to change roles. Manual evidence sets or
overrides any criterion: `--somatic-evidence OP2:retinoblastoma`,
`--somatic-evidence OP4:not_met:CH` (`somatic-explain`), or `--somatic-supplement` TSV
with `variant_id`, `criterion`, `evidence` and optional `met` (yes/no). The output TSV has one column per criterion (`+4`,
`suppressed` or empty) and its evidence. Limitations: VAF, germline/somatic origin and
the tumour type are not used; frequency evidence does not account for clonal
haematopoiesis in gnomAD (a warning is added); cancerhotspots counts are on that
resource's canonical isoforms (a reference-residue mismatch disables the hotspot).

### Germline ACMG/AMP classification next to the oncogenicity

Each `somatic` row also carries the germline classification of `acmg-classify classify`
for the same variant, computed from the same annotation (annotation runs once): after the
somatic columns come all `classify` columns from MANE Plus Clinical to `warnings`,
prefixed `germline_` (`germline_classification_2015`, `germline_rules_2015`,
`germline_bayesian_score`, `germline_classification_bayesian`, `germline_vcep_*`,
the annotation and inference values, `germline_PVS1` … `germline_BP7_evidence`). When
the oncogenicity evidence is insufficient (VUS) the germline classification is the one
to weigh. `somatic-explain` prints the `explain` report after the oncogenicity report.
`--no-germline` leaves it out (the TSV then has the somatic columns only).

The options of `classify` that shape this classification are accepted by `somatic` /
`somatic-explain`: `--with-bayesdel`, `--with-cadd`, `--cspec GENE=CSPEC_ID`,
`--exclude-self-expert-panel`, `--supplement` (the same ACMG curator TSV as
`classify --supplement`; it also imports ClinVar expert-panel criteria, as `classify`
does), `--supplement-mode` and, in `somatic-explain`, `--evidence PS3:strong` (as
`explain`); `somatic` also takes `--classify-workers` and `--limit`. The somatic
(OVS1…SBP2) evidence has its own options, `--somatic-supplement` and
`--somatic-evidence`; a TSV given to the wrong one is rejected with a pointer to the
other. Curator evidence applies to the germline classification only: the oncogenicity
reads the automated germline criteria (PP3/BP4/BP7, PM1, PS3/BS3). `--with-bayesdel`, `--with-cadd` and
`--cspec` change those automated criteria, so they can also change OP1/SBP1.

### AMP/ASCO/CAP 2017 tiers (`--tumor-type`)

`somatic` / `somatic-explain` also assign the clinical-significance tier of Li et al.
(J Mol Diagn 2017) when the tumour type is given as an **OncoTree code**
(`--tumor-type SKCM`, `LUAD`, `COADREAD`, ...). The code is mapped to Disease Ontology
(`resources/shared/oncotree_doid.tsv`, built by `scripts/build_tumor_ontology.py` from
OncoTree 2025-10-03 and DO 2026-09-30: NCIt / UMLS cross-references, names, then the
nearest mapped parent; tissue roots in `oncotree_doid_overrides.tsv`). Evidence:

- **CIViC** accepted Predictive / Diagnostic / Prognostic evidence items and assertions
  (`data/shared/civic_clinical.tsv`, built by `setup_data.py --only civic`), matched by
  exact protein change, residue (`V600`, `G12/G13`), exon event (`Exon 19 Deletion`,
  `Exon 14 Skipping Mutation`) or gene level (`Mutation`, `Loss-of-function`). Exon- and
  gene-level "mutation" evidence applies only to variants classified Oncogenic / Likely
  oncogenic; "loss-of-function" only to null variants. Germline-origin records are skipped.
- **ClinVar Somatic Clinical Impact** of the variant itself (new ClinVar SQLite columns
  `sci`, `sci_review_status`, `sci_stars`, `sci_type`, `conditions`; rebuild with
  `--only clinvar-sqlite --force-clinvar`), the condition matched to DO by name.

| CIViC level | Same tumour type (or a more general disease, e.g. *cancer*) | Other tumour type |
|---|---|---|
| A | Tier I, level A | Tier II, level C |
| B | Tier I, level B | Tier II, level C |
| C | Tier II, level C | Tier II, level D |
| D, E | Tier II, level D | Tier II, level D |

CIViC assertions keep their AMP category for the same tumour type and are capped at
Tier II level C otherwise; ClinVar "Tier I - Strong" counts as Tier I for a matching
condition, else Tier II. Evidence in a subtype of the tumour type counts as the same
type and is flagged. Only "Supports" records count. Without Tier I/II evidence the
variant is Tier IV when benign / likely benign or common in gnomAD (SBVS1/SBS1), else
Tier III. Without `--tumor-type` no tier is assigned and the strongest evidence in any
tumour type is listed (`amp_candidates`). The TSV gains `tumor_type`, `amp_tier`,
`amp_level`, `amp_evidence`, `amp_note`, `amp_candidates`.

## Output format

The result TSV has the following columns (one row per variant):

### Identity & call

`variant_id`, `input_variant`, `chrom`, `pos`, `ref`, `alt`, `filter`,
`sample`, `depth`, `allele_count`, `vaf`,
`transcript`, `gene`, `hgvs_c`, `hgvs_p`

**One row per sample carrying the allele.** For a VCF with sample columns, each
sample whose GT contains the ALT allele gets its own row (the classification is the
same on every row): `sample`, `depth` (FORMAT/DP, else the sum of AD), `allele_count`
(reads supporting this ALT: AD[alt], else FORMAT/AO) and `vaf` (AD[alt] / sum(AD), else
FORMAT/AF, else allele_count / depth). A multi-allelic genotype such as `1/2` gives a
row for each allele with that allele's own count and VAF. A sites-only VCF, or an
allele no sample carries, gives one row with these empty.

Alleles are **normalised** on input (minimal representation, left-aligned against the
genome FASTA), as ClinVar, gnomAD and the SpliceAI score files are: an indel written
with padding bases — typical of a split multi-allelic GATK record, e.g.
`chr1:115725557 GAAA>GAA` — is evaluated as `GA>G`. `variant_id`/`chrom`/`pos`/`ref`/`alt`
give the normalised form; `input_variant` keeps the VCF's own `chrom:pos:ref:alt` when it
differed (empty otherwise), and the `warnings` column notes it (`NORMALIZED:`).

`transcript` is the transcript every criterion is evaluated on (RefSeq MANE Select
first, then Ensembl MANE Select, then canonical). When the gene also has a **MANE Plus
Clinical** transcript, supplementary columns describe it and give the
classification with the criteria evaluated on it; they are empty otherwise and
never change the row's (MANE Select) classification:

| Column | Meaning |
|--------|---------|
| `mane_plus_clinical_transcript` | Plus Clinical RefSeq accession (Ensembl when no RefSeq row); several (GNAS) joined with `;` |
| `mane_plus_clinical_hgvs_c` / `mane_plus_clinical_hgvs_p` | HGVS on the Plus Clinical transcript |
| `mane_plus_clinical_consequence` | VEP consequence on the Plus Clinical transcript |
| `mane_plus_clinical_consequence_differs` | `1` when it differs from the consequence on the evaluated transcript (e.g. intronic on MANE Select, missense on a Plus Clinical-only exon) |
| `mane_plus_clinical_classification_2015` / `_rules_2015` / `_bayesian_score` / `_classification_bayesian` | Classification with the criteria evaluated on the Plus Clinical transcript |
| `mane_plus_clinical_criteria_changes` | Criteria whose outcome differs from the MANE Select evaluation, e.g. `PP3:NotMet->Supporting; BP4:Supporting->NotMet` |

**How a Plus Clinical evaluation works.** The consequence type, the generic PVS1
tree (exon structure / NMD of that transcript) and the in-silico scores (ESM1b
isoform, REVEL transcript row) come from the Plus Clinical transcript. VCEP
position rules and ClinVar codon comparisons are numbered on MANE Select and are
read in MANE Select numbering for the same genomic residue: PM1, PS1 and PM5 as a
whole, and the position parts of BA1/BS1 (variant lists), BP1/BP3 (regions), BP4
(c. list), PM4 (regions), PP3/BP4 (domains / code tables) and the gene-specific
PVS1 trees (VCEP bands, APC, last-nucleotide rules). A variant in a region that
exists only on the Plus Clinical transcript has no MANE Select position, so those
rules are not met; the warning `TRANSCRIPT: …` says so. Disable the extra
evaluation with `ACMG_EVALUATE_PLUS_CLINICAL=false` (the notation columns stay).
`explain --transcript NM_…` prints the full report evaluated on a Plus Clinical
transcript.

The JSON output carries the same information in `mane_plus_clinical`. On
GRCh37, where VEP has no MANE flags, Plus Clinical transcripts are recovered by
accession from `resources/shared/mane_exons.tsv`.

### Classifications (both frameworks in parallel)

| Column | Meaning |
|--------|---------|
| `classification_2015` | One of `Pathogenic`, `LikelyPathogenic`, `VUS`, `LikelyBenign`, `Benign` — per ACMG 2015 Table 5 |
| `rules_2015` | The triggered criteria that drove the 2015 verdict (e.g. `PVS1 + PM2 + PP3`) |
| `bayesian_score` | Integer point total (Tavtigian 2020) |
| `classification_bayesian` | Bayesian verdict using the thresholds described below |

Bayesian thresholds:

```
≥ +10  → Pathogenic
+6..+9 → Likely Pathogenic
 0..+5 → VUS
−1..−6 → Likely Benign
≤ −7   → Benign
```

The benign side is asymmetric (prior P = 0.10): less evidence is needed to reach
benign, per Tavtigian 2020. `BA1` is scored like a Very Strong benign criterion
(−8) and the class follows the final sum (BA1 alone → Benign; BA1 with strong
pathogenic evidence → VUS or higher). The 2015 classifier keeps BA1 as stand-alone
Benign.

### VCEP classification

When a ClinGen VCEP has already classified the exact variant (bundled eRepo
snapshot, `resources/<assembly>/erepo_classifications_<hg>.tsv`; 11,534 variants in
the 2026-05-28 snapshot), its call is written next to the automated result, after
`classification_bayesian`; the columns are empty otherwise:

| Column | Content |
|--------|---------|
| `vcep_classification` | VCEP assertion (e.g. `Likely Pathogenic`; several records `\|`-joined) |
| `vcep_met_codes` | Criteria the VCEP applied (e.g. `PM2_Supporting,PP3,PS3`) |
| `vcep_conflict` | `1` when the eRepo holds different assertions for the variant |
| `vcep_expert_panel`, `vcep_disease`, `vcep_approval_date`, `vcep_erepo_url` | Panel, disease, approval date, eRepo link |
| `vcep_concordance_2015`, `vcep_concordance_bayesian` | Agreement of each automated class with the VCEP: `exact`, `same_direction` (P vs LP, B vs LB), `discordant`, or `vcep_conflict` |

The record is informational (no criterion uses it); the `warnings` column also
carries a `VCEP_CLASSIFIED` note, and the expert classification should generally
take precedence over the automated one. The JSON output carries the same record
as `vcep`.

### Annotation snapshot

`gnomad_af`, `gnomad_ac`, `gnomad_an`,
`gnomad_faf95_popmax`, `gnomad_popmax_af`, `gnomad_popmax_pop`,
`gnomad_pli`, `gnomad_loeuf`,
`clinvar_variation_id`, `clinvar_significance`, `clinvar_stars`,
`alphamissense_score`, `alphamissense_classification`,
`esm1b_llr`,
`funcvep_cti`,
`revel_score`,
`splice_tool`, `splice_score`,
`in_repeat`, `repeat_class`

`funcvep_cti` is populated only when `--insilico-tool funcvep`.
`esm1b_llr` is populated when `--insilico-tool esm1b` (default);
`alphamissense_*` when `--insilico-tool alphamissense`; `revel_score` when REVEL
data is present. All three score columns are emitted for review whenever the
corresponding data file is available, but only the tool selected by
`--insilico-tool` feeds PP3/BP4. `splice_tool` / `splice_score` reflect the
active `--splice-tool` (`openspliceai` by default).

### Values used by the criteria

`insilico_tool`, `insilico_score`, `pp3_insilico_cutoffs`, `bp4_insilico_cutoffs`,
`splice_pp3_cutoff`, `splice_bp4_cutoff`,
`af_metric`, `af_value`, `ba1_cutoff`, `bs1_cutoff`,
`pm2_metric`, `pm2_value`, `pm2_cutoff`, `gnomad_region_depth`,
`phylop`, `phylop_cutoff`

The numbers the evaluators actually compared, recorded as they evaluate: the
missense predictor PP3/BP4 used with its score and tier cutoffs (e.g.
`Supporting>=0.6903; Moderate>=0.8023; ThreePoint>=0.8583; Strong>=0.9109`; a gene's
VCEP REVEL cutoffs when they apply; a VCEP multi-predictor rule is named and detailed
in the evidence), the gene's splice-prediction cutoffs, the gnomAD metric and value
compared with the BA1 / BS1 cutoffs (FAF95, non-cancer, male AF or point AF as the
gene's specification requires), the PM2 metric / value / cutoff, the gnomAD region
mean depth of the ENIGMA BRCA1/2 PM2 gate, and phyloP with the BP7 cutoff. A cell is
empty when the criterion did not reach the point where the value is used.

### Per-criterion columns

For each of the 28 ACMG codes (`PVS1`…`BP7`) three columns are emitted:

| Suffix | Content |
|--------|---------|
| (none) | `1` if triggered (and not suppressed), `0` otherwise |
| `_strength` | One of `VeryStrong`, `Strong`, `ThreePoint`, `Moderate`, `Supporting`, `NotMet`, `Indeterminate` |
| `_evidence` | Human-readable rationale (e.g. `gnomAD FAF95_popmax=0.0421 >= 0.05`, `ClinVar 2 stars: Pathogenic`) |

### Trailing

`warnings` — pipeline-level non-fatal issues, semicolon separated.

### Provenance (sidecar)

`<output>.provenance.json` records the data versions used (ClinVar VCF/XML
release, VEP release and cache, gnomAD build, ClinGen downloads, bundled CSpec /
eRepo / MANE snapshots, in-silico tools) and the run options
(`exclude_self_expert_panel`, PVS1/PS1/PM5/PP2 parameters). JSON output carries the same
block under `metadata`.

### Skipped records (sidecar)

Sites with `ALT='.'` (no variant) are filtered out of the main TSV and written
to a `*_skipped.tsv` alongside the main output, so input/output counts can be
reconciled.

---

## Classification model

### ACMG 2015 (rule-based)

Implements Table 5 of Richards et al. *Genet Med* 2015 as written:
Benign = ≥2 Strong benign; Likely benign = 1 Strong + 1 Supporting benign or
≥2 Supporting benign (a single Strong benign criterion alone is VUS); when both
a pathogenic and a benign rule are met, the evidence is contradictory and the
variant is VUS. BA1 always gives Benign (also with pathogenic evidence; the VCEP
BA1 exception alleles are handled in BA1 itself). Criteria are counted at the
strength at which they were applied (e.g. PM2 at Supporting); benign Moderate
counts as Supporting and the +3 point tier as Moderate. With the following
ClinGen SVI updates:

- **PM2 downgraded to Supporting** (SVI recommendation, 2020)
- **PP5 / BP6 NOT applied** (SVI 2018: ClinVar reputable-source assertions
  decoupled from primary data risk double-counting with PS1/PS3/PM5)

See `src/acmg_classifier/classification/classifier_2015.py`.

### Bayesian point system (Tavtigian 2020 + Bergquist 2024)

Strength → points:

| Strength | Pathogenic | Benign |
|----------|------------|--------|
| Very Strong | +8 | −8 |
| Strong | +4 | −4 |
| Three Point (2024) | +3 | −3 |
| Moderate | +2 | −2 |
| Supporting | +1 | −1 |

Posterior probability of pathogenicity is implicit in the sum; the integer
thresholds match the natural-scale fit reported in the 2020 paper.

See `src/acmg_classifier/classification/classifier_bayesian.py`.

### Per-criterion decision basis

Each automatically-evaluated criterion, the data and thresholds it decides on,
and whether a ClinGen **VCEP gene-specific rule** can override the default.
Gene-specific parameters are stored per gene in
`resources/shared/disease_prevalence.tsv` (column names in `code` font) and the
`*_genes.py` / `pvs1/` modules; when a VCEP rule applies it is **authoritative**
and replaces the genome-wide default. The audit-trail `*_evidence` column records
which path fired.

Four cross-criterion rules are enforced after the per-criterion calls:
the allele-frequency criteria are **mutually exclusive** (BA1 > BS1 > PM2 — a
variant gets at most one); **PVS1 and PP3 are not co-applied**; for genes without
a VCEP specification, **PS4 is not counted when PM3 is met** (the PS4 evidence
states the reason; VCEP genes follow their specification); and P/LP calls in
genes without a VCEP specification whose ClinGen gene-disease validity is
Limited or weaker are capped at VUS.

**Pathogenic**

| Criterion | Decision basis (default) | VCEP gene-specific rule |
|-----------|--------------------------|-------------------------|
| **PVS1** | LoF consequence (nonsense/frameshift/canonical-splice/start-loss/whole-gene-deletion) in a gene where LoF is an established mechanism (VCEP, ClinGen HI score 3, or null variants ≥20% of the gene's ≥5 ClinVar P/LP variants; LOEUF shown for reference only); outside VCEP genes, two levels down unless the ClinGen gene-disease validity is Definitive/Strong, run through the Abou Tayoun 2018 tree (PTC-based NMD 50-nt rule, last-exon, rescue transcript, single-exon; NMD escape without an annotated domain → >10% of the protein altered = Strong, ≤10% = Moderate; canonical splice by the skipped MANE exon: in-frame / stop-codon-exon / penultimate-exon frameshift skips → same 10% rule, other frameshift skips → PVS1). See [PVS1 decision tree](#pvs1-decision-tree). | **Extensive.** `pvs1` applicability gate (LoF-not-the-mechanism genes withhold PVS1) + gene-specific trees for ~60 genes (`pvs1/vcep_pvs1.py`, APC in `pvs1/apc.py`): codon-range / critical-domain / NMD-boundary gates, per-gene initiation-codon and canonical-splice strengths, an optional per-skipped-exon splice table, PTC-codon bands, initiation codon and per-substitution canonical-splice codes (ENIGMA BRCA1/BRCA2 Table 4, `resources/shared/enigma_pvs1_splice_sites.tsv`; ATM v1.6 / PALB2 v1.3 PVS1 guides, `resources/shared/vcep_pvs1_splice_sites.tsv`), NMD-escape critical regions (ITGA2B transmembrane domain), stop-loss (GCK) and stop-codon read-through frameshift (MECP2/TCF4/CDKL5/UBE3A/SLC9A6/TP53) rules. TP53 follows the VCEP PVS1 flowchart (frameshifts placed by the PTC codon; per-site splice strengths: E1 donor / E2 acceptor / E8 acceptor N/A, E2 donor Strong (splicing worksheet), E10 donor / E11 acceptor Moderate) and KCNQ1 the VCEP decision tree (canonical splice by the skipped exon: in-frame exons 6-9 Strong, exons 11-16 Moderate, others PVS1). Also checked against the VCEP trees: GATM (NMD escape before the active-site Cys407 → Strong; splice exons 1/8 Moderate, 5/6/9 Strong), IDUA (PTC-based NMD boundary, frameshifts altering >10% → Strong, initiation codon PVS1, exon 14 splice Moderate), RPGR (ORF15 tail codons 1133-1152 → Moderate), InSiGHT MMR genes (PTC-based cutoffs, read-through frameshifts by the first altered codon, canonical splice by the skipped exon: frameshift + NMD PVS1 / in-frame Strong / frameshift without NMD Moderate, initiation codon MLH1 PVS1 / MSH6, PMS2 Strong / MSH2 N/A, last-base G>non-G Strong for all four genes), GAMT and VHL (unchanged); from the CSpec file audit: PALB2 (nonsense p.1184-1186 Moderate, frameshift beyond Tyr1183 Supporting, initiation codon PVS1), NEB (NMD-escape critical exons PVS1), F8 / HBB / HBA2 (PTC-codon bands), LGMD genes (PTC in codons 1-34 Moderate), ATM / OTC / ABCA4 initiation codon PVS1, in-frame exon skips by the VCEP trees (MYBPC3, F8, NEB, SCN genes, SCID genes, PTEN, ACADVL, F9, SLC6A8, SLC9A6, UBE3A, MECP2, HNF1A). |
| **PS1** | Same amino-acid change as an established P/LP ClinVar variant (review status ≥2 stars by default, `ACMG_PS1_MIN_STARS`). Strong if any comparator is Pathogenic; Moderate if all are only Likely pathogenic. | `ps1_splice` extends PS1 to splice-equivalent variants for genes whose VCEP allows it. Count-based VCEPs (`criteria/comparator_tiers.py`): LGMD genes (DYSF, CAPN3, ANO5, SGCA/B/G/D), F8, F9 and ACADVL give PS1 Strong for 1 P **or 2 LP** distinct comparators, Moderate for 1 LP. Where the VCEP requires the comparator to be VCEP-classified (`vcep_comparator_rules.tsv`), only eRepo P/LP or ClinVar expert-panel comparators count, minus those the VCEP excludes (e.g. classified with PS1/PM5 or PVS1). |
| **PS3** | Functional evidence, in priority order: curated supplement (any strength; the ClinGen expert panel's own PS3 for the variant in ClinVar is not imported); **calibrated functional assays** (ENIGMA Table 9 for BRCA1/2; VCEP variant-level tables for TP53, OTC, GALT, PAH and IDUA; MaveDB clinical calibrations otherwise — see [Functional assays](#functional-assays-ps3bs3); also gives BS3); text mining of ClinVar submissions citing a damaging assay — including the narrative of expert-panel submissions, read sentence by sentence — with ACMG codes removed from the text first (a cited "PS3" never counts by itself); sentences reporting a normal, wild-type-like or conflicting result are skipped, and the evidence is counted by the **distinct PMIDs cited in the functional sentences** (guideline papers excluded) and **capped at Supporting** (assay validation per Brnich 2019 cannot be judged from text); `--exclude-self-expert-panel` drops the PMIDs mined from expert-panel narratives. A text-mined PS3 is suppressed when BS3 is met. | Text mining suppressed for genes whose VCEP has no PS3 or restricts it (PALB2, PDHA1, POLG, CAPN3, ANO5). **TP53** (opt-in `--with-tp53-functional`; the NCI TP53 Database terms prohibit monetization): PS3/BS3 for missense variants from the VCEP functional flowchart (`tp53_functional.tsv`, NCI TP53 Database R21: Kato 2003 transactivation class, with Giacomelli 2018, Kotler 2018 and Kawaguchi 2005 as the other assays; "majority" counts a non-functional/functional Kato result). PS3 Strong / Moderate / Supporting and BS3 Strong / Supporting as in the flowchart; not applied with a SpliceAI-based PP3, PS3 not applied with PVS1 and downgraded to Moderate with PVS1_Strong. When assay data exist, ClinVar text mining is not used. Agreement with the TP53 VCEP PS3/BS3 calls in the eRepo: 160/172 variants. |
| **PS4** | **Curated evidence only**: curated supplement or PS4 applied by a ClinGen expert panel in ClinVar (≥3★). The number of ClinVar submissions reporting affected individuals is shown for information but not scored (individuals cannot be de-duplicated across submitters). Genes without a VCEP: not counted when PM3 is met. | — |
| **PM1** | Mutational hotspot / critical domain from the per-gene cspec table (`pm1_hotspots.tsv`; optional `alt_aa` restriction, e.g. IL2RG transmembrane residues; IL2RG PM1 also requires PM2 and no BA1/BS1/BS2; LDLR/KCNQ1 require PM2; RAG1/RAG2/IL7R not with BA1/BS1/BS2; PAH not with PP3_Strong; RYR1 N-terminal/central regions Supporting with PS1/PM5; FBN1 PM1_Strong excludes PS1/PM5 and N>S / G>A substitutions are not given PM1). TP53 also from cancerhotspots.org per amino-acid change (≥10 → Moderate, 2-9 → Supporting; `resources/clingen/cancerhotspots_TP53.tsv`). Regions are on the MANE Select transcript (VCEP numbering on other transcripts converted, e.g. MECP2 +12, UBE3A +20). Genes without a VCEP definition: PM1 from curated evidence only. <!-- Removed (Genome Medicine revision): An opt-in ClinVar fallback (`ACMG_PM1_HEURISTIC=true`: ≥3 other P/LP **missense** changes, ClinVar ≥1★, the query variant excluded, within ±25 residues and no B/LB missense; `ACMG_PM1_WINDOW`, `ACMG_PM1_MIN_PATH_VARIANTS`) is off by default because it reproduced the VCEP-defined regions poorly (residue-level F1 ≈ 0.3). --> | **Yes** — VCEP hotspot residue ranges/residues + strength are authoritative. |
| **PM2** | Rarity on the **raw** gnomAD grpmax AF: dominant < 0.0001, recessive/X-linked < 0.005 → Supporting (SVI default). | **Yes** — `pm2_threshold` / `pm2_strength` / `pm2_basis`; `pm2_subpop` (`point` = also cap GrpMax point AF, `ci95` = upper-95%-CI rule); `pm2_zygosity` homo/hemizygote ceiling (e.g. SLC6A8 0, OTC ≤1, ABCD1 0 hemi); `pm2_subset=non_cancer` and `pm2_min_depth` (ENIGMA BRCA1/2). Gene-specific cSpec wording is hard-coded for a few genes (F8/F9 "absent in males", RYR1 "1 allele allowed", ATM "n=1 in a single subpopulation", PTEN single-vs-multi-allele subpop, RUNX1 GrpMax-FAF-then-all-subpop). Variant-level PM2 exception lists (`criteria/pm2_genes.py` `PM2_EXCEPTIONS`; GALT "PM2 exception list": c.404C>T, c.563A>G, c.584T>C, c.855G>T never meet PM2). |
| **PM4** | Protein-length change from an in-frame indel or stop-loss (outside repeat regions). Not applied together with PVS1. | `pm4 = not_applicable` withholds PM4 for genes whose VCEP declined it. |
| **PM5** | Different missense at a codon with an established P/LP missense in ClinVar (review status ≥2 stars by default, `ACMG_PM5_MIN_STARS`) — Moderate (Supporting if comparators are LP-only). | **Yes** — `pm5_grantham` (require ≥ comparator Grantham), `pm5_excludes` (not co-applied with PM1/PS1 for some genes), `pm5_max`, `pm5_lp`, count-based VCEPs in `criteria/comparator_tiers.py` (points per distinct same-codon change: MYOC Strong 2P / 1P+2LP / 4LP, Moderate 1P / 2LP, Supporting 1LP; ACADVL PM5 table LP 0.5, P 1.0, Strong ≥ 2, Moderate ≥ 1, Supporting 0.5; LGMD genes Strong 2P / 3LP, Moderate 1P / 2LP, Supporting 1LP; VWF, F8, F9 Moderate 1P / 2LP, Supporting 1LP; RASopathy genes LP counted as P, Moderate for one, and the VCEP's Strong — ≥2 changes in ≥5 probands — capped at Moderate with a note because the proband count is not available), `pm5_min_count` (ACVRL1/ENG: ≥2 distinct same-codon LP/P → Strong, one → Moderate, LP counted as P; the VCEP's splicing caveat is a note in the evidence when the candidate or a comparator reaches the PP3 splice cutoff, not an exclusion). VCEP-classified comparators required where the VCEP says so (as for PS1). **PM5_PTC** for nonsense/frameshift variants (`criteria/pm5_ptc.py`, `ACMG_PM5_PTC`): RUNX1 (downstream of c.98, SpliceAI ≤ 0.20, not with PM1), CDH1 (NMD predicted, or PTC upstream of the last eRepo Pathogenic truncating variant p.Glu836Ter), ATM (PTC upstream of p.Arg3047), PALB2 (PTC upstream of p.Tyr1183) at Supporting; BRCA1/BRCA2 per-exon strength from ENIGMA Specifications Table 4 (V1.2), only with PVS1. Splice variants are not automated. SCID VCEP (ADA, DCLRE1C, FOXN1, IL2RG, IL7R, JAK3, RAG1, RAG2) PM5 point table for nonsense variants: VCEP-classified truncating variants in the same exon (NMD-predicted VUA: P/LP +1, B/LB -2; final-exon VUA: P/LP with a PTC downstream +1, B/LB upstream -2); ≥ 4 points Strong, ≥ 2 Moderate, 1 Supporting; requires PM2, Strong → Moderate with any PVS1 and Moderate → Supporting with PVS1_VeryStrong. KCNQ1 PM5 only at residues identical in KCNQ1-5 (`resources/shared/kcnq1_paralog_conservation.tsv`, built by `scripts/build_kcnq1_paralog_conservation.py` from the cardiodb paralogue-annotation alignment that the VCEP cites), P or LP comparator → Moderate, both variants SpliceAI < 0.2. |
| **PP1** | **Curated evidence only**: curated supplement or PP1 applied by a ClinGen expert panel in ClinVar (≥3★). ClinVar segregation mentions are shown for information but not scored (meioses cannot be counted from free text). | — |
| **PP2** | Missense in a gene where missense is a common mechanism & benign missense is rare. Fallback where no VCEP decides: ≥5 P/LP missense in ClinVar and a benign-missense fraction ≤5% (≤30% when gnomAD missense Z ≥ 3.09; thresholds selected against the VCEP PP2 decisions); the benign side counts ClinVar B/LB missense **plus gnomAD missense variants meeting the gene's BS1 threshold** (`pp2_gene_stats.tsv`). Thresholds via `ACMG_PP2_*`. | **Yes (dominant lever)** — `pp2` applicability is authoritative; `pp2_requires` adds co-requirements (e.g. BMPR2 needs PM2+PP3). |
| **PP3** | Computational deleterious prediction (missense: ESM1b/AlphaMissense/REVEL; splice: OpenSpliceAI/SpliceAI), Bergquist 2024 tiers. When the gene's VCEP names a predictor that the run is not using (REVEL cutoffs, BayesDel, REVEL+CADD), the evidence says so and names the option that would follow the VCEP. See [In-silico aggregation](#in-silico-aggregation-pp3--bp4). | **Yes (REVEL)** — per-gene `revel_pp3_*` cutoffs from cspec override the genome-wide default and cap the gene's strength. **Opt-in auxiliary rules (`--with-bayesdel`/`--with-cadd`, licence-gated to REVEL/AlphaMissense):** BayesDel for ENIGMA BRCA1/2 (domain-gated) and TP53 (VCEP code table; single amino-acid in-frame deletions from the VCEP "single aa BayesDel spreadsheet", `resources/shared/tp53_single_aa_del_bayesdel.tsv`: PP3 BayesDel ≥ 0.16, BP4 < 0.16 without predicted splice impact); REVEL∧CADD agreement for CTLA4/PIK3CD/PIK3R1; 2-of-3 REVEL/AM/CADD for BMPR2; CADD for ABCA4 synonymous/indel. When active the gene rule is authoritative. |

**Benign**

| Criterion | Decision basis (default) | VCEP gene-specific rule |
|-----------|--------------------------|-------------------------|
| **BA1** | gnomAD FAF95_popmax ≥ cutoff (stand-alone). Default 5%; disease-specific `min(0.05, 10×maxAF)` where parameters exist. | **Yes** — `ba1_threshold` / `af_basis` (`males` = XY AF, `popmax` = point grpmax AF, `faf9999` = filtering AF at 99.99% confidence from the GrpMax AC/AN) / `ba1_hom_count` (homo/hemizygote-count rule) per gene; `ba1_exclude` bars VCEP-listed variants from BA1 (LGMD "BS1 exception" alleles: DYSF c.2697+1G>A [= NM_003494.3:c.2643+1G>A], ANO5 c.191dup, CAPN3 c.1746-20C>G and c.2120A>G). |
| **BS1** | gnomAD FAF95_popmax above the disorder-specific expectation. | **Yes** — `bs1_threshold` / `bs1_strength`; `bs1_supporting_threshold` gives the VCEP's BS1_Supporting tier below it; `bs1_exclude` bars a specific recurrent disease allele from BS1 (e.g. MYOC p.Gln368Ter; the LGMD exception alleles above); entries are protein (`p.`) or MANE transcript (`c.`) changes. |
| **BS2** | Observed in healthy adults in gnomAD, evaluated **only for genes whose VCEP applies BS2 with population data** (23 genes), with the VCEP counts, genotypes (AR→homozygotes, XL→hemizygotes, plus female homozygotes where the VCEP counts them (`bs2_xl_hom`, MTM1), AD→carriers or homozygotes), sex restriction and strength tiers. Rules the CSpec parser cannot read are curated in `_BS2_MANUAL` (ADA ≥3 hom Strong / ≥1 Supporting; ETHE1, POLG, SLC19A3, GAMT, SCN1B ≥1 homozygote; MTM1 ≥1 hemizygote or female homozygote); GALT and the Hearing Loss genes COCH/KCNQ4 need lab confirmation or an internal cohort and are not applicable. The global ≥2 / ≥2 / ≥3 defaults apply only to a VCEP gene without a stated count (none at present). Genes whose VCEP bars population data, and genes **without a VCEP specification**, get BS2 only from curated evidence (supplement) or a ≥3★ ClinVar expert-panel assertion, because penetrance and age of onset cannot be judged automatically and healthy carriers of adult-onset or incompletely penetrant disorders are expected in gnomAD. <!-- Removed (Genome Medicine revision): non-VCEP inheritance-aware route (gene_inheritance.tsv; AR homozygotes, XL hemizygotes, AD carriers only when LOEUF < 0.5, ACMG_BS2_AD_MAX_LOEUF). --> | **Yes** — `bs2` applicability (VCEPs barring population data → withheld), `bs2_count` threshold, `bs2_female_only`, `bs2_hom_only`; a ≥3-star ClinVar BS2 assertion can substitute where the VCEP bars gnomAD. |
| **BP1** | Variant-type-vs-mechanism: applied only for genes whose VCEP names a target consequence. | **Yes (gate)** — `bp1` / `bp1_target` (`missense` for PALB2/APC/BRCA1/2; `truncating` for GoF RASopathy genes), `bp1_strength`, `bp1_exclude`, `bp1_no_splice`. No VCEP decision → not applied. |
| **BP3** | In-frame indel in a repetitive region of unknown function. | **Yes** — VCEP-gated (`bp3`) + `bp3_regions`. |
| **BP4** | Computational no-impact prediction (same tools as PP3), Bergquist 2024 tiers. | **Yes (REVEL)** — per-gene `revel_bp4_*` cutoffs. **Opt-in auxiliary rules** mirror PP3 (BayesDel for BRCA1/2 & TP53; REVEL∧CADD for CTLA4/PIK3CD/PIK3R1; all three of CADD/AlphaMissense/REVEL for BMPR2; CADD for ABCA4 synonymous/indel), licence-gated and authoritative when active. **Scope** (`bp4_scope`): not applicable for DCLRE1C/IL2RG/IL7R/JAK3/RAG1; splicing only (no missense) for CDH1/PALB2; missense only for HRAS/KRAS/SOS1; no synonymous for PAH. `bp4_missense_splice_max` (missense BP4 also needs SpliceAI ≤ value: GP9 0, RUNX1 0.20); `bp4_exclude_c` (PTEN intron 1 donor/acceptor region). For all genes, splice-prediction BP4 is not applied to introns 5' of the coding start (5'UTR introns, `c.-N+M` / `c.-N-M`). |
| **BP7** | Synonymous / deep-intronic with no predicted splice impact and (default) low conservation. Safe-distance ≥ +7 (donor) / ≤ −21 (acceptor). | **Yes** — `bp7_phylop` conservation cutoff (or `na` where the VCEP deemed conservation non-informative), `bp7_intronic = noncanonical` extends BP7 to any non-±1,2 intronic position. |

**Curated only.** PS4 and PP1 (see above).

**Not auto-applied.** PS2, PM3, PM6, PP4, BS3 (except TP53, see PS3), BS4, BP2, BP5 require evidence
(de novo confirmation, trans/cis phase, segregation meioses, phenotype
specificity) that cannot be derived from the local databases — add them via
[manual evidence](#manual-evidence-supplement). PP5 / BP6 (reputable-source) are
**deliberately disabled** per ClinGen SVI 2018 to avoid double-counting ClinVar.

### Multi-disease genes (per-CSpec evaluation)

A few genes carry several **Released, clinically distinct** ClinGen CSpecs whose
thresholds disagree — e.g. RYR1 (Malignant Hyperthermia `GN012`, Congenital
Myopathies AD `GN150` / AR `GN179`), ACTA1 (Congenital Myopathies AD `GN147` /
AR `GN169`), and VWF (von Willebrand Disease AD `GN081` / AR `GN090`). The batch
`disease_prevalence.tsv` collapses each such gene into **one conservative row**,
which `classify` / `explain` use **by default** (deliberately conservative for
these genes). To evaluate a gene under the specification that matches the
patient's phenotype, pass `--cspec GENE=CSPEC_ID` (repeatable; `classify` and
`explain`):

| Gene | `CSPEC_ID` | Specification |
|------|------------|---------------|
| RYR1 | `malignant_hyperthermia` | Malignant Hyperthermia Susceptibility VCEP (`GN012`) |
| RYR1 | `congenital_myopathy_ad` | Congenital Myopathies VCEP, autosomal dominant (`GN150`) |
| RYR1 | `congenital_myopathy_ar` | Congenital Myopathies VCEP, autosomal recessive (`GN179`) |
| ACTA1 | `congenital_myopathy_ad` | Congenital Myopathies VCEP, autosomal dominant (`GN147`) |
| ACTA1 | `congenital_myopathy_ar` | Congenital Myopathies VCEP, autosomal recessive (`GN169`) |
| VWF | `vwd_ad` | von Willebrand Disease VCEP, types 1/2 (`GN081`) |
| VWF | `vwd_ar` | von Willebrand Disease VCEP, type 3 (`GN090`) |

```bash
# malignant hyperthermia work-up: RYR1 under the MH specification
acmg-classify classify sample.vcf.gz -o sample.tsv --cspec RYR1=malignant_hyperthermia
acmg-classify explain chr19 38496283 C T --cspec RYR1=congenital_myopathy_ar   # RYR1 c.6617C>T
```

The chosen specification is noted in the `warnings` column (`CSPEC: …`) of the
variants in that gene and recorded in the provenance sidecar
(`run_options.cspec_selection`). The same variant can be classified differently
under different specifications (e.g. population-frequency thresholds differ by
orders of magnitude between malignant hyperthermia and dominant congenital
myopathy), so review classifications in these genes with the specification
relevant to the patient.

For interactive single-variant review the alternative CSpecs are made available
without altering the evaluators:

- A side table `resources/shared/disease_prevalence_multispec.tsv` carries **one
  row per gene×CSpec** (each disease's own standalone resolution), built by
  `scripts/build_disease_thresholds.py --multispec-out <path>`.
- `src/acmg_classifier/criteria/cspec_overlay.py` produces a drop-in overlay of
  the base table with the chosen gene's row replaced by the selected CSpec, and
  exposes it through `Config.disease_prevalence_tsv_override`
  (`available_cspecs()` lists the choices for a gene, `overlaid_config()` yields a
  `Config` scoped to one CSpec).

The HUVar app uses this to let a reviewer switch the active CSpec after a
single-variant analysis. The CLI exposes the same choice with `--cspec GENE=CSPEC_ID`
(repeatable; `apply_cspec_selection()` chains the overlay over all selected genes). Left unset,
`disease_prevalence_tsv_override` is `None` and the conservative aggregated table
is used.

### PVS1 decision tree

The Abou Tayoun 2018 LoF decision tree is implemented at
`src/acmg_classifier/pvs1/` and decides whether PVS1 should fire as Very
Strong, Strong, Moderate, Supporting, or be entirely suppressed based on:

- LoF-mechanism gate: the VCEP applies PVS1, the gene has a ClinGen
  haploinsufficiency score of 3, or null variants (nonsense, frameshift,
  canonical ±1/2 splice) make up ≥20% of the gene's ClinVar P/LP variants
  (≥1 star), with ≥5 P/LP variants in total (`ACMG_PVS1_MIN_NULL_FRACTION`,
  `ACMG_PVS1_MIN_PLP`). The proportion, rather than a fixed count, excludes genes
  whose pathogenic variants are predominantly missense (gain-of-function /
  dominant-negative); the thresholds were selected against the VCEP PVS1
  decisions and ClinGen HI scores (VCEP: sensitivity 0.96, specificity 0.90;
  the former ≥3-null rule: 0.97 / 0.65). gnomAD LOEUF is reported for reference
  only (LOEUF < 0.45 recognised 4% of recessive disease genes). Otherwise PVS1 is
  not applied.
- Gene-disease validity (ClinGen SVI PVS1 recommendation, Table 1): the decision
  tree applies at full strength only to genes with a Definitive or Strong ClinGen
  gene-disease relationship. For genes without a VCEP specification whose
  relationship is Moderate or weaker, or not curated, the final strength is
  decreased by two levels (Very Strong → Moderate, Strong → Supporting; Moderate
  or Supporting → not applied); the one-level option needs a null mouse model,
  which is not evaluated. `ACMG_PVS1_GDV_DOWNGRADE=false` disables this.
- PM4 is never applied together with PVS1 at any strength (SVI PVS1
  recommendation), in addition to the VCEP-specific PM4 exclusions.
- NMD predicted vs escape, from the premature termination codon (stop-gained
  codon, or the frameshift's new stop from `fsTerN`) and the MANE v1.5 exon
  structure: NMD when the PTC lies > 50 nt upstream of the last exon–exon
  junction
- Last-exon / final 50 nt of penultimate exon rules — a truncation there with
  no functional-domain evidence is **N/A** (a critical region must be shown
  removed); a domain in the truncated tail downgrades to Strong
- Rescue transcript existence
- Region of biological relevance
- Single-exon gene logic

Three VCEP overlays sit in front of the generic tree (each authoritative where
it applies, evaluated before the generic tree and its strength caps):

- **Per-gene applicability gate** (`pvs1` column of `disease_prevalence.tsv`).
  Genes whose VCEP declares PVS1 not applicable because loss-of-function is not
  the disease mechanism — gain-of-function / dominant-negative disorders (MYOC,
  the RASopathy panel, the cardiomyopathy genes, the activating PIK3 genes,
  VWF, …) — withhold PVS1 entirely. Conversely, a VCEP that **explicitly applies**
  PVS1 (`pvs1=applicable`) has established LoF as the mechanism, so the decision
  tree skips the LoF-mechanism gate for those genes (e.g. the Congenital Myopathies VCEP applies
  PVS1 Very Strong to ACTA1/RYR1 null variants — note RYR1's other VCEPs are
  gain-of-function, a multi-disease gene resolved here to the LoF context).
- **Gene-specific decision trees** for ~60 genes (`src/acmg_classifier/pvs1/vcep_pvs1.py`,
  plus APC in `pvs1/apc.py`). Each encodes its VCEP's deviations from the generic
  tree, in one of three forms:
  - **Codon-range bands** — e.g. VHL no-PVS1 before codon 54; CYP1B1 haem-binding
    domain through aa493; TP53 p.Lys351 boundary; GAA codon 916; the InSiGHT
    Lynch genes (MLH1 ≤753, MSH2 ≤891, MSH6 ≤1341, PMS2 ≤798); KCNQ1 1-581 /
    582-620 / 621-676; HBB's β-globin NMD window (codons 24-87). Some genes score
    nonsense vs frameshift differently (HNF1A p.601/p.618, AIPL1 p.328/p.337).
  - **Exon-based NMD** — NMD-predicted → Very Strong, NMD-escape → a fixed
    strength (FBN1, CDH1) or the generic 10%-of-protein rule (ACADVL, GAMT,
    ABCD1, RPGR).
  - **Initiation-codon / canonical-splice / whole-gene-deletion strengths** per
    VCEP (e.g. RPE65 start-loss Strong, GCK Supporting, VHL/DICER1 N/A; CDH1
    canonical-splice Strong default; ACADVL intron-8 GC-donor exclusion).
  - **APC** specifically: truncating variants are PVS1 only within NM_000038.6
    codons 49–2645, and canonical ±1,2 splice / "G→non-G last nucleotide" changes
    use the VCEP's allele-specific strength table (Lists A–E).
- **Optional per-skipped-exon splice override** (`resources/shared/vcep_pvs1_splice_exons.tsv`,
  consumed via `pvs1/vcep_pvs1_exons.py`). For canonical ±1,2 splice variants it
  refines the flat per-gene splice strength by the exon predicted to be skipped
  (in-frame / non-critical exon skips scored Strong or Moderate, e.g. DICER1,
  CDKL5, HNF4A, GAA, PTEN, ACADVL, F8, F9, NEB, SLC6A8, …). Ships with verified
  entries; exon numbering is generated from the MANE GFF by
  `scripts/build_vcep_pvs1_exons.py`. Rows also apply to genes without a PVS1 spec.
- **SVI exon-skipping arm.** Canonical ±1,2 splice variants are scored by the exon
  they skip, using the MANE exon structure (`resources/shared/mane_exons.tsv`):
  - An in-frame skip, a skip of the exon holding the stop codon, or an out-of-frame
    skip of the penultimate exon (NMD not expected) → 10% rule (>10% of the protein
    → Strong, otherwise Moderate).
  - Other out-of-frame skips → PVS1.
  - The rule runs in the generic tree, and in VCEP genes whose tree scores such skips
    as "role unknown" (`_GeneSpec.splice_inframe`).
- **Per-allele splice tables.** ATM, PALB2 (`resources/shared/vcep_pvs1_splice_sites.tsv`)
  and BRCA1/2 (`enigma_pvs1_splice_sites.tsv`).

The MANE-Select transcript and protein length each gene's bands are defined
against are recorded in `vcep_pvs1.py`.

### In-silico aggregation (PP3 / BP4)

Strengths are calibrated to Bergquist et al. *Genet Med* 2024 Table 2.

**Missense predictor** — pick one with `--insilico-tool`:

- **ESM1b** (default, `--insilico-tool esm1b`): Strong / ThreePoint / Moderate /
  Supporting for PP3 (LLR `≤−24.0 / ≤−14.0 / ≤−12.2 / ≤−10.7`); ThreePoint /
  Moderate / Supporting for BP4 (LLR `≥8.8 / ≥−3.2 / ≥−6.3`). Lower LLR ⇒
  more pathogenic. MIT-licensed → commercial-use ready (see
  [Commercial use](#commercial-use)).
- **AlphaMissense** (`--insilico-tool alphamissense`): Strong / ThreePoint /
  Moderate / Supporting for PP3 (`≥0.990 / ≥0.972 / ≥0.906 / ≥0.792`);
  ThreePoint / Moderate / Supporting for BP4 (`≤0.070 / ≤0.099 / ≤0.169`). No
  Strong BP4 category. Scores are CC BY-NC-SA 4.0 (non-commercial).
- **FuncVEP-CTI** (`--insilico-tool funcvep`): Strong / ThreePoint / Moderate /
  Supporting for PP3 (CTI `≥0.9109 / ≥0.8583 / ≥0.8023 / ≥0.6903`); Strong /
  ThreePoint / Moderate / Supporting for BP4 (`≤0.0174 / ≤0.0262 / ≤0.0643 /
  ≤0.1352`). Higher CTI ⇒ more pathogenic; thresholds are the per-point
  calibration of the FuncVEP paper's supplementary table (Kayaalp et al., Nat
  Genet 2026), which also gives a single Damaging/Neutral cutoff (0.4196) that
  HUVar reports but does not use to award evidence. FuncVEP rows are per gene,
  so at a locus shared by overlapping genes the row matching the evaluated gene
  is used; if none matches and the scores disagree, PP3/BP4 abstain. Scores are
  PolyForm Strict 1.0.0 (**non-commercial only, not redistributable**) → never
  the default. Scores are read from `data/<assembly>/funcvep/funcvep_cti_<asm>.tsv.gz`
  (built by `setup_data.py --with-funcvep`) **or** from a tabix-indexed
  `…vcf.gz` carrying `CTI=`/`GENE=` in INFO — so a VCF already prepared for VEP
  `--custom` can be reused as is, without a second multi-GB conversion. Point at a
  file outside `data/` with `--funcvep-path` (or `ACMG_FUNCVEP_GRCH38` /
  `ACMG_FUNCVEP_GRCH37`). See
  [Commercial use](#commercial-use).
- **REVEL** (`--insilico-tool revel`): Strong / ThreePoint / Moderate /
  Supporting for PP3 (`≥0.932 / ≥0.879 / ≥0.773 / ≥0.644`); Strong / ThreePoint
  / Moderate / Supporting for BP4 (`≤0.016 / ≤0.052 / ≤0.183 / ≤0.290`). No Very
  Strong category. When a ClinGen VCEP specifies its own REVEL cutoff for the
  gene (mined from cspec into the `revel_pp3_*` / `revel_bp4_*` columns of
  `disease_prevalence.tsv`), that gene-specific cutoff is used instead of the
  genome-wide default — and a VCEP that grants only a single strength caps the
  gene at that strength. REVEL scores are free for non-commercial use; see
  [Commercial use](#commercial-use). Requires `setup_data.py --with-revel`.

**Splice predictor** — default **OpenSpliceAI**. For a missense variant the
splice call takes precedence over the missense predictor when its max Δscore
reaches the gene's cutoff (default ≥ 0.20; VCEP-specific cutoffs, e.g. 0.50 for
the myopathy genes, > 0.5 for PAH/GAA, ≥ 0.38 for RUNX1): PP3 is then
**Supporting from the splice prediction**, even if the protein-level predictor
would give a stronger call (the two are never combined; the protein-level call
is kept in the evidence text). Below the cutoff the missense predictor's call is
used. This follows the ENIGMA BRCA1/2 flowchart and matches the BP4 side, where a
predicted splice impact (≥ 0.20) blocks a computational benign call.
`ACMG_PP3_MISSENSE_PRIORITY=strongest` restores the stronger-of-the-two rule;
the setting is recorded in the provenance. The same Δscore also feeds the PVS1
splice branch (≥ 0.20 supports splice-LoF).

- **OpenSpliceAI** (default): PP3 max_delta `≥0.20` → **Supporting**; BP4 /
  BP7 max_delta `≤0.10` → no-impact (Supporting). Shares SpliceAI's 0–1 delta
  scale. GPL-3.0; runtime inference via `openspliceai`.
- **SpliceAI** (`--splice-tool spliceai`): PP3 max_delta `≥0.20` → Supporting;
  BP4 max_delta `≤0.10` → Supporting (Walker *Am J Hum Genet* 2023: stronger
  weight requires RNA evidence).
- _SQUIRLS / MMSplice: retained in code but disabled (see overview note)._

### Commercial use

The tool itself is Apache-2.0, and the **defaults are commercial-use ready**:
ESM1b (MIT, missense) and OpenSpliceAI (GPL-3.0, splice) replace the
non-commercial AlphaMissense and the Illumina-licensed SpliceAI as defaults.

```bash
# This is the default configuration — shown explicitly for clarity.
acmg-classify classify input.vcf -o results.tsv \
    --assembly GRCh38 --data-dir /path/to/download/directory/data \
    --insilico-tool esm1b --splice-tool openspliceai
```

Notes:
- **AlphaMissense** (`--insilico-tool alphamissense`) is CC BY-NC-SA 4.0 —
  non-commercial only.
- **REVEL** (`--insilico-tool revel`) scores are **free for non-commercial use
  only**; commercial use requires a **separate licence** (contact the REVEL
  authors / Weiva Sieh — see <https://sites.google.com/site/revelgenomics/>).
  Not downloaded by default; opt in with `setup_data.py --with-revel`.
- **FuncVEP-CTI** (`--insilico-tool funcvep`) is **PolyForm Strict License
  1.0.0**: non-commercial use only, and the precomputed scores may **not be
  redistributed**. HUVar neither bundles nor downloads them by default — stage
  them yourself (`setup_data.py --with-funcvep`, Zenodo 10.5281/zenodo.18432730)
  and keep the file local. The engine reads it only under `--insilico-tool
  funcvep`, so the default configuration stays commercial-use ready.
- **OpenSpliceAI** is GPL-3.0. Running it locally to produce classifications
  (a service/report) does not trigger GPL source-disclosure; redistributing
  the tool would. Do **not** use the Illumina SpliceAI model weights bundled in
  the openspliceai repo (CC BY-NC 4.0) for commercial work — use OSAI_MANE.
- **SpliceAI** (`--splice-tool spliceai`) remains a separate
  Illumina-licensed option.
- **TP53 functional data** (`--with-tp53-functional`, off by default): the
  bundled `tp53_functional.tsv` is derived from the NCI TP53 Database, whose terms
  allow free use and reproduction with acknowledgement but prohibit any use that
  results in direct or indirect monetization (<https://tp53.cancer.gov/about>).
- gnomAD, ClinVar, VEP are commercially permissive.

---

## Project layout

```
HUVar/
├── src/acmg_classifier/
│   ├── cli.py                       # Click entry point (acmg-classify)
│   ├── config.py                    # Runtime configuration & derived paths
│   ├── pipeline/                    # Top-level orchestration
│   ├── annotation/                  # VEP / DB → AnnotationData aggregator
│   ├── local_db/                    # gnomAD / ClinVar / RepeatMasker / VEP runner
│   ├── pvs1/                        # PVS1 decision tree
│   ├── criteria/
│   │   ├── pathogenic/              # PVS1 / PS1-4 / PM1-6 / PP1-5
│   │   ├── benign/                  # BA1 / BS1-4 / BP1-7
│   │   └── cspec_overlay.py         # per-CSpec overlay for multi-disease genes (RYR1/ACTA1/VWF)
│   ├── classification/
│   │   ├── classifier_2015.py       # ACMG 2015 Table 5 combinatorial rules
│   │   └── classifier_bayesian.py   # Tavtigian 2020 point system
│   ├── models/                      # Pydantic data classes (VariantRecord, etc.)
│   ├── io/                          # VCF reader, TSV/report writer
│   ├── setup/                       # Programmatic setup / validate / status
│   └── utils/
├── scripts/
│   ├── setup_data.py                # Database download & build script
│   ├── build_disease_thresholds.py  # cspec GN*.json → disease_prevalence.tsv (+ --multispec-out side table)
│   └── build_pm1_hotspots.py        # cspec_summary.json → pm1_hotspots.tsv
├── resources/                       # tracked curated rule tables (copied to data/shared/)
│   ├── gene_inheritance.tsv         #   gene → AD/AR/XL
│   └── clingen/                     #   VCEP cspec exports + derived tables
│       ├── disease_prevalence.tsv   #     per-gene VCEP rules
│       └── pm1_hotspots.tsv         #     per-gene PM1 hotspots
├── benchmark/                       # scripts for the analyses in the manuscript (see benchmark/README.md)
├── tests/
│   ├── unit/                        # pytest unit tests
│   ├── integration/                 # end-to-end pipeline tests (require data/)
│   └── fixtures/                    # sample.vcf, sample_supplement.tsv
├── inputs/                          # benchmark input VCFs (erepo_hg38_may_2026.vcf / erepo_hg19_may_2026.vcf)
├── data/                            # annotation databases (NOT versioned)
├── pyproject.toml
├── LICENSE
├── NOTICE
└── README.md
```

---

## Configuration via environment variables

`Config` (Pydantic `BaseSettings`) reads any `ACMG_*` environment variable
or a `.env` file in the working directory. Examples:

```bash
export ACMG_DATA_DIR=/db/acmg
export ACMG_ASSEMBLY=GRCh38
export ACMG_WORKERS=8
export ACMG_INSILICO_TOOL=esm1b
# FuncVEP-CTI score files, when kept outside data/ (TSV or VCF, bgzip + tabix).
# Lets an existing VEP --custom VCF be reused instead of converting it again.
export ACMG_FUNCVEP_GRCH38=/tools/funcvep/FuncVEP_CTI_hg38.vcf.gz
export ACMG_FUNCVEP_GRCH37=/tools/funcvep/FuncVEP_CTI_hg37.vcf.gz
export ACMG_SPLICE_TOOL=openspliceai
export ACMG_SUPPLEMENT_MODE=merge   # or manual-only

# Criterion tunables (sensible defaults; override only to trade precision/recall)
export ACMG_PM5_MIN_STARS=2        # min ClinVar review stars for a PM5 comparator (1 = previous policy)
export ACMG_PM5_PTC=true            # PM5 for nonsense/frameshift variants (VCEP PM5_PTC rules); false = missense only
export ACMG_PS1_MIN_STARS=2        # min ClinVar review stars for a PS1 comparator (1 = previous policy)
export ACMG_PVS1_MIN_PLP=5            # PVS1 LoF mechanism: min ClinVar P/LP variants in the gene
export ACMG_PVS1_MIN_NULL_FRACTION=0.2 # PVS1 LoF mechanism: min proportion of null variants among them
export ACMG_PVS1_GDV_DOWNGRADE=true  # PVS1 two levels down unless ClinGen GDV Definitive/Strong (non-VCEP genes)
export ACMG_BS2_MIN_HOMALT=2       # BS2 homozygote count (fallback: VCEP gene allowing gnomAD BS2 without a stated count)
export ACMG_BS2_MIN_HEMI=2         # BS2 hemizygote count (idem)
export ACMG_BS2_MIN_HET=3          # BS2 carrier count (idem)
# (removed) export ACMG_BS2_AD_MAX_LOEUF=0.5   # non-VCEP genes no longer get gnomAD-based BS2
export ACMG_POPMAX_AF_BASIS=true   # false → force every gene's BA1/BS1 onto FAF95
                                   # (ignore per-gene af_basis=popmax point estimate)
# (removed) export ACMG_PM1_HEURISTIC=false    # PM1 ClinVar fallback for non-VCEP genes — no longer available
# (removed) export ACMG_PM1_WINDOW=25          # PM1 fallback: ± residues
# (removed) export ACMG_PM1_MIN_PATH_VARIANTS=3
export ACMG_PP2_MIN_PATH=5         # PP2 fallback thresholds
export ACMG_PP2_MAX_BENIGN_FRAC=0.05
export ACMG_PP2_MIN_MIS_Z=3.09
export ACMG_PP2_Z_MAX_BENIGN_FRAC=0.30
export ACMG_EXCLUDE_SELF_EXPERT_PANEL=false  # true = benchmark mode (see classify)
export ACMG_CURATED_EVIDENCE=false  # set automatically when --supplement / --evidence is given; enables ClinVar expert-panel criteria
```

CLI flags take precedence over environment variables.

---

## Known limitations

- **Windows native is not supported.** `setup_data.py` shells out to bash and
  htslib binaries. Use WSL2 or Linux.
- **gnomAD FILTER handling for BA1/BS1/BS2.** Records with a non-`PASS`
  FILTER currently cause the frequency-based benign criteria to be skipped.
  This is overly conservative for common variants and can lead to false LP
  calls. A fix is in the backlog; in the meantime cross-check any
  Bayesian-LP call where `gnomad_af` is high.
- **AlphaMissense license.** The non-default `--insilico-tool alphamissense`
  uses scores that are CC BY-NC-SA 4.0 — commercial use requires direct
  arrangement with DeepMind/Google. The default `esm1b` is MIT-licensed (see
  [Commercial use](#commercial-use)).
- **REVEL license.** The non-default `--insilico-tool revel` uses REVEL scores
  that are **free for non-commercial use only**; commercial use requires a
  **separate licence** from the REVEL authors (Weiva Sieh —
  <https://sites.google.com/site/revelgenomics/>). The default `esm1b` is
  MIT-licensed and commercial-use ready.
- **OpenSpliceAI is provisioned automatically.** The default `--splice-tool
  openspliceai` needs the `openspliceai` CLI (a package dependency, installed
  with `pip install -e .`, bundling the grch37/grch38 annotations) and OSAI_MANE
  model files (downloaded by `setup_data.py` for all four flanking sizes into
  `data/<asm>/openspliceai/<flank>nt/`; opt out with `--skip-openspliceai`). If
  the model dir is nonetheless absent at classification time, splice scoring is
  silently skipped and a warning logged.
- **SpliceAI.** The non-default `--splice-tool spliceai` uses pre-computed
  score VCFs that are not redistributed. Users with an Illumina license can
  place them under `data/<asm>/spliceai/`.
- **Gene-disease validity.** The VUS cap uses the ClinGen Gene-Disease Validity
  download; a gene with several curations is capped only when *all* are Limited
  or weaker. It does not check that the variant's disease matches a curated one.
- **No DUP/CNV support.** Only SNV / INDEL / MNV with explicit bases are
  classified. Symbolic CNV/SV alleles, breakends and `*` are skipped (listed in
  `<output>.not_annotated.tsv` with the reason); indels > 50 bp are classified
  but flagged `LARGE_INDEL`, because allele-matched gnomAD/ClinVar evidence and
  in-silico/splice predictors are designed for small variants. SV callers should
  be paired with a dedicated CNV interpreter.
- **Single-sample input.** Multi-sample joint VCFs are accepted but only
  variant-level (not genotype-level) information is consumed.

---

## Citing

If you use this tool in published work, please cite the underlying ACMG
guidelines as well as this software:

```
Richards S, et al. Standards and guidelines for the interpretation of
sequence variants: a joint consensus recommendation of the American
College of Medical Genetics and Genomics and the Association for
Molecular Pathology. Genet Med. 2015;17(5):405-424.

Tavtigian SV, et al. Modeling the ACMG/AMP variant classification
guidelines as a Bayesian classification framework.
Genet Med. 2018;20(9):1054-1066.

Tavtigian SV, et al. Fitting a naturally scaled point system to the
ACMG/AMP-based variant classification framework. Hum Mutat. 2020.

HUVar (acmg-classifier). Department of Clinical and Molecular Genetics,
Hiroshima University Hospital, 2026.
https://github.com/hnakahara/HUVar
```

When using `--with-tp53-functional`, also cite the TP53 Database as requested by
its maintainers — *The TP53 Database (R21, Jan 2025): https://tp53.cancer.gov*;
de Andrade KC et al. *Cell Death Differ* 2022;29:1071–1073 — and the assay
studies: Kato et al. 2003 (PMID 12826609), Giacomelli et al. 2018 (PMID 30224644),
Kotler et al. 2018 (PMID 29979965), Kawaguchi et al. 2005 (PMID 16007150).

A machine-readable `CITATION.cff` is shipped with the repository for tools
that consume it (Zenodo, GitHub citation widget, etc.).

---

## Contributing

Issues and pull requests are welcome. Please read [CONTRIBUTING.md](CONTRIBUTING.md)
for the development workflow. By contributing you agree that your
contributions will be licensed under Apache-2.0, per the [NOTICE](NOTICE) file.

---

## License

[Apache License 2.0](LICENSE) © 2026 Department of Clinical and Molecular
Genetics, Hiroshima University Hospital.

The Apache License applies to the program code. Third-party data sources accessed
by `scripts/setup_data.py` and the third-party data bundled in `resources/` are
governed by their own terms — see [NOTICE](NOTICE) for attribution and links. In
particular, the Cancer Hotspots exports in `resources/clingen/` and the TP53/VHL
rows of `resources/shared/pm1_hotspots.tsv` derived from them are made available
under the ODC Open Database License (ODbL) v1.0
([resources/clingen/LICENSE-CancerHotspots.md](resources/clingen/LICENSE-CancerHotspots.md)).

---

## Disclaimer

**This software is intended for research use only and not for clinical
diagnostic purposes.**

HUVar (`acmg-classifier`) is **not** an in vitro diagnostic device and is **not
certified for clinical decision making**. Any variant interpretation produced
by this tool must be reviewed by qualified clinical personnel.

The authors and the Department of Clinical and Molecular Genetics, Hiroshima
University Hospital make no warranty as to the accuracy or fitness for purpose
of the output, and accept no liability for clinical decisions made on the
basis of this software, in accordance with the "AS IS" provisions of the
Apache License 2.0.
