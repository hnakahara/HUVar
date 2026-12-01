# eRepo benchmark inputs: November 2026 snapshot vs May 2026

eRepo download of 2026-11-30 (`inputs/erepo-tabbed_2026-11-30.tsv.gz`, 13,997 records;
`/evrepo/api/summary/classifications/download`) compared with the 2026-05-28 snapshot used in
the manuscript. GRCh38 counts; GRCh37 behaves the same.

## How the inputs were rebuilt

`benchmark/prepare/build_erepo_inputs.py` builds, from the download:

* `inputs/erepo-original_nov_2026.csv` -- one row per non-retracted record (13,990), benchmark
  CSV format plus provenance columns;
* `inputs/erepo_hg38_nov_2026.vcf` / `erepo_hg19_nov_2026.vcf` -- one record per `GENE:HGVSc`
  (13,571 / 13,570), from the ClinGen Allele Registry genomic HGVS of each record and the GRCh38 /
  GRCh37 FASTA (`--fasta37`, GRCh37.p13), left-normalised. No TransVar step: the genomic HGVS is
  the record's own coordinate, so the `fix_vcf_from_erepo_hgvs.py` correction is no longer needed.
  The GRCh37 VCF was first built by shifting the GRCh38 records by the offset between the two
  genomic HGVS starts; rebuilding it from the GRCh37 genomic HGVS and the GRCh37 FASTA gave the
  identical 13,570 records, and every REF allele matches GRCh37.p13. Against the May GRCh37 VCF:
  9,964 / 9,967 shared SNVs identical (the 3 differences are May errors, below) and all 1,470
  shared indels consistent. Five records whose eRepo entry has no
  genomic HGVS (RPE65 c.1_1602del, PAH c.913_1199del, three RUNX1 indels) keep their May coordinate.
  378 records have no transcript c. expression (mitochondrial `m.` variants, copy-number variants)
  and are not in the VCF, as before (`inputs/erepo_build_log_nov_2026.tsv`).
* `resources/<assembly>/erepo_classifications_<hg>.tsv` (`scripts/build_erepo_classifications.py`
  + `scripts/add_erepo_details.py`) and `resources/<assembly>/erepo_manual_criteria_<hg>.tsv`
  (`benchmark/prepare/make_manual_criteria_<hg>.py --vcf ... --original ...`).

## Changes

| | May 2026 | Nov 2026 |
|---|---|---|
| eRepo records (benchmark CSV) | 12,308 | 13,990 |
| VCF records | 11,535 | 13,571 |
| classified variants | 11,532 | 13,570 |
| genes | 129 | 138 |
| curated-evidence rows / variants | 11,817 / 6,815 | 13,896 / 7,990 |

**VCF** (`vcf_changes_hg38.tsv`): 2,045 variants added; 106 renamed (the eRepo now writes the
c. change differently, e.g. `c.1067delA` -> `c.1067del`, `MYOC:c.740del` -> `c.741del`; same
variant); 15 removed (6 retracted in the eRepo, 9 no longer in the download: C12orf43 x5,
CDKL5 x3, IDUA c.456G>A); 7 coordinates corrected -- the May VCF had two invalid records
(SERPINC1 c.265_266delinsGC, RYR1 c.13979_13980delinsCT written as REF = ALT), MECP2 c.301C>T /
c.916C>T on the other MECP2 transcript (36 nt off), GCK c.772G>T 3 nt off, and the GCK / RUNX1
delins c.794delinsAA / c.1162_1163delinsAA placed one base off.

**Classifications** (`reclassified_hg38.tsv`): 84 variants present in both snapshots changed
assertion (37 LP -> P, 11 VUS -> LP, 10 VUS -> LB, 6 VUS -> B, 3 LP -> VUS, others incl. new
conflicts between records); 70 more changed only their met codes. New variants: 555 P, 525 LP,
535 VUS, 230 LB, 204 B (`new_variants_by_gene_hg38.tsv`). Genes new in the eRepo: CEP290 (69),
GFAP (78), DNAH5 (72), PAX6 (50), DDX41 (12), DDC (9), NF1 (26; CSpec GN109 Released
2026-11-19) -- all with HUVar rules since 2026-11-30 --, and OTC (110), PIK3R1 (48), RMRP (42)
(HUVar rules already present).

**Gene attribution.** The eRepo `HGNC Gene Symbol` column sometimes names an overlapping gene
rather than the curated one: HRAS records labelled LRRC56 (11), PTEN promoter records labelled
KLLN (4), RS1 intronic records labelled CDKL5 (4), CAPN3 records labelled DYSF (2), RMRP labelled
IL7R (1); and some `Variation` fields use another gene's transcript (ACADVL c.-64T>C written as
`NM_001365.4(DLG4):c.-1072A>G`; IDUA c.-2C>G / c.156C>A / c.299+6C>T written on NM_134425 /
NM_022042 (SLC26A1)). `build_erepo_inputs.py` takes the gene of the `Variation` transcript when it
has HUVar VCEP rules, then the HGNC symbol when it has; when the gene so chosen is not the
`Variation` gene, or neither has rules, the MANE c. of the VCEP gene is taken from `HGVS
Expressions`. 26 records were reassigned (`vcf_changes_hg38.tsv` carries the new names). Two PTEN
promoter records stay under KLLN (`KLLN:c.-792C>T`, `c.-794_-783del`): their eRepo entry has no
PTEN transcript expression.

**Curated evidence** (`manual_criteria_changes_hg38.tsv`): rows per criterion May -> Nov:
PM3 2,381 -> 2,790, PP4 3,907 -> 4,583, PS4 2,115 -> 2,485, PP1 1,364 -> 1,625, BS2 586 -> 650,
PS2 339 -> 436, PM6 244 -> 301, BS3 283 -> 309, BP5 213 -> 264, BP2 199 -> 217, BS4 29 -> 34,
PVS1 (RNA) 157 -> 202. 62 variants present in both snapshots changed their curated evidence.
BS2 now also covers PAX6, DDC and NF1 (BS2 needs clinical data for these VCEPs), and the PTEN
promoter record reassigned from KLLN.

**PVS1 (RNA) list** (`benchmark/prepare/pvs1_rna_list.tsv`): one entry renamed to the new c.
spelling; 39 records approved after 2026-05-28 that are labelled "PVS1 (RNA)" in the eRepo summary
were added automatically. Nine new records whose summary cites an RNA study next to PVS1 without
the label were listed for manual review and reviewed on 2026-11-30
(`pvs1_rna_review_candidates_nov_2026.tsv`, column `decision`): seven were added (DNAH5 c.12706-1G>C /
c.2052+3G>T, DDX41 c.435-2_435-1delinsCA, ATM c.2251-4A>G / c.2838+9C>G, PAX6 c.375C>A, BRCA1
c.442-?_547+?(2); the last is a copy-number variant, not in the VCF). Two are classified by the
normal rules (no curated PVS1): SLC6A8 c.1566+1G>A (no RNA study; the VCEP's PVS1_Moderate rests
on splice prediction) and BRCA1 c.671-1G>C (RNA from tumour tissue only, which the VCEP did not
count).
