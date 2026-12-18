# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/).

## [Unreleased]

### Added

- **PTEN PS3_Moderate from Mighell et al. 2018 (PTEN VCEP GN003 v3.2.0).** The specification
  names the massively parallel phosphatase assay of Mighell et al. 2018 (PMID 29706350) for
  PS3_Moderate: in Table S2 of that paper, column I (High_conf) TRUE and the cumulative score
  of column G <= -1.11. Those 1,760 missense variants are coded into
  `vcep_functional_codes.tsv` (`build_vcep_functional_codes.py --pten <mmc2.xlsx>`; p.Met1
  changes excluded as start-loss), and PTEN moves from `oddspath` to `vcep_table+oddspath`
  (PS3 max Moderate, no BS3). The scores of that table and of the study's MaveDB score set
  (urn:mavedb:00000054-a-1, which carries the High_conf column) agree exactly for all 7,657
  missense variants.
- **Per-source strength caps for `vcep_table+oddspath`:** `functional_evidence_rules.tsv` takes
  the optional columns `ps3_max_mavedb` / `bs3_max_mavedb`, which cap only the MaveDB
  fall-back. PTEN uses them for the specification's second tier, PS3_Supporting for "other
  studies demonstrating ... abnormal in vitro cellular assay" that does not meet PS3_Moderate
  (e.g. the Matreyek 2018 VAMP-seq abundance scores): a variant in the Mighell table gets
  PS3_Moderate, one absent from it PS3_Supporting.

- **SGCB PS3 from Li et al. 2023 (LGMD VCEP GN184 v2.0).** The specification names the
  sarcoglycan complex cell surface localization assay of Li et al. 2023 (PMID 37317968;
  supplementary file "PS3 assays_SGCB"): functional score < -0.5 gives PS3_Moderate, and
  BS3 is not applicable. The scores of that study's MaveDB score set
  (urn:mavedb:00000659-a-1) are coded with this threshold into
  `vcep_functional_codes.tsv` (5,904 missense variants: 1,543 PS3_Moderate, 4,361 normal;
  synonymous controls and p.Met1 changes excluded), and SGCB uses `vcep_table` (PS3 max
  Moderate, no BS3) instead of the default `not_applicable`. The RUO ExCALIBR calibration of
  the score set (which has BS3 ranges) is not consulted. `build_vcep_functional_codes.py`
  takes `--sgcb <mavedb_functional.tsv.gz>` and `--keep-other-genes` (rebuild one gene
  without the other genes' source files).

- **eRepo benchmark inputs rebuilt from the 30 November 2026 eRepo download**
  (`benchmark/prepare/build_erepo_inputs.py`): `inputs/erepo_hg38_nov_2026.vcf` /
  `erepo_hg19_nov_2026.vcf` (13,571 / 13,570 records, from the ClinGen Allele Registry
  genomic HGVS of each record instead of TransVar), `inputs/erepo-original_nov_2026.csv`, and
  `resources/<assembly>/erepo_classifications_*` / `erepo_manual_criteria_*` (snapshot
  2026-11-30; used for the VCEP-classified comparator filter, the HUVar_app VCEP display and
  the curated-evidence supplement). `make_manual_criteria_*.py` take `--vcf` / `--original`;
  the run scripts take `SNAPSHOT` (default `nov_2026`). 46 RNA-based PVS1 records added to
  `pvs1_rna_list.tsv` (39 labelled "PVS1 (RNA)" in the eRepo, 7 after manual review; SLC6A8
  c.1566+1G>A and BRCA1 c.671-1G>C, whose PVS1 rests on prediction / tumour RNA, follow the
  normal rules). Comparison with the May 2026 snapshot in `benchmark/snapshot_nov_2026/`.
  The gene of a record is the `Variation` gene when it has HUVar VCEP rules, then the eRepo
  HGNC symbol (which sometimes names an overlapping gene: HRAS records labelled LRRC56, PTEN
  as KLLN, RS1 as CDKL5, CAPN3 as DYSF, RMRP as IL7R); a record written on another gene's
  transcript takes the VCEP gene's MANE c. from `HGVS Expressions` (ACADVL, IDUA). 26
  records reassigned.
- **NF1 VCEP specification (GN109 v1.0, Released 2026-11-19).** The VCEP uses NM_000267.3
  (isoform 1); HUVar evaluates on the MANE Select NM_001042492.3, which adds exon 31 [23a]
  (codons 1371-1391), so isoform-1 codons > 1370 are +21 and exons > 30 are +1.
  `disease_prevalence.tsv` row (BA1 > 0.0002, BS1 Strong > 0.00002, PM2 absent, PP3 REVEL
  >= 0.641, BP4 REVEL <= 0.248, BP4 / BP7 SpliceAI < 0.18, BP7 intronic beyond +7 / -21;
  PM4, PP2, BP1, BP3 not applicable; BS2 needs clinical data), PVS1 spec (NMD PVS1 /
  escape Moderate, initiation codon PVS1; nonsense / frameshift in exon 23a N/A (exon absent
  from NM_000267.3, PVS1 decision tree v1.0); canonical splice PVS1 except isoform-1 exons 17 /
  51 / 57 Moderate and exon 23a N/A), PM1 (Strong p.844-848, Met1149, Arg1276, Lys1423,
  Arg1809; Moderate missense in the central GRD and the SPRED1-interaction domain;
  in-frame indels Strong at those residues / domains and Moderate elsewhere,
  `pm1._PM1_INDEL_GENEWIDE`), PM5 Moderate (P) / Supporting (LP), PS3 not applicable
  (folded into PVS1_RNA). SpliceAI PP3: any delta >= 0.6, or a gain AND a loss delta
  both >= 0.4 (`SpliceScore.gain_max` / `loss_max`, read from the SpliceAI / OpenSpliceAI
  INFO field). Not automated: PVS1_RNA, PS2 / PS4 / PP1 / PP4 / BS2 / BS4 / BP2 / BP5
  points (curated evidence).
- **Six VCEP specifications Released after the June 2026 snapshot** (from
  `resources/clingen/cspec_api/`, copied to `cspec_json/`): CEP290 (GN226), GFAP (GN157),
  PAX6 (GN162), DDX41 (GN159), DNAH5 (GN134) and DDC (GN163) get `disease_prevalence.tsv`
  rows (overrides in `build_disease_thresholds.py`), PM1 hotspots, PM4 rules, comparator
  rules and PS1 / PM5 tiers (`comparator_tiers.py`), PM5 splice conditions, and PVS1 specs:
    - CEP290: PTC p.2-2448 PVS1 / p.2449-2454 Strong / later Moderate; start loss and
      canonical splice PVS1; PP3 / BP4 on CADD (Moderate >= 28.1 / Supporting >= 25.3;
      UTR >= 20; BP4 <= 0.15 / <= 17.3) with `--with-cadd`; BP4 for synonymous / intronic
      variants outside the first / last 3 exon bases and +7 / -21.
    - DNAH5: PTC codons 2-4557 PVS1 / 4558-4624 Moderate; canonical splice by skipped exon
      (in-frame role-unknown exons Moderate) and only with SpliceAI >= 0.2; PM1 / PM1_Supporting
      residues with PM1 + PM5 + PP3 <= Strong; PM4 with conserved residues, stop-loss
      Supporting; BP7 not for synonymous changes in the first / last 3 exon bases.
    - DDX41: NMD -> PVS1, -1 frameshifts escaping NMD and frameshifts without a stop
      (non-stop decay) -> PVS1; PM5_Supporting for NMD / NSD null variants; PP3 / BP4 on
      AlphaMissense (>= 0.792 / <= 0.169, Supporting only); PM4 for stop-loss only; BA1 /
      BS1 on the continental MAF with >= 2,000 alleles and >= 5 variant alleles.
    - GFAP: PVS1, PP3 and BP4 not applicable; PM1 aa 59-88 (missense and in-frame
      indels); PS1 Strong and PM5 Moderate also from a Likely pathogenic comparator; BS2 for
      a gnomAD homozygote; Likely benign on BS1 alone.
    - PAX6: PM1 paired domain / homeodomain (c.10-427 / c.676-841), not with BS1 or PM5;
      PM5 Moderate for 1 P or 2 LP; stop-loss not under PM4 (scored under PVS1 by the VCEP).
    - DDC: PM1 hotspots p.147-149, 192, 271, 303, 327-357; PS1 Strong from a P or LP
      comparator; PM5 Moderate for 1 P or 2 LP; BP4 not for missense variants.
  VCEP decision-tree files (supplied 2026-11-30):
    - DDX41 PVS1 tree / splicing variants table: initiation codon PVS1_Strong; PTC in
      c.1678-c.1682 or later escapes NMD -> PVS1_Moderate; every canonical splice site
      from the table (c.434+2T>C and c.1549+2T>C N/A). PM4 tree: stop-loss
      substitutions (all TAILVAR 0.99) and in-frame indels at the stop codon.
    - PAX6 PVS1 flow-chart: NMD PVS1 / escape Moderate; late frameshift extending the
      protein and stop-loss PVS1_Strong; splice exons 2/3/6/7/9 Strong, 13/14 Moderate,
      others PVS1; initiation codon Moderate.
    - DDC PVS1 tree: PTC before c.1411 PVS1, after Moderate; splice exons 3-6 / 12-14
      Strong, 1 / 15 N/A, others PVS1; initiation codon Moderate; SpliceAI PP3 >= 0.5
      (0.2-0.5 inconclusive); BP7 not for synonymous changes at the first / last 3 exon
      bases nor intronic +1..+7 / -1..-21.
  PS3: DDX41 "Do not use" (no text-mined PS3); CEP290 PS3 capped at Supporting.
  New: exon-edge windows (`criteria/exon_edges.py`), BP4 scope `no_missense`, PM5 splice
  mode `lowhigh`, `_GeneSpec.nsd_fs_minus1` / `nmd_last_codon` / `splice_na_alleles`.
- **Latest CSpec specifications for review** (`resources/clingen/cspec_api/`, 250 files,
  GN001-GN251, fetched 2026-11-17 by `scripts/fetch_cspec_api.py`), with `manifest.tsv`
  comparing each specification with the June 2026 snapshot the tables are built from,
  and the CSpec web-page PDFs of the 128 Released specifications with plain-text copies
  (`resources/clingen/cspec_pdf/`, `--pdf`), which also carry the general "VCEP
  Specifications" text that the API JSON lacks. Not read by the engine.
- **Germline ACMG/AMP classification in the somatic output.** `somatic` rows carry the
  `classify` columns (MANE Plus Clinical .. warnings) with a `germline_` prefix after the
  somatic columns, computed from the same annotation; the germline criteria are reused
  by the oncogenicity evaluation instead of being evaluated twice. `somatic-explain`
  prints the `explain` report after the oncogenicity report. New `somatic` /
  `somatic-explain` options: `--with-bayesdel`, `--with-cadd`, `--cspec`,
  `--exclude-self-expert-panel`, `--supplement-mode`, `--no-germline`; `somatic` also
  `--classify-workers` and `--limit`. `pipeline.classify_variants()` classifies
  already-annotated variants.

### Changed

- **PS3 no longer imports the ClinGen expert panel's own PS3** for the variant from
  ClinVar (>=3-star record), also when curated evidence is in use. PS3 now comes from
  the manual supplement (user curation / eRepo supplement), the VCEP functional
  tables, the TP53 flowchart, ENIGMA Table 9 / MaveDB, or ClinVar text mining
  (Supporting). PS4 / PP1 / BS2 keep the expert-panel import. Matches the method
  described in the manuscript.
- **PS3 text mining reads the study, not the code.** ACMG/AMP codes ("PS3",
  "PS3_Moderate", ...) are removed from the SCV texts before the functional-study
  patterns are applied (`\bPS3\b` is no longer a positive trigger). The narrative of
  expert-panel / practice-guideline SCVs is now mined as well, sentence by sentence
  (a VCEP summary's in-silico or segregation statements no longer cancel a functional
  study described in another sentence); its PMIDs are stored with an `ep:` prefix
  and dropped by `--exclude-self-expert-panel`. Still capped at Supporting and
  counted by distinct PMIDs. Requires rebuilding the ClinVar SQLite
  (`setup_data.py --only clinvar-sqlite`).
- **PS3 text mining: normal results, unrelated citations and BS3 conflicts.**
  (1) A functional sentence that reports a normal, wild-type-like or conflicting result
  ("do not show an increased sensitivity", "as effectively as wild type", "normal GAMT
  enzyme activity", "conflicting data", "95% of wild type") is no longer counted, while
  "<15% of wild-type activity" and "lower than normal enzyme activity" now count as
  damaging: they used to be discarded because "wild-type activity" reads as a normal
  result (below 50% of the wild type is damaging, from 80% normal; 50-80% as before). (2) Only the PMIDs cited in
  the functional sentences are counted, not every citation of the submission; guideline
  papers (ACMG/AMP 2015, Sherloc, Brnich 2019, ...) are excluded. A submission that names
  no PMID next to the functional result therefore no longer gives PS3. (3) A text-mined
  PS3 is suppressed when BS3 is met (curated or assay-based). (4) The contracture tests
  that diagnose malignant hyperthermia in a patient ("in vitro contracture test", IVCT,
  CHCT; cited for PS4 in the RYR1 VCEP narratives) are not functional studies of the
  variant and are no longer an indicator. (1), (2) and (4) require
  rebuilding the ClinVar SQLite: move the old SQLite away and run `setup_data.py --only
  clinvar-sqlite` (keeps the downloaded XML), or add `--force-clinvar` for a new release.

- **KCNQ4 functional assays: `oddspath` capped at Supporting (was `not_applicable`).** The
  Hearing Loss VCEP specification (GN005 v2.0) allows PS3_Supporting / BS3_Supporting for
  assays outside its predefined list (GJB2 / SLC26A4 / COCH) when the assay is validated
  with known pathogenic and benign variants, relates to the phenotype and approximates
  physiological conditions. The MaveDB clinical (IGVF) calibrations of the Zheng 2022 KCNQ4
  current measurements are therefore used, with PS3 and BS3 capped at Supporting (BS3 still
  withheld without a splice score < 0.2).

- **Fixes from the eRepo discordance review** (revel_manual, GRCh38, 2026-11-30 snapshot;
  items A-03 / A-05 / A-07 / A-08 / A-09 / A-11 / A-12 of the review workbook):
  - Splice-site indels are read from the HGVS (3'-shifted) position
    (`vep_runner.hgvs_splice_correction`). VEP calls the consequence at the left-aligned VCF
    position, so a duplication / deletion in a repeat next to an exon boundary (c.138+2dup,
    c.1678+3_1678+6del, c.604+3_604+6dup) was reported as splice_donor_variant or frameshift
    and given PVS1 although the GT / AG is intact. Indels whose named positions are all at
    intronic offset >= 3, a single-base +2 duplication or an insertion after +2 are now
    splice_region_variant (offset <= 8) or intron_variant; ranges naming +1 / +2 keep VEP's
    call.
  - RUNX1 PVS1 follows the v3.1 decision tree for SNVs (`trunc_c_bands`): nonsense /
    frameshift starting in c.1-c.97 (exons absent from isoforms a and b) -> N/A; NMD:
    nonsense c.98-916, frameshift -1 c.98-758, +1 c.98-779 -> PVS1; beyond -> PVS1_Strong.
    A frameshift starting in the 5'UTR and running into the CDS is placed at c.1. Splicing
    table: c.98 acceptor -> PVS1 (was N/A); intron 1 acceptor (c.-59, isoform-c-only start
    exon) -> N/A.
  - BRCA1: nonsense / frameshift starting in exons 8(9)-9(10) (c.548-670) -> PVS1 N/A and
    PM5_PTC N/A whatever exon the PTC falls in (Table 4 "Δ(E8,9)[Δ(E9,10)] rescue expected";
    `_GeneSpec.trunc_start_na`). ENIGMA Table 4 splice codes also apply to indels at a listed
    +/-1,2 position when every listed substitution there shares the code (c.670+1del -> N/A).
  - BP4 from splice prediction for UTR and 5'UTR-intron variants in the genes whose VCEP
    applies it to non-coding variants (`bp4.BP4_NONCODING_GENES`: Brain Malformations, MYOC,
    DICER1, RPGR, RS1, RASopathy, LGMD, RUNX1).
  - SERPINC1: the six founder variants excluded from BS1 are excluded from BA1 as well.
  - PS1 also takes VCEP-classified comparators from the eRepo snapshot
    (`vcep_comparators.erepo_same_aa_comparators`): P / LP variants with the same amino-acid
    change and no benign record, when ClinVar does not return them at the required stars.
    `erepo_classifications_*.tsv` gain an `hgvs_p` column
    (`scripts/build_erepo_classifications.py`).

- **Fixes from the eRepo discordance review, second batch** (items A-13 / A-15 / A-16 /
  A-20 / A-21 / A-22 / A-25 / A-28 / A-30-A-35 / A-39-A-42; PVS1 items follow each gene's
  decision tree):
  - BP7: the Walker +7 / -21 range also covers splice_region_variant calls (VEP calls +7 / +8
    splice region; ACADVL, ABCD1, GALT, ITGA2B were missed). UTR variants get BP7 on the same
    splice and conservation gates for the VCEPs whose BP7 text names non-coding / UTR variants
    (`bp7.BP7_NONCODING_GENES`: RASopathy incl. LZTR1, Brain Malformations, MYOC, RPGR, RS1,
    LGMD v2.0, RUNX1). NF1 BP7 no longer requires conservation (GN109 names none).
  - gnomAD v4.1 joint records flagged `EXOMES_FILTERED` / `GENOMES_FILTERED` (failed in one
    dataset, passed or absent in the other) count as passing QC for BA1 / BS1 / BS2 / PM2;
    `BOTH_FILTERED` and per-dataset filters still fail. The flag is kept in
    `GnomADData.filter_flag` and named in the BA1 / BS1 evidence. These records (mostly
    genome-only UTR / intronic sites) were reported as "No valid gnomAD record".
  - PVS1 per decision tree: LDLR spec (FH VCEP Figure 1: nonsense / frameshift before codon
    830 -> PVS1, from codon 830 -> Moderate; in-frame skips of exons 1-17 -> Strong, exon 18 ->
    Moderate; initiation codon -> Moderate). POLG spec (NMD escape in the polymerase domain ->
    Strong, critical region). CAPN3 NMD boundary codon 795. ADA / DCLRE1C trees: NMD
    boundaries (codons 342 / 368) and the ">10% removed -> Strong only with >=1 pathogenic
    variant downstream / within the deleted region, else Moderate" rule, read from the VCEP's
    eRepo P / LP (`vcep_comparators.erepo_plp_in_codons`, `_GeneSpec.downstream_p_rule`);
    DCLRE1C initiation codon -> Supporting (closest in-frame start p.Met8, no pathogenic
    variant upstream). GJB2 initiation codon -> Moderate (SVI flowchart). New
    `vcep_pvs1_splice_exons.tsv` rows: BMPR2 exons 2/3/4/6 Strong (critical domains), ITGA2B
    exons 7/8/10/13/15 (beta-propeller) and 29 (transmembrane) Strong, LDLR, and LZTR1 exons
    2/3/6/18 PVS1 (not in the tree's in-frame exon list). SCN8A: a null consequence on the MANE
    Plus Clinical NM_014191.4 (exon 5N) is scored when the MANE Select one is not (the tree
    names both isoforms biologically relevant). ENIGMA Table 4: a deletion / delins whose
    range removes listed +/-1,2 sites takes their shared code (BRCA1 c.3991_4096+10delinsAT
    -> Moderate, BRCA2 c.672_681+23del -> N/A).

- **VCEP requirements audit (all genes, automated criteria).** Corrections where the
  result differed from the specification text:
  - PS1 paralogue: MAP2K1/MAP2K2 and SOS1/SOS2 comparators are looked up at the aligned
    residue (`ps1_paralog_map.tsv`, UniProt alignment; MAP2K2 = MAP2K1 + 4, SOS1 p.269 =
    SOS2 p.267) instead of the same residue number.
  - PM4: Rett / Angelman genes (MECP2, CDKL5, FOXG1, TCF4, UBE3A) — in-frame indels in a
    non-repeat region are Moderate, < 3 aa Supporting unless in a PM1 functional domain
    (`small_outside` rows); MECP2 / UBE3A regions are now in MANE numbering. Stop-loss
    variants in MECP2 / UBE3A are PM4_Strong. LDLR / RS1
    need PM2 (`requires` rows); AIPL1 / GUCY2D need a conserved residue (PhyloP > 2.0).
  - PM2: ITGA2B / ITGB3 — Moderate only when absent, Supporting below 0.0001.
  - PP3: SCN1A/1B/2A/3A/8A capped at Moderate; PP3 + PM1 limited to Strong for the SCN
    genes and PAH (PM1 is reduced or withheld). VHL splice-based PP3 needs SpliceAI > 0.5.
  - BP4: VHL on splice predictions only; GP1BA / GP1BB need SpliceAI = 0.
  - PM5: the LGMD conditions (SpliceAI < 0.5 for both variants, REVEL > 0.7) apply to
    CAPN3, ANO5 and SGCA/B/G/D as well as DYSF; RPGR Moderate needs two Pathogenic
    comparators.
  - PS1 paralogue (continued): BRAF/RAF1 and HRAS/KRAS/NRAS/MRAS/RIT1/RRAS2 are aligned
    the same way (HRAS p.Gly12 = MRAS p.Gly22 = RIT1 p.Gly30 = RRAS2 p.Gly23; BRAF p.Asp594
    = RAF1 p.Asp486).
  - BS1_Supporting tier (new column `bs1_supporting_threshold`): ABCA4, ACVRL1 / ENG
    (Strong with >= 2 homozygotes), BRCA1/2, hearing-loss recessive genes, PTEN.
  - PM2 gene clauses: one allele allowed (DNM2, NEB, SCN genes; MTM1 in females only),
    minimum alleles assessed (2,000 / 10,000), ACVRL1 / ENG < 6 alleles, APC single-allele
    cutoff, CDH1 and TP53 subpopulation rules, DICER1 global AF with one allele per
    subpopulation and 20x coverage.
  - RASopathy genes: PM1 and PM5 are no longer mutually exclusive ("may be used in
    conjunction at moderate levels"); PM1 is withheld only when PM5 is Strong.
  - RASopathy PM5 "applicable for observed analogous residue positions": P / LP changes
    to a different amino acid at the aligned residue of a paralogue (BRAF/RAF1,
    MAP2K1/2, SOS1/2, HRAS/KRAS/NRAS/MRAS/RIT1/RRAS2) count as PM5 comparators.
  - General "VCEP Specifications" text of the CSpec pages (not in the criteria JSON;
    reviewed from `resources/clingen/cspec_pdf/text`):
    - PM5 splice / PP3 / Grantham conditions for TP53, RUNX1, CYP1B1, OTC, IDUA, AIPL1;
      PS1 (same amino-acid change) is withheld when the candidate is predicted to affect
      splicing for TP53, MYOC, RUNX1, OTC, IDUA, ATM.
    - Combined-weight ceilings: PP3 + PM1 <= Strong (OTC, CYP1B1); CYP1B1 PP3 + PM1 + PM5
      <= 5 and PP3 + PM1 + PS1 <= 6 points; MYOC PP3 + PM5 <= 5 and PP3 + PS1 <= 6;
      F8 / F9 PM1 + PM5 <= Strong; TP53 PS1 + PM5 <= Strong.
    - PM1 not with PM5_Strong (SCN genes, ACVRL1, ENG); RPE65 PM1 not with BA1 / BS1.
    - BA1 / BS1 minimum allele counts (CDH1, MYOC, CYP1B1, RUNX1, F8, F9); SERPINC1
      founder variants excluded from BS1. (APC's "non-cancer dataset" is not applied:
      the GRCh38 non-cancer companion DB covers the BRCA1/2 contigs only by default.)
    - PM2 coverage (CDH1 30x, HBB / HBA2 20x); HBB / HBA2 BP7 (SpliceAI <= 0.3, not
      conserved); PTEN splice cutoffs (PP3 >= 0.5, BP4 <= 0.2); PAH BP4 Very Strong;
      ABCA4 BP4 not with BP7; AIPL1 PM4 in p.328-384 only for indels >= 5 aa.
    - RYR1 in-frame deletions in the pore region (aa 4800-4950) PM4_Strong; CDH1 PP3 not
      at c.387G (last nucleotide of exon 3); BRCA1 / BRCA2 BA1 and BS1 withheld when the
      gnomAD mean read depth is below 20 (needs the coverage database).
    - CDH1 (Luo et al. J Med Genet 2023 supplement, Tables S4 / S5): PVS1_Moderate at the
      exon 3 donor and the exon 11 / exon 12 acceptors; PM5_Supporting for canonical
      splice variants only at the 15 sites the splicing table lists; initiation codon
      PVS1. BA1 / BS1 for CDH1 and F8 / F9 on the filtering AF at 99.99% confidence
      computed from the GrpMax AC / AN (`af_basis=faf9999`).
    - CDH1 VCEP v3.1 PVS1 decision tree: nonsense / frameshift (-1) / frameshift (+1)
      variants are graded by their c. position (PVS1 / PVS1_Strong / PVS1_Moderate:
      nonsense c.4-2388 / 2389-2508 / 2509-2646; fs-1 c.4-2375 / 2376-2443 / 2444-2646;
      fs+1 c.4-2352 / 2353-2499 / 2500-2646) instead of the NMD / last-exon rule.
    - Likely benign on a single benign Strong criterion in the 2015 classifier:
      CDH1 BS1 alone or BS2 alone, IDUA BS1 alone, RUNX1 / DDX41 BS1 alone when no
      pathogenic criterion is met (`Classifier2015.classify(..., gene=)`).
    - GUCY2D / AIPL1 PS1: comparison variants with SpliceAI > 0.1 are not used (precomputed
      SpliceAI lookup). MYOC / CYP1B1 / BMPR2 PM2: a GrpMax population with fewer than
      10,000 / 2,000 / 1,000 alleles is not used (global AF instead).
  - IL2RG PM2_Supporting: GrpMax FAF < 0.000124 and no hemizygotes in gnomAD.
  - BS2 from gnomAD counts: SLC6A8 (>= 2 homo-/hemizygotes; not co-applied with BS1) and
    PDHA1 (>= 16 hemizygotes Strong, 4-15 Supporting).
  - PM4: PTEN only in the catalytic motifs (and stop-loss); NEB in-frame deletions in
    exon 55 Strong; RPGR ORF15 aa 1079-1152 Moderate. PM5: CYP1B1 Moderate with two LP.
  - PP3 / BP4 / BP7: SCN BP4 Supporting / Moderate only; PAH BP4 Moderate / Strong;
    RPGR / RS1 BP4 Strong up to 0.016 and Very Strong (their Stand Alone tier, new column
    `revel_bp4_very_strong`) at <= 0.003; AIPL1 PP3 Moderate / Strong; ABCA4 PP3_Moderate
    for SpliceAI >= 0.8 and BP7 at Moderate; no conservation requirement for BP7 where
    the VCEP states none (32 genes); BP7 / BP4 splice cutoff 0.2 for GCK, HNF1A, HNF4A
    and BP7 0.2 for GP1BA, GP1BB, GP9.

- **PS3/BS3 from the VCEPs' variant-level functional tables**
  (`resources/shared/vcep_functional_codes.tsv`, `scripts/build_vcep_functional_codes.py`;
  policy `vcep_table` in `functional_evidence_rules.tsv`).
  - TP53: Table S3 of the VCEP Functional worksheet (4,193 missense rows, Funk 2025
    included). Codon-specific codes are matched by c. / VEP codons. The table is now
    the default; the NCI flowchart (opt-in) and MaveDB are used only for variants
    absent from it.
  - OTC: Lo 2023 yeast complementation with the VCEP growth thresholds; SMG motif and
    splice-impact variants excluded.
  - GALT: the VCEP activity table.
  - PAH: Kanavy 2019 Table S8. For the 76 variants classified in the eRepo, the
    current VCEP code and strength are used (including PS3 Strong, or no
    PS3/BS3). Pilot-only PS3 calls are stored as PS3_Moderate.
  - BS3 from these protein-level tables is withheld without a splice score < 0.2.
  - IDUA: Appendix 3 "Variants" sheet (30 variants; the numeric cells are
    percent-formatted), coded with the study thresholds and the Matte Western-blot
    PS3_Moderate. Multi-study variants need concordant calls.
- **Rules from the files distributed on the CSpec pages** (audit of the 473 files
  attached to the 112 released specifications; revisions published after the
  2026-06-05 snapshot are tracked separately and not applied here).
  - **PVS1, SVI exon-skipping arm.** Canonical +/-1,2 splice variants were always
    PVS1 in the generic tree. Using the MANE exon structure
    (`vcep_pvs1_exons.exon_skip_effect`), an in-frame skip, a skip of the exon holding
    the stop codon, or an out-of-frame skip of the penultimate exon now follows the
    10%-of-protein rule (Strong / Moderate). Frame-disrupting skips predicted to
    undergo NMD stay PVS1.
  - **PVS1, per-gene in-frame skips.** New `_GeneSpec.splice_inframe`:
    - 10% rule: MYBPC3, F8, NEB, SCN1B / 2A / 3A / 8A, FOXN1.
    - Strong, with a note that the VCEP needs a downstream pathogenic variant: ADA,
      DCLRE1C, JAK3, IL7R, IL2RG.
  - **PVS1, new rows in `vcep_pvs1_splice_exons.tsv`.** PTEN 3 / 8 / 9 Strong;
    ACADVL 3 / 6 / 9 / 11 / 12 / 20 Moderate and 13 / 14 Strong; F8 7 PVS1 and
    25 / 26 Strong; F9 1 / 4 / 5 Strong; NEB 55 and 161–183 PVS1; SLC6A8 2 / 5
    Strong; SLC9A6 4, UBE3A 9 / 10, MECP2 3 and HNF1A 10 Strong (VCEP exon numbers
    mapped to MANE). Rows now also apply to genes without a PVS1 spec.
  - **PVS1, per-allele splice tables** (`resources/shared/vcep_pvs1_splice_sites.tsv`,
    read with the ENIGMA Table 4):
    - ATM v1.6: list B Strong, lists C / F Supporting, and the 5'UTR, GC-creating and
      GC-donor sites N/A.
    - PALB2 v1.3: c.49-1/-2 Moderate, c.211+1/+2 Supporting, list D Strong,
      c.108+2T>C and c.3350+2C>T N/A.
    - TP53: c.74+1/+2 Strong (PVS1 Splicing Worksheet). The exon 8 acceptor stays
      N/A, following the flowchart.
  - **PVS1, truncation rules.**
    - PALB2: nonsense p.1184–1186 Moderate. A frameshift impacting p.Tyr1183 with an
      extended C-terminus is Strong; one starting after Tyr1183 is Supporting
      (`fs_tail_rule`).
    - NEB: the NMD-escape region (critical exons 161–183) is PVS1.
    - F8, HBB and HBA2: bands are keyed on the PTC codon.
    - New LGMD specs (DYSF, SGCA, SGCB, SGCG, SGCD, CAPN3, ANO5): a PTC in codons
      1–34 is Moderate (re-initiation, `trunc_reinit_moderate`); otherwise
      NMD → PVS1, escape → 10% rule; in-frame splice → 10% rule.
  - **PVS1, initiation codon.** ATM, PALB2, OTC and ABCA4 (new spec) are PVS1.
  - **BA1 / BS1 exclusions.** The ABCA4 BS1 exclusion list (7 variants), and the HBB
    Appendix 4 (13 variants) and HBA2 Appendix 4 (c.95+2_95+6del) BA1 / BS1
    exclusions.
  - **PM1 and BS2.**
    - ACADVL PM1: p.460–466 added (PM1 table, 03/13/25).
    - FOXN1 / JAK3 PM1 caveat from the corrections documents: must not meet BA1, BS1
      or BS2.
    - DCLRE1C BS2 counts homozygotes only (count 1).
- **HGVS columns carry the change only.** `somatic` TSV `hgvs_c` / `hgvs_p` no longer
  include the NM_ / NP_ accession (as `classify` already did), and VEP's URL-encoded
  `%3D` is written as `=` (`p.Ser34=`) in both TSVs (`tsv_writer.change_only`).
- **Rules that needed the VCEPs' supplementary files.**
  - TP53 PP3/BP4 for single amino-acid in-frame deletions from the VCEP "single aa
    BayesDel spreadsheet" (`resources/shared/tp53_single_aa_del_bayesdel.tsv`, 375
    deletions): PP3_Supporting BayesDel >= 0.16 (or a predicted splice effect),
    BP4_Supporting < 0.16 without splice impact; same BayesDel licence gate as the
    TP53 code table. In-frame indels now reach the per-gene in silico rules.
  - GALT PM2 exception list (c.404C>T, c.563A>G, c.584T>C, c.855G>T): PM2 not met.
  - LGMD "benign frequency exceptions" (June 2025): checked, the BA1/BS1 exclusions
    already matched the four listed variants.
  - SCID VCEP PM5 point table for nonsense variants (`pm5_ptc.evaluate_scid_pm5`,
    registry `_apply_scid_pm5`).
  - KCNQ1 PM5: residue must be identical in KCNQ1-5
    (`resources/shared/kcnq1_paralog_conservation.tsv`, from the cardiodb paralogue
    annotation alignment the VCEP cites, KCNQ1_alignment.htm; 166 of 676 residues
    conserved; `scripts/build_kcnq1_paralog_conservation.py`); P or LP comparator -> Moderate
    (LP was rejected); both variants SpliceAI < 0.2.
  - TP53 PVS1 per the VCEP flowchart: frameshifts by the PTC codon (a frameshift at
    codon 345 with its stop at 360 is now Moderate, was PVS1), read-through
    frameshift Moderate, per-site splice strengths (c.-29+1/2, c.-28-1/2,
    c.783-1/2 N/A; c.1100+1/2, c.1101-1/2 Moderate).
  - KCNQ1 PVS1 canonical splice per the VCEP decision tree (was PVS1 for all):
    in-frame exons 6-9 Strong; exons 11-15 (frameshift without NMD) and 16 Moderate.
  - GATM PVS1 (Appendix 1 tree): NMD-escape truncations before Cys407 Strong (were
    Moderate by the 10% rule from codon 381); canonical splice exon 1 / 8 Moderate,
    5 / 6 / 9 Strong (were PVS1).
  - IDUA PVS1 (decision tree 05/17/2024): truncations placed by the PTC codon, NMD-
    escaping frameshifts altering >10% of the protein Strong, initiation codon PVS1
    (was the generic Moderate), exon 14 acceptor Moderate.
  - RPGR PVS1 (decision tree 7/30/2024): truncations at codons 1133-1152 Moderate
    (were PVS1).
  - InSiGHT MMR PVS1 (MLH1/MSH2/MSH6/PMS2 decision tree, v2.0.0): truncations placed
    by the PTC codon (a frameshift is no longer PVS1 just because it starts before the
    cutoff); canonical splice by the skipped exon (was PVS1 for all): in-frame skips
    (MLH1 exons 3/16-19, MSH2 3/4/5/12/16, MSH6 7, PMS2 3/6/10/12/15) Strong,
    frameshift skips without NMD (MSH2 15, MSH6 9/10, PMS2 14) Moderate; initiation
    codon MLH1 PVS1 and MSH2 N/A (were the generic Moderate); the last-base G>non-G
    PVS1_Strong rule now also for MSH2, MSH6 and PMS2.
  - BRCA1 / BRCA2 initiation codon → PVS1 (ENIGMA Specifications Table 4 V1.2 "E2
    PVS1 START codon"; Appendix D Figures 3 / 5, "upgraded from Moderate"); was the
    generic PVS1_Moderate.
  - BRCA1 / BRCA2 canonical splice (±1,2 substitutions) per ENIGMA Specifications
    Table 4 (`resources/shared/enigma_pvs1_splice_sites.tsv`, 575 substitutions): e.g.
    BRCA1 c.301+1/2, c.442-1/2, c.4097-1/2, c.4186-1/2, c.4358-1/2 Supporting;
    c.671-1/2, c.4096+1/2 Moderate; exons 8(9)/9(10), the 5'UTR intron and
    c.5193+2T>C N/A; BRCA2 c.8331+1/2 Strong, c.68-1/2, c.8488-1/2, c.9118-1G>A,
    c.9257-1/2 Supporting, exons 4/6/7/10/12 sites, c.7976+2C>T and c.8953+2T>C N/A
    (were the generic tree). Codes marked "(RNA)" in Table 4 are noted in the
    evidence. Substitutions not in the table (and indels) keep the generic tree.
  - GAMT and VHL PVS1 match their trees (no change).
- **PS1 / PM5 strengths that depend on the number of P / LP comparators**
  (`criteria/comparator_tiers.py`; points per distinct comparator, quoted from the
  CSpecs). PM5: MYOC (Glaucoma VCEP: Strong 2P / 1P+2LP / 4LP, Moderate 1P / 2LP,
  Supporting 1LP), ACADVL (VCEP PM5 table: LP 0.5, P 1.0; Strong >= 2, Moderate >= 1,
  Supporting 0.5), LGMD genes DYSF, CAPN3, ANO5, SGCA/B/G/D (Strong 2P / 3LP, Moderate
  1P / 2LP, Supporting 1LP), VWF (Moderate 1P / 2LP, Supporting 1LP; F8/F9 moved here
  from `pm5_conditions.TWO_LP_MODERATE`) and the RASopathy genes (LP counted like P:
  one comparator -> Moderate; the VCEP's Strong, >=2 changes observed in >=5 probands,
  is capped at Moderate with a note in the evidence because the proband count is not
  available; previously LP-only comparators gave no PM5 and >=2 Pathogenic gave
  Strong). PS1: LGMD genes, F8, F9 and ACADVL give Strong for 1 P or 2 LP distinct
  comparators (2 LP gave Moderate).
- **PM5 for ACVRL1 / ENG (HHT VCEP GN135/136).** One distinct same-codon LP/P missense
  comparator now gives PM5_Moderate (it was not met); two or more still give
  PM5_Strong. LP comparators count like Pathogenic. The VCEP caveat on splicing
  ("Beware of changes that impact splicing") is added to the PM5 evidence when the
  candidate (or, with the SpliceAI files, a comparator) reaches the gene's PP3 splice
  cutoff, or when the candidate has no splice prediction; it does not exclude PM5.
- **`somatic` / `somatic-explain` evidence options aligned with `classify` / `explain`.**
  `--supplement` (and `--evidence` in `somatic-explain`) now take the ACMG curator
  evidence of `classify --supplement` / `explain --evidence` and apply to the germline
  classification. The somatic (OVS1..SBP2) evidence moved to `--somatic-supplement` and
  `--somatic-evidence`. A somatic TSV passed to `--supplement` (or an ACMG TSV to
  `--somatic-supplement`, or a somatic code to `--evidence`) is rejected with a pointer
  to the right option. `run_somatic_pipeline(supplement_path=...)` is now the ACMG TSV;
  the somatic one is `somatic_supplement_path`.
- **VCF sample fields in the output.** `read_vcf` keeps, for each ALT allele, the samples
  whose GT carries it with depth (FORMAT/DP, else the sum of AD), the ALT read count
  (AD[alt], else FORMAT/AO) and VAF (AD[alt] / sum(AD), else FORMAT/AF, else count /
  depth); a multi-allelic genotype such as `1/2` is reported for both alleles with the
  allele's own count and VAF. The `classify` and `somatic` TSVs have one row per carrier
  sample (`sample`, `depth`, `allele_count`, `vaf` after `filter`; the genotype itself is
  not written); a sites-only VCF or an allele no sample carries gives one row with them
  empty.
- **Values used by the criteria in the output** (`classify` TSV, after the annotation
  columns): `insilico_tool`, `insilico_score`, `pp3_insilico_cutoffs`,
  `bp4_insilico_cutoffs`, `splice_pp3_cutoff`, `splice_bp4_cutoff`, `af_metric`,
  `af_value`, `ba1_cutoff`, `bs1_cutoff`, `pm2_metric`, `pm2_value`, `pm2_cutoff`,
  `gnomad_region_depth`, `phylop`, `phylop_cutoff`. Evaluators record them with
  `CriterionEvaluator.note()`; they are kept on `CriteriaResult.values` (also in the
  JSON output). The reported PP3/BP4 tier tables are checked against the strength
  functions by a test.

- **VCEP classification in the VCF (batch) output.** When the bundled eRepo snapshot has
  a ClinGen VCEP classification of the exact variant, the TSV adds `vcep_classification`,
  `vcep_met_codes`, `vcep_conflict`, `vcep_expert_panel`, `vcep_disease`,
  `vcep_approval_date`, `vcep_erepo_url` and the agreement of each automated class with it
  (`vcep_concordance_2015` / `vcep_concordance_bayesian`: exact / same_direction /
  discordant / vcep_conflict), after `classification_bayesian`. The JSON output carries
  the record as `vcep` (`ClassificationResult.vcep`). Previously only a `VCEP_CLASSIFIED`
  warning was written. Informational; no criterion uses it.
- **Research-use-only MaveDB calibrations (ExCALIBR), opt-in** — `--with-mavedb-research`
  / `ACMG_MAVEDB_RESEARCH_USE=true` on `classify`, `explain`, `somatic`, `somatic-explain`.
  `build_mavedb_functional.py` now also writes RUO calibrations (`ruo=1`, plus
  `cal_title`; `mavedb_scoresets.tsv` gains `research_use_only`); the packaged table is
  rebuilt from the same 2026-06-24 dump (clinical rows unchanged). RUO rows are not even
  loaded unless the option is on. Clinical calibrations always take precedence; RUO
  calibrations are used only for score sets without one, conservatively, with the
  strength from the calibration label capped by the gene rule. For BRCA1/BRCA2 the
  ENIGMA Table 9 stays authoritative and only variants absent from it are evaluated
  with MaveDB, labelled as outside the VCEP specification. A data/shared table built
  before this change (no `ruo` column) falls back to the packaged one with a warning.
  Recorded in the provenance. The MaveDB table's repeated fields are now interned
  (resident memory of the table ~360 → ~220 MB by default; ~530 MB with RUO rows).
- **FuncVEP-CTI as a PP3/BP4 missense predictor** (`--insilico-tool funcvep`):
  precomputed scores from Kayaalp et al. (Nat Genet 2026, Zenodo
  10.5281/zenodo.18432730), with the per-point strengths of the paper's
  supplementary calibration table — PP3 Strong/ThreePoint/Moderate/Supporting at
  CTI ≥ 0.9109 / 0.8583 / 0.8023 / 0.6903 and BP4 at ≤ 0.0174 / 0.0262 / 0.0643 /
  0.1352 (so FuncVEP, unlike ESM1b and AlphaMissense, reaches Strong on the
  benign side). The table's binary Damaging/Neutral cutoff (0.4196) is recorded
  for reference only. FuncVEP rows are per gene, so the row matching the
  evaluated gene is used and genuinely conflicting scores at a shared locus make
  PP3/BP4 abstain. New `funcvep_cti` TSV column. Staged with `setup_data.py
  --with-funcvep [--funcvep-raw PATH]` into
  `data/<assembly>/funcvep/funcvep_cti_<asm>.tsv.gz` (tabix); `--funcvep-raw`
  auto-detects the Zenodo table, a VCF with `CTI=`/`GENE=` in INFO, or an
  already-normalised 6-column TSV. A tabix-indexed VCF is also read directly
  (`funcvep_cti_<asm>.vcf.gz`, or any path given by `--funcvep-path` on
  `classify` / `explain` / `somatic` / `somatic-explain`, or by `ACMG_FUNCVEP_GRCH38` /
  `ACMG_FUNCVEP_GRCH37`), so a file already prepared for VEP `--custom` can be
  reused without a second multi-GB conversion. **PolyForm Strict
  1.0.0 — non-commercial use only and not redistributable**, so it is never the
  default and the file is read only when the tool is explicitly selected; the
  default (ESM1b + OpenSpliceAI) stays commercial-use ready.
- **AMP/ASCO/CAP 2017 tiers (somatic)**: `--tumor-type ONCOTREE_CODE` on `somatic` /
  `somatic-explain` assigns Tier I-IV (Li et al. 2017) from CIViC predictive / diagnostic /
  prognostic evidence and assertions (`civic_clinical.tsv`, built by `--only civic`) and
  ClinVar Somatic Clinical Impact (new SQLite columns; rebuild ClinVar). OncoTree -> Disease
  Ontology mapping bundled (`oncotree_doid.tsv`, `doid_hierarchy.tsv`,
  `scripts/build_tumor_ontology.py`).
- **Somatic oncogenicity (experimental)**: `acmg-classify somatic` / `somatic-explain`
  implement the ClinGen/CGC/VICC oncogenicity SOP (Horak et al. 2022) with
  licence-free data only — NCG 7.1 canonical gene roles plus curated overrides
  (`somatic_gene_roles.tsv`), cancerhotspots.org v2 counts (`cancer_hotspots_v2.tsv`,
  ODbL), CIViC functional evidence / OS2-coded oncogenic assertions for OS2/SBS2
  (CC0, new `setup_data.py` step `civic`), a laboratory-curated OS2/SBS2 table
  (`somatic_functional_curated.tsv`, draft rows for common oncogene hotspots; approved rows
  only), ClinVar somatic-oncogenicity comparators with a different nucleotide change (OS1: ≥ 1 star; OM4: ≥ 2 stars; germline P/LP not used; new ClinVar SQLite columns `oncogenicity` / `onc_review_status` / `onc_stars` — rebuild with `--only clinvar-sqlite --force-clinvar`), gnomAD (OP4/SBS1/SBVS1), HUVar
  PP3/BP4/BP7/PM1 and calibrated functional data (OS2/SBS2). OP2 and any override via
  manual evidence. Builder `scripts/build_somatic_resources.py`. AMP/ASCO/CAP tiers
  are not assigned.
- **PS3/BS3 from calibrated functional assays** (`criteria/functional_assays.py`):
  ENIGMA BRCA1/2 Specifications Table 9 V1.2 (variant-level codes) and MaveDB score
  sets with clinical calibrations (dump 2026-06-24, CC0; primary calibration by
  default, `ACMG_MAVEDB_CALIBRATION=conservative`), strength from the range OddsPath
  per Brnich et al. 2019, per-gene VCEP rules in `functional_evidence_rules.tsv`
  (VCEPs with assay lists / decision trees excluded, e.g. GCK). TP53 uses MaveDB when
  the NCI TP53 Database flowchart is off or lacks the variant. BS3 is now automated
  for these sources. New `setup_data.py` step `mavedb`; builders
  `scripts/build_mavedb_functional.py`, `scripts/build_enigma_table9.py`.
  `ACMG_FUNCTIONAL_ASSAYS=false` restores the previous behaviour.
- **MANE Plus Clinical (reporting)**: VEP now runs with `--mane`, and each
  consequence carries `is_mane_plus_clinical` (recovered by accession from
  `mane_exons.tsv` on GRCh37). The TSV gains `mane_plus_clinical_transcript`,
  `_hgvs_c`, `_hgvs_p`, `_consequence` and `_consequence_differs` after `hgvs_p`,
  the JSON a `mane_plus_clinical` list, and the console report a Plus Clinical
  line. Criteria are still evaluated on MANE Select only (phase 1); evaluation
  on the Plus Clinical transcript is planned separately because several VCEP
  tables (PM1/PM4 hotspots, DYSF comparator rules, REVEL row choice) are keyed
  to MANE Select numbering.
- **MANE Plus Clinical (evaluation)**: each variant in a gene with a Plus Clinical
  transcript is also classified with the criteria evaluated on that transcript
  (`AnnotationData.for_transcript`); the TSV gains
  `mane_plus_clinical_{classification_2015,rules_2015,bayesian_score,classification_bayesian,criteria_changes}`
  and `explain` a `--transcript` option. Consequence, the generic PVS1 tree and the
  isoform ESM1b/REVEL scores (looked up by the orchestrator) follow the evaluated
  transcript; VCEP position rules and ClinVar codon comparisons keep MANE Select
  numbering through `AnnotationData.rule_consequence` (PM1/PS1/PM5 via
  `rule_view()`; position parts of BA1/BS1/BP1/BP3/BP4/PM4/PP3 and the
  gene-specific PVS1 trees). Off with `ACMG_EVALUATE_PLUS_CLINICAL=false`. The
  MANE Select classification is unchanged.
- `setup_data.py` step `mane-summary` (`--force-mane-summary`): downloads the NCBI
  MANE v1.5 summary into `data/shared/` (assembly-independent), validated for the
  `symbol` / `RefSeq_nuc` / `MANE_status` columns and recorded in the data manifest.
  HUVar_app's TransVar service reads it from there.

### Fixed

- **MaveDB class-based clinical calibrations without a class column are no longer
  dropped** (`scripts/build_mavedb_functional.py`). Two primary calibrations ("IGVF Coding
  Variant Focus Group -- Controls: All Variants") assign classes rather than score ranges,
  and their classes cannot be read from the score set's columns: PTEN VAMP-seq
  (urn:mavedb:00000013-a-1; the `abundance_class` column holds 1.0-4.0, not low ... wt-like)
  and NDUFAF6 (urn:mavedb:00000663-a-1; no class column). The build skipped them, so these
  genes had only research-use-only (ExCALIBR) rows. Their per-variant results are now read
  from the dump's VA-Spec file (`va/{urn}.va.ndjson`; only records to which that calibration
  alone contributes; the outcome, e.g. `PS3` = strong or `BS3_supporting`, is matched back to
  the calibration's class). `mavedb_functional.tsv.gz` gains 5,142 rows (PTEN 4,408;
  NDUFAF6 734 genomic SNVs); no existing row changes. By default PTEN low-abundance
  variants now get PS3_Supporting (OddsPath 29.4, capped by GN003; no BS3), and NDUFAF6
  PS3_Moderate (OddsPath 6.0) / BS3_Moderate (0.133).

- **BRCA1 / BRCA2 BP1_Strong was applied to in-frame indels that reach into a clinically
  important functional domain.** The domain test used only the first affected residue
  (VEP `protein_start`), so e.g. a BRCA1 deletion of aa 1386-1392 (into the coiled-coil,
  aa 1391-1424) or an insertion between aa 1390 and 1391 got BP1_Strong. The span
  `protein_start`..`protein_end` (new `ConsequenceInfo.protein_end`) is now tested and
  any overlap excludes BP1; the BayesDel PP3 / BP4 domain test for BRCA1/2 uses the same
  span. BP1 also covers silent changes of the stop codon (VEP `stop_retained_variant`,
  e.g. BRCA1 p.Ter1864=, now read as synonymous) and complex in-frame delins (VEP
  `protein_altering_variant`, new `ConsequenceType.PROTEIN_ALTERING`), which were not
  recognised before.

- **Indels written with padding bases were not normalised, so they missed ClinVar,
  gnomAD and the SpliceAI scores.** All three are looked up by exact CHROM:POS:REF:ALT in
  their normalised (minimal, left-aligned) form, but VCF alleles were used as written.
  A split multi-allelic GATK record such as `GAAA>GAA,G` gives `GAAA>GAA`, which matched
  nothing: the variant was reported absent from gnomAD (PM2 met), without its ClinVar
  record and with "Splice score unavailable" (e.g. CASQ2 c.738-5del, found only when
  entered by HGVS). `read_vcf` now normalises every allele (vt algorithm: right-trim,
  extend left from the genome FASTA, left-trim to one anchor base; a REF that does not
  match the reference is only trimmed), for `classify`, `somatic` and `explain`. The
  existing `left_align_and_trim` was never called and its left shift was wrong; it is
  rewritten on the same algorithm. The output keeps the VCF's own representation in the
  new `input_variant` column (after `variant_id`) with a `NORMALIZED:` warning, and
  `--supplement` rows match either representation.

- `build_mavedb_functional.py --dump DIR` (an extracted dump) kept nothing because
  the score files sorted before `main.json`; `main.json` is now read first.

- **ClinVar (and other tabix) lookups dropped records next to non-ASCII lines.**
  Recent ClinVar releases contain UTF-8 disease names (e.g. "Muir-Torré_syndrome");
  pysam decoded lines as ASCII and the `UnicodeDecodeError` was swallowed by the
  chr-prefix fallback, so every record at a position overlapped by such a line was
  lost (e.g. MLH1 c.2059C>T, ClinVar 90014). Tabix files are now read as UTF-8, and
  the contig is resolved from the index instead of by catching `ValueError`.

### Changed

- **Faster large VCF batches** (no change to any classification):
  - The criteria evaluation runs in worker processes (Linux, `fork`; `--workers` of
    them by default, `--classify-workers N` / `ACMG_CLASSIFY_WORKERS` to set,
    `1` = single process as before). The first record of each gene is evaluated in the
    parent first so the reference tables are loaded once and shared copy-on-write;
    results are returned in input order and are identical to the single-process path
    (tested). Small batches (< 200 variants), `--profile` runs and the automatic setting
    inside a Celery prefork worker (HUVar_app jobs) stay in one process. If a worker is
    killed (e.g. out of memory) the remaining variants are finished in-process.
  - The gnomAD coverage lookup of the ENIGMA BRCA1/2 PM2 depth gate opened a DuckDB
    connection per variant; it now keeps one per thread/process and memoises results.
    ClinVar SQLite lookups no longer `stat()` the database on every query (only positive
    answers cached), and the per-codon / per-amino-acid comparator queries of PS1/PM5
    are memoised per (gene, codon) — a saturation batch asks the same question for
    every SNV of a codon.
  - VEP: `vep_batch_size` default 500 → 5000 (a 53k-variant batch started VEP ~107
    times, each reloading the cache), and when a batch has several chunks up to
    `workers // 8` VEP processes run at once (`ACMG_VEP_PROCESSES`), each with
    `--fork workers // processes`, on evenly sized chunks.
  - OpenSpliceAI inference and the gnomAD batch fetch run on a helper thread while VEP
    runs (they do not need its output), so a large batch waits for the longer of VEP
    and OpenSpliceAI instead of their sum (`ACMG_OVERLAP_PRECOMPUTE=false` restores the
    sequential order).
  - `classify --profile` also prints the criteria-evaluation time per evaluator.
  - **PS1 splice-site lookups used the wrong index.** The position-anchored ClinVar
    queries (same splice site, ±1,2 dinucleotide partner, P/LP window) also filter on
    the gene, and SQLite chose the gene_symbol index — scanning every ClinVar row of
    the gene (~70 ms per query for BRCA2; 93% of the classification time of a BRCA
    saturation batch) instead of the (chrom, pos) index (~0.01 ms). The gene filter is
    now written `+gene_symbol` so the position index is used; results are unchanged.
  - Database handles that must not cross `fork()` (ClinVar SQLite, coverage DuckDB,
    phyloP bigWig, PVS1 reference FASTA) are re-opened per process.

- **PP3 for missense variants: the splice prediction takes precedence.** When
  OpenSpliceAI / SpliceAI reaches the gene's cutoff (default ≥ 0.20), PP3 is
  Supporting from the splice prediction even if the protein-level predictor gives a
  stronger call; the protein-level call stays in the evidence text ("splice prediction
  takes precedence over the protein-level call"). Previously the stronger of the two was
  used. Matches the ENIGMA BRCA1/2 flowchart and the BP4 side. `ACMG_PP3_MISSENSE_PRIORITY=
  strongest` restores the previous rule; recorded in the provenance (`run_options`).
  README: SpliceAI-based PP3 is Supporting (as implemented), not Moderate.
- **PM2 for the InSiGHT MMR genes (MLH1, MSH2, MSH6, PMS2) uses the overall gnomAD
  allele frequency** (`pm2_basis=global`), as worded in GN115/GN137/GN138/GN139
  ("allele frequency <0.00002 ... in gnomAD v4 dataset"), instead of the GrpMax
  point AF. Agreement with the eRepo PM2 calls for these genes rises from 34/37 to
  36/37 with no additional PM2 assignments. `build_disease_thresholds.py` emits
  `global` for this wording.

### Added (Genome Medicine revision)

- `benchmark/`: scripts used for the analyses in the manuscript (eRepo benchmark,
  agreement with the eRepo classifications, rule calibrations, resource measurements,
  figures), and the benchmark input VCFs `inputs/erepo_hg38_may_2026.vcf` / `inputs/erepo_hg19_may_2026.vcf`.

### Changed (Genome Medicine revision)

- **Expert-panel criteria only with curated evidence**: PS3, PS4, PP1 and BS2 applied
  by a ClinGen expert panel to the variant itself in ClinVar (>=3 stars) are curated
  evidence and are now imported only when curated evidence is in use for the run
  (`classify --supplement`, `explain --evidence`/`--supplement`; new
  `Config.curated_evidence`, set automatically and recorded in the provenance).
  Without curated evidence the classification is purely automated (previously the
  expert-panel record was read unless `--exclude-self-expert-panel` was given).
  The benchmark and CGP results are unchanged: their automated-only runs already
  used `--exclude-self-expert-panel`, and all runs with curated evidence used
  `--supplement`.
- **PVS1/PP3, splice annotations that are not canonical**: VEP calls a variant
  splice_donor/acceptor_variant from the left-aligned VCF allele, so a deletion in
  a repeat can be annotated as canonical although its HGVS (3') change lies beyond
  +/-2 (e.g. LZTR1 c.651+10_651+46del, APC c.531+5_531+8del). Such purely intronic
  variants no longer receive PVS1; their splicing effect is evaluated under PP3.
- **PVS1, canonical splice sites**: for canonical +/-1,2 splice donor/acceptor
  variants, splicing disruption is now presumed, as in the ClinGen SVI PVS1
  decision tree, and the splice-predictor score is reported for reference only.
  Previously a score below 0.20 down-graded PVS1 to Strong/Moderate; with the
  default 80-nt OpenSpliceAI model this affected about a third of canonical sites
  in the eRepo benchmark (e.g. RB1 c.381-1G>A, OpenSpliceAI 0.06 -> PVS1_Moderate;
  SpliceAI 1.00). VCEP-specific PVS1 splice rules still take precedence.
- **PVS1, PALB2 C-terminal truncations**: the PALB2 VCEP boundary is now judged by
  the position of the (new) stop codon rather than the first residue a frameshift
  alters. A PTC upstream of His1184 remains PVS1; a PTC after Tyr1183, including
  frameshifts reading through the native stop (C-terminal extension), is
  PVS1_Strong, as in the VCEP pilot c.3543del (p.Phe1181LeufsTer10). In the eRepo
  benchmark this changes c.3543del and c.3510del (both VCEP PVS1_Strong, VUS).
- **PVS1, alternative-transcript rescue**: only MANE/canonical protein-coding
  transcripts of the gene under evaluation are considered. VEP also reports
  transcripts of neighbouring genes within 5 kb (upstream/downstream_gene_variant,
  e.g. RB1-DT and LPAR6 for RB1), which had been counted as rescuing transcripts
  and down-graded PVS1 from Very Strong to Strong for NMD-predicted null variants
  (85 eRepo variants, e.g. ITGB3, CAPN3, LDLR; RB1, STK11, MEN1 in the CGP cohort).
- **BA1/BS1 without FAF95**: when gnomAD provides no FAF95 (a single observation in
  the grpmax group), BA1 and BS1 are no longer established from the point popmax AF
  (unless the VCEP defines the cutoff on the point AF or the male AF). The VCEP
  frequency rules are stated on FAF95 in populations with more than one
  observation; the fallback had produced 11 BA1/BS1 calls in the eRepo benchmark,
  none applied by the VCEP.
- **BA1/BS1 exclusion variants** for the Congenital Myopathies specifications:
  RYR1 AD (c.14524G>A, c.325C>T), RYR1 AR (c.6721C>T, c.10348-6C>G) and ACTA1 AR
  BA1 (c.541del, c.121C>T; also in the merged ACTA1 row).
- **PM2, Malignant Hyperthermia Susceptibility specification (RYR1, `--cspec
  RYR1=malignant_hyperthermia`)**: PM2 is no longer applied ("Not Applicable: PM2 is
  not used alone", GN012; the VCEP applied PM2 to none of its eRepo variants).
  `pm2_threshold = not_applicable` is now supported in `disease_prevalence*.tsv`.
- **REVEL, MANE row selection**: REVEL v1.3 lists one row per transcript-specific
  amino-acid change, and the same SNV can score very differently across
  transcripts (IDUA c.530T>G: F>C 0.961 on MANE vs S>A 0.400; FBN1 c.7016G>A:
  C>Y 0.973 vs A>T 0.209). `scripts/setup_data.py` now keeps aaref, aaalt and the
  Ensembl transcript IDs (8-column REVEL file), and `revel_db` picks the row of the
  MANE Select ENST, else the row matching the MANE amino-acid change, else the
  highest score. Previously the transcript columns were dropped and the first
  matching row was used. **The REVEL file must be rebuilt** (`setup_data.py
  --with-revel`; an existing 5-column file is renamed `*.5col.tsv.gz` and rebuilt);
  a legacy file still works with the old first-row behaviour.
- **PP3 / BP4, VCEP scope** (`pp3_scope`, new column in `disease_prevalence.tsv`;
  `bp4_scope` extended): the SCID VCEP genes (ADA, DCLRE1C, IL2RG, IL7R, JAK3, RAG1,
  RAG2) no longer receive PP3 for missense variants ("Do not apply to missense
  variants"; PP3 only for synonymous/intronic splice impact) and BP4 is not applied
  for ADA and RAG2 (as already for the other SCID genes); APC, PALB2 and CDH1 no
  longer use a protein-level predictor for missense PP3 (splice prediction only);
  the PIK3/mTOR GOF panel (AKT3, MTOR, PIK3CA, PIK3R2) no longer receives PP3, and
  APC and that panel no longer receive missense BP4. Previously these genes fell
  back to the genome-wide REVEL/AlphaMissense calibration.
- **PVS1, generic SVI tree — NMD escape**: when the truncated/altered region has no
  annotated functional domain ("role of region unknown"), the SVI protein-length
  branch now applies: >10% of the protein altered (counted from the first changed
  residue) → PVS1_Strong, ≤10% → PVS1_Moderate. Previously PVS1 was withheld.
- **PVS1, VCEP-specific rules**: ENIGMA BRCA1/BRCA2 Specifications Table 4 for PTC
  variants (by the PTC codon: BRCA1 exons 8(9)–9(10) and PTC > p.L1854 N/A; BRCA2
  PTC > p.E3309 N/A; otherwise PVS1); ITGA2B transmembrane domain (p.994–1019)
  as the critical region for NMD-escaping truncations (Strong; beyond it the 10%
  rule); GCK stop-loss variants → PVS1 (exon 10 critical, stop-loss reported in
  MODY); frameshifts reading through the stop codon → PVS1 for MECP2, TCF4, CDKL5
  and UBE3A, PVS1_Moderate for SLC9A6.
- **PP3, splice predictions** (Walker 2023): SpliceAI / OpenSpliceAI >= cutoff now
  gives PP3_Supporting (was Moderate for SpliceAI), with VCEP gene-specific cutoffs
  (>= 0.5: ABCD1, ACADVL, ACTA1, ANO5, CAPN3, DNM2, DYSF, MTM1, NEB, RYR1, SGCA/B/D/G,
  SERPINC1, VWF, GP1BA/GP1BB/GP9; > 0.5: GAA, PAH; >= 0.38: RUNX1; > 0.3: HBB, HBA2).
  For missense variants PP3 is the stronger of the protein-level predictor and the
  splice prediction (the splice route no longer pre-empts a stronger REVEL /
  ESM1b / AlphaMissense call).
- **PM2, Monogenic Diabetes VCEP (GCK / HNF1A / HNF4A)**: when gnomAD cannot compute
  the GrpMax FAF (too few copies), PM2_Supporting follows the MDEP copy rule (<= 2
  copies in NFE, <= 1 copy in any other group) instead of the point AF.
- **PM2, Hearing Loss VCEP**: autosomal recessive genes (USH2A, GJB2, SLC26A4, CDH23,
  MYO7A) use the recessive cutoff 0.00007 (the multi-gene spec has no per-gene MOI,
  so the dominant 0.00002 was used).
- **PM5, VCEP conditions** (`criteria/pm5_conditions.py`): splicing must be ruled out
  for the candidate and/or the comparator (gene-specific SpliceAI cutoffs; GUCY2D
  same score band; RPE65 within 0.1; comparator scores from the precomputed SpliceAI
  files), PP3 required (MLH1, MSH2, MSH6, PMS2, RPGR, RS1), REVEL > 0.7 (DYSF), two
  likely-pathogenic comparators = Moderate (F8, F9), MDEP Grantham downgrade to
  PM5_Supporting (GCK, HNF1A, HNF4A), and the SCN1A/2A/3A/8A paralogue route
  (PM5_Supporting for > 1 non-identical P/LP change at the analogous residue).
- **PM5, CDH1 canonical splice variants**: PM5_Supporting when PVS1 is met at Strong
  or higher (HDGC VCEP v3.1).
- **PM4, MYOC** (Glaucoma VCEP v2.1): truncating variants in the olfactomedin domain
  (p.246-502) get PM4 by the share of the protein involved (> 10% Moderate,
  <= 10% Supporting); small in-frame changes there are PM4_Supporting.
- **PM1, HNF1A promoter**: PM1_Supporting for the transcription-factor binding sites
  c.-187 to -195, c.-209 to -227, c.-238 to -259 and c.-276 to -288 (MDEP v3.1).
- **PVS1, VCEP "G to non-G at the last exon nucleotide" rules** (`pvs1/last_nt.py`),
  applied to exonic changes VEP calls missense / synonymous: ATM (HBOP v1.6; intron
  +1..+6 not `gtrrgt`) → the canonical donor weight one level down (PVS1_Strong;
  PVS1_Moderate for in-frame HEAT-repeat exons); MLH1 (InSiGHT; intron not GTRRGT)
  → PVS1_Strong; CDH1 (v3.1) → PVS1_Moderate. The intronic sequence is read from
  the reference FASTA (`genome_fasta`); without it the rule applies and the
  evidence notes that the intron was not checked.
- **PVS1, RUNX1 canonical splice sites**: strength per intron donor/acceptor from the
  Myeloid Malignancy VCEP "Summary of splicing effects" table (c.58/c.59/c.97/c.98
  isoform-c-only sites → N/A; c.351/c.352/c.508 → PVS1; c.509, c.613, c.614, c.805,
  c.806, c.967, c.968 → PVS1_Strong). Previously every canonical site was PVS1.
- **PS1 for splicing = ClinGen SVI Walker et al. 2023 Table 2**: the strength now
  depends on the variant position and its baseline code — outside ±1,2 (needs PP3):
  same-nucleotide comparator P → PS1, LP → PS1_Moderate; at ±1,2 with PVS1: comparator
  in the same ±1,2 dinucleotide P → PS1_Supporting, LP → not applicable; with
  PVS1_Strong/Moderate/Supporting: P → PS1, LP → not applicable; canonical without PVS1
  → not applicable (`registry.apply_ps1_splice_table2`). Previously every same-position
  comparator gave PS1 (P) / PS1_Moderate (LP) regardless of PVS1/PP3. Comparators at the
  other base of the same ±1,2 dinucleotide are now used
  (`clinvar_sqlite.query_splice_dinucleotide_partner`); comparators elsewhere in the
  splice motif are not. Synonymous variants are evaluated for splice PS1 with
  comparators that have no protein change.
- **PS1, BMPR2 splice-motif rule** (GN125 v2.0.0; `criteria/ps1_splice_motif.py`): a
  variant outside ±1,2 in the same donor motif (last 3 exonic bases, +3..+6) or acceptor
  motif (first exonic base, −20..−3) as a ClinVar P / LP variant → PS1_Moderate /
  PS1_Supporting (no PP3 requirement; exonic variants and comparators only when
  synonymous / without protein change; motif positions from the MANE exon structure;
  `clinvar_sqlite.query_plp_window`).
- **PS1 for splicing, VCEP-specific rules take precedence over Walker Table 2**: 29
  genes whose VCEP specifies its own splice PS1 rule (ABCD1; SCID: ADA, DCLRE1C, IL7R,
  JAK3, RAG1, RAG2; Hearing Loss: CDH23, COCH, GJB2, KCNQ4, MYO15A, MYO6, MYO7A, OTOF,
  SLC26A4, TECTA, USH2A; ENIGMA BRCA1/2; HBOP ATM/PALB2; InSiGHT MMR; APC, PTEN, DICER1)
  keep the same-nucleotide comparator at the comparator's strength (P → PS1, LP →
  PS1_Moderate); Table 2 and the ±1,2-dinucleotide comparator apply to the 36 genes
  whose specification cites Walker et al. 2023 (`ps1.PS1_SPLICE_VCEP_RULE`).
- **PS1 splice extension removed for missense-only specifications**: FBN1, LDLR, PIK3CD
  and KCNQ1 mention splicing only as a caveat (`ps1_splice` blank;
  `build_disease_thresholds._PS1_CAVEAT_SENT`).
- **VCEP-classified PS1/PM5 comparators** (`vcep_comparator_rules.tsv`, builder patterns
  extended): LDLR, DICER1 (Pathogenic comparators only — new `pathogenic_only` column),
  RPE65, GUCY2D, AIPL1, RPGR, RS1 (PM5: comparator assessed independently of PM5), KCNQ1
  PS1 (comparator classified without PS1), GP1BA PS1, GP1BB/GP9 PM5. GATM is not
  restricted ("determine its pathogenicity using these specifications").

- **eRepo manual-evidence supplement**: 8 more RNA-based PVS1 calls whose eRepo
  summaries cite RT-PCR / exon-trapping data without a "PVS1 (RNA)" label (GAA ×6,
  ITGA2B c.2828C>T, RPGR c.1245+3A>G); 157 PVS1 (RNA) rows per assembly.
- **PM1 regions re-checked against every VCEP CSpec text** (`pm1_hotspots.tsv`,
  `scripts/build_pm1_hotspots.py` `_CURATED`). Fixed: MECP2 (VCEP numbering is
  NM_004992 e2; MANE NM_001110792 e1 is +12 → MBD 102-174, TRD 314-318), UBE3A
  (catalytic Cys820 of the 852-aa isoform = 840 on MANE NM_130839), F9 Moderate
  (exons 3-5, p.85-174, was missing), BRAF (exon 6 p.238-287 and exon 11
  p.439-478 added), RAF1 (exon 14 p.473-512 and exon 17 p.602-648 added),
  DICER1 Supporting (RNase IIIb range 1682-1846, was two residues), GUCY2D
  Supporting (p.873-951, was missing), ACADVL (VCEP table ranges 1-40, 214-223,
  249-251, 381-382, 481-516 and p.562 added), RPE65 (Ala107-Gly125 range, was two
  residues), ENG (spurious 350-382 range removed; C350/C363/C382 as residues),
  HNF4A Supporting (37-113; 33-36 removed), TNNT2 (89-189 on MANE only), GP1BB
  (Cys147 added), PTPN11 (AA 4 added), F8 Moderate (Ser2283 excluded), RYR1 (MHS
  VCEP N-terminal 1-552 / central 2101-2458 Moderate, Supporting with PS1/PM5;
  C-terminal 4631-4991 Supporting; pore 4800-4950 Moderate).
- **PM1, VCEP external tables**: TP53 PM1 from cancerhotspots.org per amino-acid
  change (≥10 samples → Moderate, 2-9 → Supporting; export in
  `resources/clingen/cancerhotspots_TP53.tsv`, one `alt_aa`-restricted row per
  residue) in addition to the six VCEP codons. VHL from the VCEP "Germline and
  Somatic Hotspots" table: germline hotspots (Stebbins; Chiorean 2022; the
  struck-through somatic residues S65/N78/S80/P86/W88/Y112/W117/R161/C162 used as
  germline, W88 added) Moderate for any missense; the remaining somatic hotspots
  (S68, V74, L89, S111, G114, H115, D121, L135, I151, L158, L169) by
  cancerhotspots.org count of the same amino-acid change
  (`resources/clingen/cancerhotspots_VHL.tsv`): ≥10 → Moderate (none reaches
  10), observed <10 → Supporting, changes not observed → no PM1. SCN1A/2A/3A/8A (PM1 Table v2.20241205) and
  AKT3/MTOR/PIK3CA/PIK3R2 (Brain Malformations Table 4) verified unchanged.
- **PM1 VCEP caveats**: LDLR and KCNQ1 PM1 require PM2; RAG1/RAG2/IL7R PM1 not
  with BA1/BS1/BS2; PAH PM1 not with PP3_Strong; RYR1 Moderate→Supporting with
  PS1/PM5 (`PM1_DOWNGRADE_WITH`); FBN1 PM1_Strong suppresses PS1/PM5
  (`PM1_STRONG_EXCLUDES`); FBN1 N>S and G>A substitutions do not receive PM1
  (`PM1_TOLERATED_SUBSTITUTIONS`).
- **PM5 for protein-truncating variants (PM5_PTC)** (`criteria/pm5_ptc.py`):
  nonsense/frameshift variants receive PM5 where the VCEP specifies it —
  RUNX1 (variant downstream of c.98 of NM_001754.4, SpliceAI ≤ 0.20, not with
  PM1), CDH1 (predicted NMD, or PTC upstream of p.Glu836Ter — the most 3'
  truncating variant the CDH1 VCEP classified Pathogenic in the eRepo), ATM (PTC upstream of p.Arg3047) and PALB2 (PTC
  upstream of p.Tyr1183) at Supporting; BRCA1/BRCA2 by the exon containing the
  termination codon, from ENIGMA Specifications Table 4 V1.2 (Strong / Moderate /
  Supporting / not applicable, last-exon codon cutoffs p.1854 / p.3309), applied
  only when PVS1 is met. The PTC is the new stop codon for frameshifts. Splice
  variants (ATM/PALB2 need RNA evidence) and the SCID VCEP point system are not
  automated. `ACMG_PM5_PTC=false` restores missense-only PM5.
- **2015 classifier = Richards et al. 2015 Table 5 as written**: 1 BS + 1 BP is now
  Likely benign (was Benign); a single BS alone is VUS (was Likely benign); when a
  pathogenic and a benign rule are both met the result is VUS (pathogenic rules
  previously took precedence). BA1 still always gives Benign.
- **Bayesian classifier, BA1**: BA1 no longer overrides the point sum; it contributes
  −8 points and the class follows the final score (BA1 alone is still Benign).
- **BA1/BS1 variant exceptions**: new `ba1_exclude` column, and `bs1_exclude` now
  accepts MANE `c.` changes as well as `p.` changes. The LGMD VCEP "BS1 exception"
  alleles (DYSF c.2697+1G>A = NM_003494.3:c.2643+1G>A, ANO5 c.191dup, CAPN3
  c.1746-20C>G and c.2120A>G) receive neither BA1 nor BS1.
- **BP4 VCEP scope**: new `bp4_scope` (`not_applicable` DCLRE1C/IL2RG/IL7R/JAK3/RAG1;
  `splice_only` CDH1/PALB2; `missense_only` HRAS/KRAS/SOS1; `no_synonymous` PAH),
  `bp4_missense_splice_max` (GP9 SpliceAI = 0, also for synonymous/intronic via
  `bp4_splice_cutoff` 0; RUNX1 missense SpliceAI ≤ 0.20) and `bp4_exclude_c`
  (PTEN intron 1 donor/acceptor). BMPR2 BP4 now requires all three of CADD ≤ 22.7,
  AlphaMissense ≤ 0.169 and REVEL ≤ 0.29 (was 2 of 3).
- **BP4, all genes**: splice-prediction BP4 is no longer applied to variants in
  introns 5' of the coding start (5'UTR introns, `c.-N+M` / `c.-N-M`; e.g. GAA
  c.-32-13T>G).
- **PVS1**: applied only when LoF is an established mechanism (VCEP, ClinGen
  haploinsufficiency score 3, or null variants ≥20% of the gene's ≥5 ClinVar
  P/LP variants — `ACMG_PVS1_MIN_NULL_FRACTION` / `ACMG_PVS1_MIN_PLP`; replaces
  the earlier ≥3-null count, selected against the VCEP PVS1 decisions and HI
  scores, Reviewer 2); LOEUF is shown for reference only. NMD is predicted from the PTC position and the MANE v1.5
  exon structure (50-nt rule). The ClinVar-count Moderate caps were removed.
- **PVS1 and gene-disease validity** (ClinGen SVI PVS1 Table 1): for genes
  without a VCEP specification, PVS1 is decreased by two levels (Very Strong →
  Moderate) unless the ClinGen gene-disease validity is Definitive or Strong
  (Moderate, weaker or not curated); `ACMG_PVS1_GDV_DOWNGRADE`.
- **PM4 not with PVS1** at any strength for all genes (SVI PVS1 recommendation).
- **Gene-disease validity**: P/LP capped at VUS when all ClinGen curations for
  the gene are Limited or weaker; uncurated genes are flagged.
- **PS3** text mining counts distinct cited PMIDs and is capped at Supporting;
  **PS4** and **PP1** are applied only from curated sources (supplement or
  ClinVar expert-panel criteria); evidence text names the source.
- **BS2**: gnomAD-based BS2 only for genes whose VCEP applies BS2 with
  population data (VCEP counts, genotypes, sex restriction and strength tiers).
  Genes without a VCEP specification no longer receive gnomAD-based BS2 by any
  route (homozygotes, hemizygotes or carriers): penetrance and age of onset
  cannot be judged automatically, and healthy carriers of adult-onset or
  incompletely penetrant disorders are expected in gnomAD. For them, as for
  genes whose VCEP bars population data, BS2 comes from curated evidence or a
  ClinVar expert-panel (>=3-star) assertion. `ACMG_BS2_AD_MAX_LOEUF` (the
  interim LOEUF gate) was removed and is ignored.
- **BS2 VCEP rules checked against the CSpec text**: ADA (≥3 homozygotes Strong,
  ≥1 Supporting); ETHE1, POLG, SLC19A3, GAMT and SCN1B (≥1 homozygote, "observed
  in a healthy individual"); MTM1 (≥1 hemizygous male or ≥1 homozygous female; new
  `bs2_xl_hom` column); GALT (GALT activity confirmation) and COCH/KCNQ4 (internal
  cohort) set to not applicable. 23 genes now use gnomAD-based BS2, all with
  VCEP-stated thresholds.
- **Input variant types** (Reviewer 1): symbolic CNV/SV alleles, breakends and
  `*` are skipped with the reason in `<output>.not_annotated.tsv`; `explain`
  rejects them; indels > 50 bp are classified with a `LARGE_INDEL` warning.
- **Gene-disease validity cap**: genes with an implemented VCEP specification
  are exempt (`GENE_VALIDITY_NOTE` instead), because their ClinGen curations may
  concern other diseases (PIK3CA, POLG were wrongly capped).
- **PS4 vs PM3**: for genes without a VCEP specification, PS4 is suppressed when
  PM3 is met, with the reason in the PS4 evidence.
- **PS1/PM5 comparators** must have ClinVar review status ≥2 stars by default
  (`ACMG_PS1_MIN_STARS` / `ACMG_PM5_MIN_STARS`; 1 restores the previous policy);
  recorded in the provenance. On the eRepo benchmark with curated evidence this
  raised PS1 F1 0.311→0.384 and PM5 0.470→0.505 and the exact five-tier
  agreement by 0.5–0.8 points (Reviewer 1).
- **`--cspec GENE=CSPEC_ID`** (classify / explain): evaluate RYR1, ACTA1 or VWF
  under one of their disease-specific ClinGen specifications, as in HUVar_app
  (Reviewer 2); default remains the conservative merged specification.
- **TP53 PS3/BS3** from the VCEP functional flowchart on systematic assay data
  (`resources/shared/tp53_functional.tsv`, built by
  `scripts/build_tp53_functional.py` from the NCI TP53 Database R21: Kato 2003,
  Giacomelli 2018, Kotler 2018, Kawaguchi 2005), with the VCEP caveats (no
  SpliceAI-based PP3; PVS1). Priority: supplement > ClinVar expert panel > TP53
  assay data > text mining. **Opt-in** (`--with-tp53-functional`,
  `ACMG_USE_TP53_FUNCTIONAL`): the database terms prohibit monetization, so the
  default stays commercial-use ready; attribution added to NOTICE and README. Matches the TP53 VCEP PS3/BS3 calls for 160 of 172
  eRepo variants.
- **eRepo supplement**: BS2 added for genes whose VCEP bars gnomAD-based BS2
  (`bs2 = not_applicable`; 586 GRCh38 rows), so internal-cohort BS2 no longer
  depends on reading the ClinVar expert-panel record.
- **Expert-panel criterion import (PS3/PS4/PP1/BS2)** now reads only the
  expert-panel SCVs (not other submitters' comments on the same variant) and
  applies clause-level negation ("cannot be applied", "below the threshold",
  "not assessed", "insufficient to apply", …). The previous rule imported PS4/PP1
  that the VCEP had explicitly not applied. Requires rebuilding the ClinVar
  SQLite (`setup_data.py --only clinvar-sqlite`).
- **PM1**: the ClinVar hotspot heuristic for genes without a VCEP definition has
  been **removed** (PM1 from curated evidence only); calibrated against the
  VCEP-defined regions it reached a residue-level F1 of ~0.3.
  `ACMG_PM1_HEURISTIC`, `ACMG_PM1_WINDOW` and `ACMG_PM1_MIN_PATH_VARIANTS` are
  ignored, and the provenance no longer records them.
  IL2RG PM1 requires PM2 and no BA1/BS1/BS2 (`PM1_CO_REQUIREMENTS`).
- **PM1**: VCEP definitions added for genes of multi-gene specifications that the
  CSpec miner skipped — Hearing Loss (PM1 only for the KCNQ4 pore region; the
  other 10 genes not applicable), Brain Malformations (MTOR, AKT3, PIK3CA,
  PIK3R2 domains, Supporting), IL2RG (PM1_Strong residues; transmembrane 263-283 only when a
  charged/polar residue is introduced, new `alt_aa` column), HBA2 (AHSP-binding
  residues) and HBB (non-coding only → not applicable to missense).
- **PP2** fallback thresholds re-derived against the VCEP PP2 decisions
  (131 genes, gene-level train/test split): ≥5 P/LP missense (was 10) and a
  Z-branch benign ceiling of 30% (was 15%).
- **BS2 / PAH**: the gnomAD homozygote route is withheld for PAH (GN006 requires
  homozygosity "in a healthy adult", i.e. a normal phenylalanine level, which
  gnomAD cannot establish); BS2 for PAH comes only from curated sources.
- **PS1/PM5**: VCEP-classified comparators where the VCEP requires them
  (`vcep_comparator_rules.tsv`, eRepo snapshot 2026-05-28).
- **PM1** fallback counts only other P/LP missense; **PP2** fallback adds gnomAD
  missense meeting the gene's BS1 threshold to the benign side
  (`pp2_gene_stats.tsv`); both configurable.
- **PP3/BP4**: note when the gene's VCEP predictor is not active in the run.
- Only **Released** ClinGen specifications are used; the criteria provenance
  table (S1) reports `cspecStatus`.
- Supplement rows from the user take priority over eRepo rows.

### Added

- Data provenance: `data_manifest.json` written by `setup_data.py`,
  `<output>.provenance.json` per run, data versions in `acmg-classify status`.
- `setup_data.py --force-clingen` (ClinGen dosage / gene-validity tables).
- `--exclude-self-expert-panel` (benchmark mode).
- ClinVar SQLite columns `functional_pmids` and `ep_criteria` (rebuild the
  SQLite with `--only clinvar-sqlite` after moving the old file aside).

### Performance

- **Batched, connection-reuse annotation.** The per-variant annotation path was
  reworked to remove the per-variant database setup that dominated wall-time at
  scale (~300k-variant VCFs), especially on network-mounted data. Output is
  byte-identical to the previous per-variant path (covered by new equivalence
  tests):
  - **gnomAD** stats are fetched for the whole batch in a single DuckDB JOIN up
    front (`GnomadDB.precompute()` → `cached()`), replacing a per-variant DuckDB
    connection + query in `_annotate_one`.
  - **Tabix-backed readers** (ClinVar VCF, AlphaMissense, REVEL, RepeatMasker,
    and the opt-in BayesDel / CADD) reuse a persistent thread-local
    `pysam.TabixFile` handle across the batch instead of opening the file per
    variant. BayesDel / CADD handles are created only when their licence-gated
    opt-in is active, so no non-commercial file is opened otherwise.
  - **ESM1b** uses a persistent thread-local read-only SQLite connection for the
    batch instead of `sqlite3.connect()` per variant.
  - Reference-DB file-existence checks are **memoized** for the reader/DB
    lifetime, avoiding a `stat()` per variant per file (6+ tabix files + ESM1b) —
    a real cost on network mounts.

### Added

- **`setup_data.py --force-clinvar`** — force a fresh ClinVar download/rebuild
  even when local files exist. ClinVar is a rolling weekly release at a fixed
  URL, so a normal re-run skips the existing VCF/SQLite and they go stale; the
  flag re-acquires the VCF, the source RCV XML, and the PS1/PM5 SQLite. Pair
  with `--only clinvar-vcf clinvar-sqlite` to refresh ClinVar alone.

- **PM4 region/strength engine** (`pm4_regions.tsv` + `PM4Regions`): per-gene
  PM4_Strong residues, allow/deny regions, region default, stop-loss strength,
  conservation (`conserved_phylop`) and deletion-content gates, mutual exclusion
  (PVS1/PP3), the `pm4_supporting_max_aa` size downgrade, and ABCA4
  nucleotide-conservation PM4 (`nt_phylop` ≥7.367, >1 nt → Moderate). VHL/RPGR
  region rules; MECP2/CDKL5/FOXG1/TCF4/UBE3A restricted to PM1 functional
  domains.
- **PM1 curated hotspots** for SCN1A/2A/3A/8A (VCEP "PM1 Table" Pathogenic
  Enriched Regions), RYR1 (pore Moderate + MH Supporting), FBN1 (cbEGF Cys /
  Gly-motif / Ca-binding consensus / Cys-creating), VHL, LDLR; ITGA2B/ITGB3
  marked not-applicable; PM1 restricted to missense except GAA/IDUA/CYP1B1.
- **PS1 cross-gene paralogue map** (`ps1_paralog_map.tsv`): SCN1A/2A/3A/8A and
  KCNQ1↔KCNQ2 analogous-residue PS1.
- **PM5 `pm5_min_count`** column — ACVRL1/ENG require ≥2 distinct same-codon
  LP/P comparators → PM5_Strong.
- **BA1 `ba1_hom_count`** column — homozygote/hemizygote-count BA1 (SLC6A8/OTC
  ≥10), independent of frequency.
- **Per-gene BA1/BS1 point-AF basis** (`af_basis=popmax`) for VCEPs that define
  the cutoff on the grpmax/popmax point allele frequency, with a global
  `ACMG_POPMAX_AF_BASIS` (default on) to revert all such genes to FAF95.
- **gnomAD exomes coverage** download + DuckDB build (default-on;
  `--skip-gnomad-coverage`) powering the PM2 read-depth gate (`pm2_min_depth`,
  ENIGMA BRCA1/2 ≥25) and non-cancer-subset PM2 (`pm2_subset=non_cancer`).
- **PM2 gene-specific cSpec wording** for F8/F9 ("absent in males"), RYR1
  ("1 allele allowed"), ATM ("n=1 in a single subpopulation"), PTEN
  (single-vs-multi-allele subpopulation), RUNX1 (GrpMax FAF then all-subpop).
- **PS3 per-gene control** — suppression for genes whose VCEP has no PS3 / only
  animal-model PS3 (PALB2/PDHA1/POLG/CAPN3/ANO5) and a Supporting cap for 15
  Supporting-only VCEPs; manual-supplement PS3 still takes precedence.
- **PVS1 per-gene VCEP applicability gate** (`pvs1` column in
  `disease_prevalence.tsv`). 33 genes whose VCEP declares PVS1 *not applicable*
  because loss-of-function is not the disease mechanism — gain-of-function /
  dominant-negative disorders (MYOC, the RASopathy panel, the cardiomyopathy
  genes, the activating PIK3 genes, RYR1, VWF, …) — now withhold PVS1 even on a
  bona-fide null variant.
- **APC-specific PVS1 decision tree** (Abou Tayoun 2018 / 2023 update,
  `src/acmg_classifier/pvs1/apc.py`): a codon-range gate (truncating variants
  are PVS1 only within NM_000038.6 codons 49–2645) and an allele-specific
  strength table (Lists A–E) for canonical ±1,2 splice and "G→non-G last
  nucleotide" exonic changes.
- **Gene-specific VCEP PVS1 decision trees** (`src/acmg_classifier/pvs1/vcep_pvs1.py`)
  for RPE65, CYP1B1, VHL, GCK, RAG1, ATM, GP9, IDUA, ACVRL1, PAH, HNF1A, GJB2,
  FOXG1, DICER1, PALB2, FBN1, GP1BA, CDH1, AIPL1, ACADVL, TP53, GAA, GAMT,
  HNF4A, RUNX1, CDKL5, RPGR, IL2RG, MECP2, F9 and ABCD1, fixing PVS1
  false-negatives where the generic ClinGen SVI tree under-calls.
  Each spec encodes the VCEP's critical-region / codon-range truncation gate
  (e.g. RAG1 / GP9 / GP1BA / FOXG1 / GJB2 single-exon or single-coding-exon genes
  where NMD is never predicted; CYP1B1 haem-binding domain through aa493; VHL
  no-PVS1 before codon 54; ACVRL1 NMD ≤442 / critical ≤490; IDUA NMD before
  c.1778; ATM through the most-3′ pathogenic p.R3047; PAH c.1285 boundary; DICER1
  NMD cutoff p.1850; PALB2 WD40 reaching the C-terminus; TP53 p.Lys351 boundary;
  GAA codon 916). Three handling modes are supported: fixed codon bands
  (with separate nonsense vs frameshift bands for HNF1A p.601/p.618 and AIPL1
  p.328/p.337), exon-based NMD with a fixed escape strength (FBN1, CDH1) and
  exon-based NMD with the generic 10%-of-protein escape rule (ACADVL, GAMT).
  Initiation-codon strength overrides (RPE65/PAH/ACADVL/GAA Strong, HNF1A/AIPL1/
  TP53 Very Strong, GCK/FOXG1 Supporting, GP1BA/GAMT Moderate, VHL/DICER1 N/A),
  the CDH1 canonical-splice Strong default, the ACADVL intron-8 GC-donor exclusion
  and whole-gene-deletion calls are also encoded. Like APC these run before the
  generic tree and its ClinVar-count strength caps.
- **Optional exon-aware VCEP PVS1 splice refinement**
  (`src/acmg_classifier/pvs1/vcep_pvs1_exons.py`,
  `scripts/build_vcep_pvs1_exons.py`). A reviewer-supplied TSV
  (`resources/shared/vcep_pvs1_splice_exons.tsv`) can override the flat per-gene
  canonical-splice strength per *skipped exon* (donor in intron *n* skips exon
  *n*; acceptor skips exon *n+1*), matching VCEP trees that score in-frame /
  non-critical exon skips at Strong or Moderate (e.g. DICER1, CDKL5). Opt-in: the
  file ships inert (only commented examples), so behaviour is unchanged until a
  reviewer activates rows. `build_vcep_pvs1_exons.py` generates a coordinate-
  accurate coding-exon table (in-frame flag, % protein, NMD geometry) from the
  MANE RefSeq GFF3 so exon numbering matches VEP and avoids the non-coding-exon-1
  off-by-one trap. Generated `resources/GRCh38/vcep_pvs1_exons.tsv` (MANE v1.5) and
  `resources/GRCh37/vcep_pvs1_exons.tsv` (RefSeq GCF_000001405.13, restricted to each
  gene's clinical transcript). Cross-checking the two assemblies validated the
  per-gene CDS lengths (28/30 exact matches) and surfaced four MANE-Select
  transcript/length corrections to `vcep_pvs1.py`:
  - **HNF4A** NM_000457.6 → **NM_175914.5** (452 aa; the MDEP c./p. numbering,
    incl. the p.419 PVS1 cutoff, matches this transcript — confirmed via the
    exon table).
  - **MECP2** NM_004992.4 (e2) → **NM_001110792.2** (e1, 498 aa); the e2 p.E472
    cutoff remapped to e1 p.484 (+12 shared-C-terminus offset).
  - **RPGR** NM_000328.3 → **NM_001034853.2** (ORF15 retinal isoform, 1152 aa);
    its terminal ORF15 exon is ~49% of the protein and glutamylation-critical, so
    every nonsense/frameshift now resolves to PVS1.
  - **GP1BA** 626 → **652 aa**, **RUNX1** 453 → **480 aa** (isoform c), plus
    ATM/GCK/PALB2 transcript-version label refreshes.
- **18 further gene-specific VCEP PVS1 trees** added after a systematic re-scan of
  the ClinGen cspec summary (`resources/clingen/cspec_json/cspec_summary.json`)
  for PVS1 rules with explicit codon / domain / NMD-escape detail: **ADA,
  DCLRE1C, JAK3, IL7R, FOXN1, RAG2** (SCID VCEP — NMD-escape 10% rule; IL7R TM
  domain; FOXN1 TAD bands; RAG2 single-exon core+PHD critical), **CTLA4** (exon-3
  codon 172/173/202 bands), **KCNQ1** (codons 1-581/582-620/621-676, SAD domain),
  **MLH1/MSH2/MSH6/PMS2** (InSiGHT PTC cutoffs 753/891/1341/798 with Moderate
  windows), **OTC** (C-terminal c.1033 Strong), **SLC9A6, TCF4, UBE3A** (codon
  bands; SLC9A6 +10 and UBE3A +20 MANE-isoform offsets), **GUCY2D** (LCA, p.1069
  Strong), **RS1** (X-linked retinoschisis, p.Met1-Cys223). The exon-table
  generator and both assembly tables were extended to cover these (GRCh38: 49
  genes; GRCh37 omits CDKL5/FOXN1/SLC9A6 whose transcripts post-date the 2013
  annotation). Remaining cspec PVS1 genes that only reference an external decision
  tree without codon detail (ABCA4, BMPR2, ENG, F8, GP1BB, ITGA2B, ITGB3,
  SERPINC1, PTEN, SCN1A/1B/2A/3A/8A, BRCA1/2, MYBPC3, PIK3R1, OTOF, MYO15A, GALT,
  HBB, HBA2, NEB) are left to the generic tree pending their attached flowcharts.
- **12 further gene-specific VCEP PVS1 trees** added from supplied decision-tree
  files: **ENG** (≤601 VS), **GP1BB** (TM domain, single-coding-exon like GP9/
  GP1BA), **SCN1B/SCN2A/SCN3A/SCN8A** (Epilepsy VCEP NMD-boundary codons
  204/1591/1586/1582 with 10% escape split), **NEB** (PTC ≤p.8452), **F8**
  (Hemophilia A, C-terminal C2 critical), **PTEN** (≤p.D375), **MYBPC3**
  (Cardiomyopathy, LoF-established, prior to p.1254), **HBB** (β-globin, NMD only
  in codons 24-87 per Peixeiro 2011 — early PTCs escape NMD but are Strong) and
  **HBA2** (α-globin, ≤p.Leu84). Exon-table generator extended to 61 genes
  (GRCh38). Still deferred (image-only files or no codon detail): ABCA4, GALT,
  BRCA1/2, BMPR2, ITGA2B, ITGB3, SERPINC1, PIK3R1, SCN1A, OTOF, MYO15A.
- **BS2 ClinVar expert-panel fallback.** For genes whose VCEP bars gnomAD
  population data for BS2 (CDH1, TP53, SERPINC1, …), a ≥3-star ClinVar review
  that explicitly applied BS2 is harvested (`bs2_evidence` / `bs2_strength`
  columns in the ClinVar DB) and used at the cited strength.
- **Per-gene BP7 conservation & intronic policy.** `bp7_phylop` — the phyloP
  "highly conserved" cutoff (0 / 0.1 / 0.2 / 1.5 / default 2.0) or `na` when the
  VCEP declared conservation non-informative (TP53, BRCA1/2, RUNX1, MYOC, the
  LCA genes, the SCID genes). `bp7_intronic = noncanonical` extends BP7 to any
  intronic position except the canonical ±1,2 (RASopathy / PIK3 panels, plus
  RUNX1 / MYOC / VHL).
- **PM2 highest-subpopulation correction** (`pm2_subpop`): `point` (RUNX1 —
  also require the GrpMax point AF ≤ threshold) and `ci95` (Cardiomyopathy/HCM
  and LGMD — require the upper 95% CI of the GrpMax AF ≤ threshold, reconstructed
  from new gnomAD `ac_grpmax` / `an_grpmax` columns). **PM2 homozygote/
  hemizygote ceiling** (`pm2_zygosity`): PM2 is withheld when gnomAD shows more
  homo-/hemizygotes than the VCEP tolerates (SLC6A8 0, OTC ≤1, the SCID genes /
  GATM / GAMT 0 homozygotes, ABCD1 0 hemizygotes).
- **Variant-level BS1 exclusion** (`bs1_exclude`): a recurrent disease allele
  the VCEP bars from BS1 regardless of frequency (MYOC p.Gln368Ter).
- **Automated OpenSpliceAI setup.** `openspliceai` is now a core dependency
  (installed with the package; it bundles the grch37/grch38 gene annotations the
  `-A` flag resolves, so no annotation file download is needed), and
  `scripts/setup_data.py` downloads the OSAI_MANE 5-model ensemble for **all four
  flanking sizes** (80 / 400 / 2000 / 10000 nt) from the JHU CCB FTP into
  `data/<asm>/openspliceai/<flank>nt/`. The model download runs by default
  (OpenSpliceAI is the default splice tool); opt out with `--skip-openspliceai`.
  Previously both the CLI install and model placement were manual steps.
- **REVEL missense predictor** (Ioannidis et al. 2016) for PP3 / BP4 with
  Bergquist 2024 Table 2 strengths (PP3 `≥0.644 / 0.773 / 0.879 / 0.932`;
  BP4 `≤0.290 / 0.183 / 0.052 / 0.016`; no Very Strong tier). Select with
  `--insilico-tool revel`. When a ClinGen VCEP states a gene-specific REVEL
  cutoff, it overrides the genome-wide default — these are mined from cspec into
  new `revel_pp3_*` / `revel_bp4_*` columns of `disease_prevalence.tsv` (104 of
  131 released genes), and a VCEP granting only one strength caps the gene
  there. New `revel_score` column in the output TSV. `--with-revel` flag in
  `scripts/setup_data.py` downloads REVEL (~600 MB) and builds the per-assembly
  TSV (opt-in; ESM1b remains the default tool).
  **REVEL scores are free for non-commercial use only — commercial use requires
  a separate licence from the REVEL authors.**
- BS2 inheritance-aware homozygote thresholds.
- `--clinvar-workers N` flag in `scripts/setup_data.py` (default 4, max 24) to
  control ClinVar XML parse parallelism.
- **ESM1b missense predictor** (Brandes et al. 2023, MIT-licensed) for
  PP3 / BP4 with Bergquist 2024 Table 2 strengths. Enables commercial
  deployments where AlphaMissense's CC BY-NC-SA 4.0 licence is a blocker.
  Use `--insilico-tool esm1b`. New `esm1b_llr` column in the output TSV.
- `--skip-esm1b` flag in `scripts/setup_data.py` to opt out of the
  ~1.34 GB Brandes archive download.
- VEP runner now passes `--uniprot`, so `ConsequenceInfo.uniprot_id` is
  populated and the ESM1b lookup can key on the SwissProt accession.
- **X-linked male-AF for BA1/BS1.** New `af_basis` column in
  `disease_prevalence.tsv` (`males`) and gnomAD `af_xy` column / `GnomADData.af_xy`
  field. For genes whose VCEP states the cutoff "in males" (RPGR, RS1, ABCD1,
  SLC6A8, OTC) BA1/BS1 now compare against the gnomAD male (XY) allele
  frequency. Requires a gnomAD DB rebuild to populate `af_xy`; older DBs fall
  back to the overall FAF gracefully.
- `--override GENE:field=val[,...]` flag in
  `scripts/build_disease_thresholds.py` to manually pin a gene's BA1/BS1/
  `af_basis`/inheritance after multi-spec resolution (e.g. selecting the
  disease-appropriate RYR1 cutoff).
- **OpenSpliceAI splice predictor** (Chao et al. 2025, GPL-3.0) as the new
  **default** `--splice-tool`. Runs the OSAI_MANE model at inference time via
  the `openspliceai` CLI (`pip install openspliceai`); models live under
  `data/<asm>/openspliceai/<flank>nt/` (default `2000nt`) and are configurable
  via `--openspliceai-model-dir` / `--openspliceai-flanking-size`. Shares
  SpliceAI's 0–1 Δscale; PP3 is awarded at the conservative Supporting tier
  (no OddsPath calibration), BP4/BP7 at `≤0.10`, PVS1 splice-LoF at `≥0.20`.
  Temp-VCF headers include `##contig` lines so OpenSpliceAI's pysam writer
  accepts them.
- **`--supplement-mode {merge,manual-only}`** and supplement override extended
  to **all** criteria (previously only PS3/PP1/PP2 and the curation-only
  criteria honoured the supplement). `merge` (default): curator entries
  override the strength of any named criterion and add criteria the tool left
  not-met. `manual-only`: listed variants are classified purely from the
  supplement; variants not listed fall back to the tool's automated calls.
  Applied before the ACMG combination rules; the audit trail records overrides.
- **Dual-mirror parallel gnomAD download** in `scripts/setup_data.py`: per-
  chromosome VCFs are fetched from the Google Cloud and AWS mirrors in parallel
  (one concurrent download each), with automatic fallback to the other mirror
  on failure. Interrupted downloads now **resume** — the local file size is
  verified against the remote `Content-Length`, so a partial file from a
  Ctrl+C is completed (`wget -c`) instead of being mistaken for complete.

### Changed

- **PM2 no longer blanket-blocks on a failed gnomAD QC filter.** A filter-failed
  record (most often AC0 — zero high-quality observations) is effectively
  absent / extremely rare, so PM2 is now judged on rarity like any other record
  (a genuinely common filter-failed call still fails the threshold). Recovers a
  large class of false-negative PM2 calls on absent/very-rare null variants.
- **PVS1 last-exon (NMD-escape) refinement.** A truncating variant in the last
  (or penultimate) exon with no functional-domain evidence is now **N/A** (was
  Moderate): without evidence that a critical region is removed, the SVI tree
  does not apply PVS1. A domain in the truncated tail still yields Strong.
- **ITGA2B / ITGB3 PM2 threshold** now reads the operative gnomAD numeric tier
  (`<0.0001`) that sits behind the legacy "Absent from ESP/1000G/ExAC"
  boilerplate, instead of resolving to "must be absent" (threshold 0).
- **Empty Pilot/In-Prep cspec specs no longer shadow a populated spec.** A
  single-gene spec with zero criteriaCodes previously won the "most
  gene-specific" rule and blanked out a populated grouped spec's BA1/BS1; the
  populated spec now wins (recovers thresholds for 19 genes — AKT3/MTOR/PIK3CA/
  PIK3R2, the hearing-loss and mitochondrial panels, …).
- **Default missense predictor is now ESM1b** (was AlphaMissense). ESM1b is
  MIT-licensed, making the out-of-the-box configuration commercial-use ready.
  `--insilico-tool alphamissense` (CC BY-NC-SA 4.0) remains selectable.

- **PP2 now honours ClinGen VCEP applicability first.** New `pp2` column in
  `disease_prevalence.tsv` extracted from each VCEP's PP2 criteria code
  (`applicable` / `not_applicable`, with description-level blanket negations and
  per-gene exclusions like GN018 "but not PIK3R2"). The PP2 evaluator fires for
  `applicable` genes, suppresses `not_applicable` ones, and only falls back to
  the statistical heuristic for genes no VCEP covers — the dominant fix for PP2
  over-assignment (23 VCEP-applicable vs 108 not-applicable genes).
- **PP2 gene-specific co-requirements** (`pp2_requires` column). When a VCEP
  makes PP2 conditional on other criteria (BMPR2 / GN125: "PM2_supporting and
  PP3 must be met" → `PM2,PP3`), the registry suppresses PP2 post-hoc unless
  every required criterion is also triggered for the variant.
- **PP2 statistical fallback tightened** (used only for non-VCEP genes) to curb
  over-assignment: minimum P/LP missense `5 → 10`, maximum benign-missense
  fraction `0.10 → 0.05`, and the gnomAD missense-Z rescue branch now also
  requires a benign-missense rate ≤ 15% (a gene swamped with benign missense is
  no longer PP2-eligible on constraint alone). Thresholds are named constants in
  `clinvar_sqlite.py` for re-tuning.
- **Disease-specific BA1/BS1 thresholds rebuilt from ClinGen VCEP specs.**
  Multi-spec genes now prefer the more gene-specific VCEP (a single-gene panel
  supersedes a grouped panel); genuine ties across distinct diseases (RYR1,
  ACTA1) default to the most conservative — highest — cutoff to minimise
  false-positive benign calls.

- **ClinVar SQLite build is now parallelized** across a worker process pool
  (previously a single-threaded `iterparse`), substantially reducing build
  time on multi-core machines. Worker count defaults to 4 (max 24); override
  with `--clinvar-workers`.
- **Default splice predictor is now OpenSpliceAI** (was: splice evaluation
  disabled / `none`). SpliceAI remains opt-in (`--splice-tool spliceai`,
  Illumina-licensed). The active splice call overrides the missense call —
  including on missense variants — once its score ≥ 0.20.
- GRCh37 transcript IDs in TSV output are now RefSeq (NM_) by default,
  matching GRCh38 behaviour.

### Removed

- **MMSplice integration disabled** due to a dependency conflict. The code is
  retained (commented out) for future re-enablement.
- **SQUIRLS** is no longer CLI-selectable; its precomputed database is no
  longer downloadable. The predictor code is retained for when it returns.

### Fixed

- **RYR1 multi-spec AF basis (CSpec overlay).** The per-CSpec side table
  (`disease_prevalence_multispec.tsv`, used by the interactive CSpec switch; the
  conservative batch/CLI row is unaffected) wrongly pinned the RYR1 Congenital
  Myopathy CSpecs (GN150 AD / GN179 AR) to the popmax **point** estimate
  inherited from the Malignant Hyperthermia spec (GN012). Their text specifies
  the **filtering allele frequency (FAF95)**; on few alleles the point AF ≫ FAF95
  and could wrongly fire BS1. The AF metric is now resolved per-CSpec, so both
  congenital-myopathy specs fall back to the FAF95 evaluator default.
- **gnomAD `popmax_pop` label determinism.** On a popmax-AF tie between the
  exomes and genomes rows (GRCh37), `_merge_rows` picked the population label by
  list position, so the single-variant `query()` and the batch `precompute()`
  JOIN could report different `gnomad_popmax_pop` values for the same variant. A
  deterministic tiebreak (larger AN, then population name) makes both paths — and
  repeat runs — agree. Label-only: AF / FAF95 / nhomalt and all classifications
  were already identical.
- **eRepo benchmark false positives/negatives** addressed across criteria:
  - **PM1** — RYR1 pore-only over-firing (Malignant Hyperthermia broad regions
    were merged in), ITGA2B/ITGB3 ("highly polymorphic" → not applicable), and
    RUNX1 in-frame indels (PM1 is missense-only except GAA/IDUA/CYP1B1).
  - **PM4** — ABCA4 single-nucleotide false positive (now >1 nt only), RPGR
    Moderate region narrowed to exons 1–14 (ORF15 repeat excluded), and
    MECP2/CDKL5/FOXG1/TCF4/UBE3A in-frame indels restricted to PM1 domains.
  - **PS3** — text-mining no longer fires on "loss of function" prose, on
    "functional assays have not been reported / results not available", or on
    uncited quantitative assays (a PMID is required for quantitative claims);
    per-gene suppression / Supporting cap added.
  - **PM2** — gene-specific cSpec rules (F8/F9 "in males", RYR1 "1 allele
    allowed", ATM single-subpop allele, PTEN subpop tiers, RUNX1 FAF-priority)
    fix point-AF/FAF inflation false negatives.
  - **BA1→BS1 downgrades** — RYR1 BA1 threshold corrected (0.00697 → 0.0038,
    Malignant Hyperthermia VCEP), per-gene point-AF basis, and the
    homozygote-count rule.
  - **PVS1** — ACTA1/RYR1 null variants no longer blocked: the Congenital
    Myopathies VCEP applies PVS1 Very Strong (multi-spec resolution had taken a
    gain-of-function sibling spec). A VCEP that explicitly applies PVS1 now
    establishes LoF, bypassing the ClinVar/LOEUF heuristic and undercuration cap.
- **PS1/PM5 transcript-numbering collisions and frameshift mis-parsing.** Two
  ClinVar-builder bugs let PS1/PM5 match a spurious comparator: (1) a variant
  sharing only the `amino_acid_change` string on a *different* transcript's
  numbering (e.g. PTEN p.Pro38Leu on MANE vs the long isoform) — now rejected by
  a same-codon genomic-proximity guard (±2 bp); (2) a frameshift HGVS
  `p.Pro38LeufsTer*` parsed as the missense `p.Pro38Leu` (stored as `P38L`) —
  the residue regex now rejects a frameshift/extension tail.
- **RPGR BS1/BA1 cspec typo.** The cspec listed BS1 `≥8.3×10⁻⁵` and a legacy
  "5%" BA1 boilerplate; the VCEP's published classifications use BS1 `>5×10⁻⁶`
  and BA1 `>5×10⁻⁵` (BA1 = 10×BS1, male AF basis). Corrected via a curated
  threshold override.
- **AlphaMissense BP4 strength** previously returned `Strong` for
  `score ≤ 0.070`; per Bergquist 2024 Table 2 there is no Strong (-4)
  category for AlphaMissense BP4. Capped at `ThreePoint`. Existing
  Bayesian sums for very-benign AlphaMissense calls drop by 1 point.
- **PM5 fired on truncating comparators.** A pathogenic nonsense/frameshift
  variant that merely shared the residue number (`codon_position`) with the
  query satisfied PM5, which by definition requires a different *missense* at
  the same residue. The same-codon comparator is now restricted to genuine
  missense — removing a large class of false-positive PM5 calls.
- **BA1/BS1 threshold extraction** from VCEP free-text descriptions, which
  previously adopted the wrong cutoff in several specs:
  - KCNQ1 BA1 took the legacy "above 5%" (`0.05`) instead of the gnomAD-specific
    `≥0.004` — now `0.004`.
  - RPE65 / RUNX1 "between X and Y" BS1 bands took the upper bound — now the
    lower edge (RPE65 BS1 `0.008` → `0.0008`).
  - Rett/Angelman-like panels (CDKL5, FOXG1, MECP2, SLC9A6, TCF4, UBE3A) took a
    generic "above 0.05%" headline instead of the operative "≥0.000083 in any
    sub-population" cutoff — now `0.000083`.

### Known issues

- BA1 / BS1 / BS2 currently skip evaluation when the gnomAD FILTER is not
  PASS. This can leave clearly common variants un-classified as benign and
  inflate the Bayesian score. Tracked for a follow-up release.

## [0.1.0] — 2026-05-27

Initial public release.

### Added

- ACMG 2015 Table 5 combinatorial classifier (`classifier_2015.py`).
- Tavtigian 2020 / Bergquist 2024 Bayesian point-based classifier
  (`classifier_bayesian.py`).
- All 28 ACMG criteria evaluators (PVS1, PS1–PS4, PM1–PM6, PP1–PP5,
  BA1, BS1–BS4, BP1–BP7).
- PVS1 decision tree (Abou Tayoun 2018) with NMD prediction, last-exon
  rescue, and biological-relevance gating.
- Fully local annotation pipeline (Ensembl VEP, gnomAD DuckDB, ClinVar VCF
  + SQLite, AlphaMissense, RepeatMasker, optional SpliceAI).
- CLI: `classify`, `explain`, `validate`, `status`, `setup`.
- Manual evidence supplement (TSV override for PS3/PP1/PM3/etc.).
- GRCh37 and GRCh38 dual-assembly support.
- `scripts/setup_data.py` for one-shot database download and build.
