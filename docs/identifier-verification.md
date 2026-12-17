# Identifier and version verification

Access date for every check: **2026-12-17**. Each item was fetched from the live primary
source and then independently re-derived by a second checker. "Earlier claim" is what the
project's planning notes said before verification.

## Summary of what was wrong

| Earlier claim | Verdict | Correct |
|---|---|---|
| Yap chrX effects are doubled and must be halved | **Wrong** | Store as reported (male 0/2 dosage scale). See decisions D007 |
| Yap reports "624 independent signals" | Partially wrong | 624 conditionally independent SNPs (598 autosomal + 26 chrX) from GCTA-COJO; final count 622 in the text and 623 in the supplement; not physical loci |
| SNP heritability 0.39 in 205,327 men | Partially wrong | 0.393 estimated in a 75,654-man unrelated subset |
| GTEx v11 is "listed as current" | Partially wrong | v11 exists (GENCODE 47); no field marks any release current |
| Scalp atlas 130-gene list is a supplementary table | Partially wrong | It is in the Source Data file, tab `Figure_5E`; derived from UK Biobank fine-mapping; no chrX rows |
| Scalp atlas informs baldness biology directly | Partially wrong | No androgenetic alopecia donors: controls and alopecia areata only |

## Verified identifiers

### GWAS Catalog

- **GCST007020** — Yap CX et al. 2018, Nat Commun, PMID 30573740. Trait "Male-pattern
  baldness", 205,327 European ancestry males. Under `EFO_0007825` only.
  - Folder: `https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST007001-GCST008000/GCST007020/`
  - `mpb_bolt_lmm_aut_x.tab.zip`: 581,644,360 bytes; one deflate member
    `mpb_bolt_lmm_aut_x.tab`, CRC32 `e9ff7f63`, compressed 581,644,166, uncompressed
    1,797,086,829 bytes. **No published checksum**; the CRC32 is the integrity check.
  - `MPB_GWAS_summary_statistics_README.pdf`: 34,959 bytes, md5
    `352dd80349e14cacab1812fb5c15e00f`.
  - No `harmonised/` folder. Build GRCh37 (README: hg19 genetic map; confirmed by
    rs2292861 at 1:2023854).
  - Licence field: EBI Terms of Use.
  - Header: `SNP CHR BP GENPOS ALLELE1 ALLELE0 A1FREQ F_MISS BETA SE P_BOLT_LMM_INF P_BOLT_LMM`.
    `ALLELE1` is the effect allele and `A1FREQ` its frequency.
  - Chromosome codes: `1`-`22`, `23` = X non-PAR, `25` = PAR1.
  - README row counts are internally inconsistent (19,123,863 versus
    18,065,087 + 1,064,602 = 19,129,689). Count on download; hard-code neither.
- **GCST90043616, -617, -618, -619** — Jiang L et al. 2021, Nat Genet, PMID 34737426.
  UK Biobank field 2395, pattern 1, 2, 3, 4 (each one-versus-rest, binary). n = 207,036.
  Licence CC0. Raw files GRCh37; harmonised GRCh38 (Ensembl 95 reference).
  - 616 is under `MONDO_0005339` only; 617-619 under both `MONDO_0005339` and
    `EFO_0007825`.
  - "Autosomes only" is inferred from file head and tail. **Asserted at acquisition.**
- **GCST90078944-47** — Backman JD et al. 2021, Nature, PMID 34662886. Exome
  single-variant results, n = 195,869, GRCh38, CC0, odds ratios (no beta column).
- **GCST90428588** — Henne SK et al. 2023, Nat Commun 14:5492, PMID 37737258. 72,469
  exomes. No summary statistics deposited. Distinct from Backman.

### Open Targets Platform

- **Release 26.12**, release notes dated 3 December 2026. CC0.
- API: `https://api.platform.opentargets.org/graphql` serves 26.12. The old path
  `/api/v4/graphql` still serves **26.09** for a grace period. Assert the data version.
- Bulk: `https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output/`
- Disease IDs: `MONDO_0005339` (19 studies) and `EFO_0007825` (18 studies); 34 unique.
- Credible sets across those studies: 1,548. SuSiE-inf: 799, all in the four Jiang
  studies, none on chrX. PICS: 749, of which 28 on chrX. Yap GCST007020: 350, all PICS
  from top hits, 13 on chrX; `hasSumstats = false`.
- Upstream versions per release notes: Ensembl 116, ChEMBL 37, eQTL Catalogue r8
  (GTEx v10 QTLs), GTEx v11 for baseline expression, GWAS Catalog 2026-10-29.
- Schema traps: API chromosome enum is lowercase `chrx`; credible-set IDs are not stable
  across releases; `logBayesFactor` is natural log; fine-mapping method is spelled three
  ways across releases (`SuSiE_inf`, `SuSiE-inf`, `SuSie`); the confidence range is
  stated inconsistently (1-4 versus 0-4). **Parquet coding asserted at load.**

### Other versions

- **ChEMBL 37** — DOI 10.6019/CHEMBL.database.37; database dated 2026-05-01, files
  2026-05-29. CC BY-SA 3.0. Use `/releases/chembl_37/`, not `/latest/`.
- **GTEx v10** — GENCODE 39, GRCh38. Skin eQTL sample sizes: sun-exposed lower leg 751,
  not-sun-exposed suprapubic 649.
- **eQTL Catalogue r8** — `QTD000316` (sun-exposed) and `QTD000311` (suprapubic) are
  GTEx v10 **only under the `/r8/` path**. The same IDs without it return GTEx v8.
  Metadata pinned at commit `b7b994c85e1abed201b849f6515617cffed91604`.
- **Ensembl 116** — GRCh38.p14; corresponds to GENCODE 50.
- **HGNC** — CC0. Rolling file, no version string:
  `https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt`
- **Pan-UK Biobank field 2395** — `categorical-2395-both_sexes-{1,2,3,4}.tsv.bgz` under
  `s3://pan-ukb-us-east-1/sumstats_flat_files/`. GRCh37, chromosomes 1-22 and X, alt is
  the effect allele, p as -log10. CC BY 4.0. md5 values are in the phenotype manifest
  (S3 ETags are multipart and are not checksums). File 4 has 34 columns, files 1-3 have
  46. None passes Pan-UKB phenotype QC, so there are no `*_meta_hq` columns; use the
  `*_EUR` columns.
- **GSE212450** — Ober-Reynolds B et al. 2023, Nat Genet 55:1288, PMID 37500727.
  SuperSeries of GSE212447 (scRNA) and GSE212448 (scATAC). hg38. Cell-type labels are in
  the paper's Supplementary Tables S2/S3, not on GEO.
- **Choi 2024 TWAS** — Choi E et al., Hum Genomics 18:34, PMID 38566255,
  DOI 10.1186/s40246-024-00591-y. FUSION on GWAS ATLAS IDs 3501-3503 (n = 176,380),
  autosomes only. GWAS ATLAS was unreachable, so the IDs rest on the paper alone.

## Still unverified (each becomes an assertion in code)

- Jiang files contain no chrX rows, on the complete files.
- Chromosome coding in the Open Targets 26.12 Parquet files.
- Male chrX dosage coding in Pan-UK Biobank (undocumented; empirically 0/2).
- The Yap chrX scale test, on the complete file (the first run used a partial decode).
