# AGA target discovery

Long-term research project: find druggable targets for androgenetic alopecia (male
pattern baldness) from public human genetics data. The owner is a software engineer
with no genomics background, so every analytical step must be explained in plain
language (what it does, why, assumptions, how it can mislead).

## Goal of Milestone 1

A ranked, evidence-backed list of candidate druggable genes. Per gene: genetic
evidence, a separate regrowth-evidence axis, tractability per modality, known
pharmacology, and a plain-language note. Bias toward targets that are NOT androgen
receptor / 5-alpha-reductase adjacent, but still surface those.

## Non-negotiable conventions

- **Commercial-compatible data only.** Excluded: DrugBank, IEU OpenGWAS, UCSC liftOver
  binary and chain files, 23andMe, FinnGen (ambiguous terms). ChEMBL (share-alike) stays
  in a separable layer. See `docs/decisions.md` D003, D010.
- **Raw data is immutable and lives in S3**, never in git. Bucket name is in the
  gitignored `local.toml`. Every file has a row in `manifest/manifest.lock.json` with
  URL, access date, version, sha256, size and licence. Nothing is read by the pipeline
  unless its checksum matches the manifest.
- **Genome build is explicit everywhere.** Canonical build is GRCh38. Every variant
  table carries a `build` column or is typed by a schema that fixes it. Sources in
  GRCh37 (Yap, Pan-UKB, Jiang raw) are lifted with Ensembl chain files.
- **Chromosomes are canonical strings** `1`..`22`, `X`, `Y`, `MT`, plus a separate
  boolean `is_par`. Source codings (23, 25, chrx, chrX) are mapped through
  `aga.genome.normalize_chrom`, which fails on unknown values.
- **Gene IDs are unversioned Ensembl gene IDs (ENSG...) on Ensembl 116.** Symbols are
  display only. Mapping collisions fail loudly.
- **Variants are joined on (chrom, pos, alleles), never on rsID.**
- **P-values are stored as `neglog10_p`**, never as float p (Yap has p near 1e-1951).
- **No silent failures.** Parsers validate schema and assert on row counts, chromosome
  sets, allele alphabets, duplicates. A dropped row is counted and reported.
- **Open Targets release is pinned (26.12).** Never mix releases: credible-set IDs and
  L2G scores change between releases.
- **Verify identifiers against the live source before code depends on them.** Record
  the access date. `docs/identifier-verification.md` is the record.
- **No independent replication exists** in Milestone 1: every large dataset is the same
  UK Biobank men. Agreement between them is a parsing consistency check, never
  "verification" or "replication".
- **chrX effect sizes are stored as reported** (male 0/2 dosage scale). Do not rescale.
  See D007.
- **Genetic evidence and regrowth evidence are separate axes** and are never folded
  into one score.

## Layout

- `src/aga/` pipeline package; `aga` CLI (`uv run aga --help`)
- `manifest/sources.toml` declared sources; `manifest/manifest.lock.json` what was fetched
- `docs/glossary.md` terms; `docs/decisions.md` methodological log (append-only)
- `docs/identifier-verification.md` verified accessions and version strings
- `tests/` with small fixtures in `tests/fixtures/`
- `data/` local cache of derived Parquet (gitignored, rebuildable)

## Commands

- `uv sync` set up the pinned environment
- `uv run pytest` tests (network tests are deselected; `-m network` to run them)
- `uv run ruff check .`
- `uv run aga acquire` / `normalize` / `loci` pipeline stages

## Working agreements

- Stop and show results at the checkpoints the owner sets; do not run ahead.
- When a methodological choice is one a statistical geneticist might dispute, say so in
  `docs/decisions.md`.
- One local commit per completed step. Nothing is pushed.

## Current state

See the "Status" section at the end of `docs/decisions.md`.
