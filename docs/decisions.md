# Decisions log

Append-only record of methodological and engineering choices. Each entry says what was
decided, why, what it assumes, and how it can mislead. Entries marked **[contestable]**
are judgment calls a statistical geneticist might reasonably make differently.

---

## D001 — Environment: uv, not conda (2026-12-17)

**Decision.** Python 3.12 managed by `uv`, with `uv.lock` committed.
**Why.** The stack is pure Python wheels (Polars, PyArrow, boto3). conda's advantage is
installing non-Python binaries (bcftools, PLINK, R); Milestone 1 uses none. `uv` gives a
cross-platform lockfile with hashes and fast, exact re-creation.
**Revisit when** Milestone 2 needs fine-mapping tools that ship as binaries or R
packages. Those can run in a container without changing this environment.

## D002 — Raw data in a private versioned S3 bucket (2026-12-17)

**Decision.** Raw files go to S3 (versioning on, public access blocked), never to git
and not to the laptop. Acquisition streams source to S3 while hashing. Files already on
AWS (Pan-UK Biobank) are copied server-side. `manifest/manifest.lock.json` records URL,
access date, version, sha256, size, licence and S3 key, and is committed.
**Why.** The laptop has about 18 GB free; the raw set is larger. Versioning means a raw
object cannot be silently overwritten.
**Assumes.** The publisher's file does not change under a fixed URL. Where it can (HGNC
is a rolling file), the manifest pins by date and checksum.
**Can mislead.** A checksum proves we have the bytes we fetched, not that the publisher's
file is correct.

## D003 — Commercial-compatible licences only (2026-12-17)

**Decision.** The project may become commercial, so sources restricted to
non-commercial use are excluded: DrugBank (CC BY-NC), IEU OpenGWAS (non-commercial
EULA), UCSC liftOver binary and chain files, 23andMe summary statistics. FinnGen is
excluded as ambiguous ("not intended to serve as a basis for product development"), and
its androgenic alopecia endpoint is female-only with about 300 cases in any case.
**Known soft spot.** Yap 2018 summary statistics are under EBI Terms of Use, which
neither prohibit nor explicitly grant commercial use. Owner has noted this and is not
acting on it now. This is my reading of licence text, not legal advice.

## D004 — Reuse Open Targets 26.12, pinned (2026-12-17)

**Decision.** Milestone 1 reuses Open Targets Platform release 26.12 (CC0) for credible
sets, locus-to-gene (L2G) scores and, later, colocalisation and tractability. We do not
run our own fine-mapping in Milestone 1.
**Why.** It is the fastest route to a credible list and avoids the largest source of
error for a newcomer (LD reference mismatch in fine-mapping).
**Assumes.** Open Targets' pipeline is correct for this trait.
**Can mislead.**
- Only the Jiang 2021 studies were fine-mapped from full statistics (SuSiE-inf with
  out-of-sample LD). Everything else, including all of Yap 2018 and every chrX credible
  set, is PICS built from published top hits: the weakest tier.
- L2G is trained partly on known drug targets, so it favours well-studied genes.
- Scores and credible-set IDs change between releases. Never mix releases; join on
  (study, lead variant), not on stored credible-set IDs.
**[contestable]** A geneticist with UK Biobank access would fine-map Yap directly with
in-sample LD. We cannot (application-gated).

## D005 — Milestone 1 has no independent replication cohort (2026-12-17)

**Statement.** Every large dataset used here is the same roughly 200,000 UK Biobank
men, self-reporting one of four pictures: Yap 2018, Jiang 2021, Pan-UK Biobank, Neale
lab, Kichaev 2018, both exome studies (Backman 2021, Henne 2023), the Choi 2024 TWAS,
and the UK Biobank fine-mapping behind the Ober-Reynolds scalp atlas gene list.
No independent replication cohort is publicly available to a commercial project: the
independent data (23andMe) is gated to academic and nonprofit use, and the other cohorts
are small or have no deposited statistics.
**Consequence.** An association in this project has been observed once, in one cohort,
with one self-reported phenotype. Counting it several times because several files
contain it would be an error; locus collapsing (D016) exists to prevent that.

## D006 — Cross-dataset agreement is a parsing consistency check, nothing more (2026-12-17)

**Decision.** Comparing Yap, Pan-UK Biobank, Jiang and Open Targets lead variants for
matching position, alleles and direction is named and reported as a *parsing consistency
check*. It tests our build conversion, allele orientation and sign conventions. It says
nothing about whether an association is real.
**Why.** Same men (D005). The owner corrected an earlier plan that called this
"verification".
**How it is compared.** Sign and rank of Z-scores only. Effect scales differ (Yap: 1-4
score; Pan-UK Biobank: logistic one-pattern-versus-rest; Neale: linear on 0/1), and
pattern 1 is the non-bald category so its sign is reversed.

## D007 — Yap chrX effect sizes are stored as reported; no halving (2026-12-17)

**Decision.** Apply no rescaling to Yap chrX `BETA`/`SE`. Flag them
`effect_scale = "male_0_2_dosage"`. Assert the scale on the full file at normalization.
**Background.** The Yap README and Methods say BOLT-LMM coded men 0/2 on chrX and
"hence, the per-allele effect size is half the reported effect size". An earlier plan
took that literally and halved. Verification showed that is wrong for our purposes:
- Under 0/2 coding the reported beta is per dosage unit. A carrier man has dosage 2, so
  carrier versus non-carrier differs by 2 x beta. Halving matches no coding of the data.
- Standard errors identify the scale. For a quantitative trait,
  `SE ~ sigma / sqrt(N * var(genotype))`. Solving for sigma on common SNPs gives 0.984
  on autosomes (variance 2pq), and on non-PAR chrX 0.993 if variance is 4pq (0/2 coding)
  but 0.702 if 2pq. In the pseudo-autosomal region, where men are truly diploid, 2pq
  gives 0.995: an internal control in the same file.
- So reported chrX betas are already on the convention that makes them comparable to
  autosomal per-allele betas (hemizygous man treated like a homozygous woman).
**Caveat.** This contradicts the literal wording of the authors' own README. It rests on
arithmetic from their data. Only the authors can settle it definitively.
**Mitigation.** Milestone 1 ranks by Z-score and gene-assignment evidence, never by
effect size, so no result depends on this scale.
**Also.** Pan-UK Biobank and Neale appear to use 0/2 coding too (from allele counts and
standard errors), but neither documents it. Treated as unverified.

## D008 — chrX is covered in Milestone 1 with lower-confidence evidence (2026-12-17)

**Decision.** chrX is a first-class path. Evidence comes from Open Targets' PICS
credible sets plus signals derived directly from Yap's raw chrX statistics by distance
clumping. All chrX evidence is labelled lower-confidence. Our own chrX fine-mapping
waits for Milestone 2.
**Why.** The androgen receptor locus (Xq12) is the strongest signal and the main
positive control, and chrX carries about 9% of SNP heritability. Open Targets has no
fine-mapping from full statistics on chrX for this trait.
**Can mislead.** Distance clumping without LD cannot separate independent signals from
one signal's LD shadow. Around AR/EDA2R, LD is extreme: 21 of Yap's 26 chrX COJO SNPs
sit between Xp11.21 and Xq12, and several have joint effects with flipped signs.

## D009 — Regrowth evidence is its own axis (2026-12-17)

**Decision.** Each gene gets two separately scored axes, presented side by side and
never combined into one number:
1. **Genetic axis:** does human genetics link this gene to who goes bald?
2. **Regrowth axis:** is there evidence that changing this gene's activity changes hair
   growth? Four tiers, strongest first:
   - R1 human clinical (a drug or intervention changed hair count in people, in either
     direction; human genetic conditions with excess or absent hair)
   - R2 human follicle ex vivo (perturbation in cultured human follicles, dermal papilla
     cells or organoids)
   - R3 animal (knockout, overexpression or drug changing the hair cycle)
   - R4 scalp single-cell localisation (expressed, or regulatory elements open, in
     dermal papilla or follicle stem cells)
**Why.** A GWAS answers "who goes bald". The project needs "what regrows hair". A gene
with strong genetics and no regrowth evidence must be visibly different from one with
both.
**Can mislead.**
- R4 only shows the gene is in the right cell. The scalp atlas has no androgenetic
  alopecia donors, and its baldness gene list derives from UK Biobank fine-mapping, so
  that list belongs on the genetic axis, not here.
- R3: mouse hair cycles are synchronised and translate poorly to human scalp.
- Literature curation is biased toward famous genes. Absence of regrowth evidence
  usually means "not studied".
**Every regrowth claim carries a citation and a verified identifier** (PMID, NCT
number), per the identifier rule in CLAUDE.md.

## D010 — ChEMBL in a separable layer (2026-12-17)

**Decision.** ChEMBL-derived columns (CC BY-SA 3.0) live in their own tables, joined at
report time, so the ranking can be distributed without them.
**Why.** Share-alike attaches to redistributed adaptations. Internal use is unaffected.

## D011 — Liftover with Ensembl chain files and our own implementation (2026-12-17)

**Decision.** GRCh37 to GRCh38 conversion uses Ensembl's `GRCh37_to_GRCh38.chain.gz`
with a small vectorised implementation in `aga.liftover`, cross-checked in tests against
the independent `liftover` package and against variants with known positions in both
builds.
**Why.** UCSC's tool and chain files are non-commercial. A vectorised implementation
handles 19 million rows quickly and keeps the logic inspectable.
**Asserted.** Unmapped positions are counted and reported, never dropped silently.
Positions that land on the reverse strand have their alleles complemented and are
flagged. A position that maps to a different chromosome is rejected.
**Can mislead.** Liftover moves coordinates; it does not check that the reference base
is the same in both builds. See D012.
**[contestable]** Many groups avoid liftover by re-calling against GRCh38 or using only
harmonised files. Yap has no harmonised file.

## D012 — Allele checks without a reference genome file (2026-12-17) [contestable]

**Decision.** Milestone 1 does not download the 3 GB reference genomes to verify the
reference base of every variant. Instead:
- Yap alleles are checked against Pan-UK Biobank `ref`/`alt` at the same GRCh37
  position (same genotype data underneath, and Pan-UK Biobank states its reference
  allele).
- After liftover, variants are checked against Open Targets' GRCh38 variant IDs for the
  credible-set variants we actually use.
**Why.** These check exactly the joins the pipeline depends on, at a fraction of the
cost.
**Risk.** A variant outside both reference sets is unchecked. Such variants are flagged
`allele_check = "unchecked"` and are not used as evidence without it.
**A geneticist would likely** run a full reference-base check. Revisit in Milestone 2.

## D013 — Yap chrX indels with placeholder alleles are quarantined (2026-12-17)

**Decision.** Yap rows whose alleles are the literal letters `Y`/`Z` (chrX indels) keep
their statistics but get `allele_status = "placeholder"`. Real alleles are parsed from
the variant ID; which is the effect allele is recorded as unknown. They can show a
signal exists at a position but cannot contribute a direction.
**Why.** Which placeholder means the insertion is undocumented. Two of these indels are
among the strongest AR/EDA2R signals, so dropping them would hide real signal, and
guessing would invent a direction.

## D014 — P-values stored as -log10(p), computed from Z (2026-12-17)

**Decision.** Every summary-statistics table stores `z = beta / se` and
`neglog10_p` computed from `z` with a formula that is accurate in the far tail. Source
p-value strings are kept only for audit.
**Why.** Yap has p-values near 1e-1951, which become 0 as a 64-bit float.
**Assumes.** A normal approximation for the test statistic, which is what BOLT-LMM's
infinitesimal-model p-value uses. We use `P_BOLT_LMM_INF`'s model because `BETA`/`SE`
belong to it.

## D015 — Gene identifiers: unversioned Ensembl IDs on Ensembl 116 (2026-12-17)

**Decision.** The canonical gene key is the unversioned Ensembl gene ID, validated
against the Open Targets 26.12 target index (Ensembl 116) and HGNC. Symbols are display
only.
**Asserted.** One Ensembl ID per row; symbol-to-ID mappings that are one-to-many or
many-to-one fail loudly and are resolved by an explicit, reviewed table.
**Why it matters here.** Sources sit on different annotation vintages (GTEx v10 on
GENCODE 39, GTEx v11 on 47, Open Targets on 50), and the scalp atlas gives symbols only.

---

## D016 — Locus collapsing: lead variants within 250 kb, single linkage (2026-12-17) [contestable]

**What it does.** Thirty-four studies of the same trait each report their own
association signals, and most are the same biological association seen again. Before
counting or ranking anything we group signals into *loci* so each association is
counted once. Two signals are linked if their lead variants are on the same chromosome
and at most 250 kb apart; links are transitive, so a chain of signals forms one locus.

**Inputs.** (a) The 1,548 Open Targets 26.12 credible sets of the 34 studies. (b) 636
"raw clumps" from Yap's own statistics: take the most significant variant, absorb every
genome-wide significant variant within 250 kb, repeat. Raw clumps exist because Open
Targets holds Yap only as 350 published top hits, and Yap is the only dense chrX data
(D008). A raw clump has no fine-mapping and no gene scores.

**Result.** 2,184 signals collapse into 578 loci (39 on chrX). 378 loci contain both
kinds of signal, 164 only raw clumps, 36 only credible sets.

**How it can mislead.**

- *The count depends on the window.* 836 loci at 50 kb, 741 at 100, 578 at 250, 388 at
  500, 340 at 1,000. There is no plateau, so "578 loci" is a convention, not a
  measurement. It is the number of groups this rule makes.
- *Over-merging.* Chaining produces four loci whose lead variants span more than 1 Mb
  (largest 1.34 Mb at 1p12). Such a locus can hold several distinct causal genes. Gene
  assignment therefore stays per credible set; the locus is only a counting unit.
- *Under-merging, worst on chrX.* Raw clump leads are more than 250 kb apart by
  construction, so two adjacent raw clumps never link to each other. Around the
  androgen receptor, chrX 62.5-70.0 Mb is one unbroken 7.5 Mb run of significant
  variants (low recombination next to the centromere, plus an association at
  p ~ 1e-1998 whose correlated neighbours stay significant very far away). The rule
  cuts it into 16 "loci", 12 of them raw-clump-only. These are almost certainly echoes
  of the AR/EDA2R signal, not 16 associations. A second chrX run (53.2-58.5 Mb) is cut
  the same way.
- *Most raw-only loci are shoulders, not discoveries.* 122 of the 164 raw-only loci
  (102 autosomal, 20 chrX) lie within 500 kb of a stronger raw clump in a neighbouring
  locus. The clumping rule absorbs 250 kb either side of a strong lead, and significant
  variants just beyond that become a new clump that by construction links to nothing.
  Only 42 raw-only loci are isolated. So "164 loci Open Targets lacks" would be a false
  reading; at most about 42 are candidates for that, and the 578 total is inflated by
  the same mechanism. (500 kb is a rough proxy here, not a statistical test.)
- *Distance is a stand-in for correlation.* The correct criterion is linkage
  disequilibrium (whether variants are inherited together), which needs a genotype
  reference panel we have not acquired. Planned for Milestone 2 with fine-mapping.
- *Raw-only loci are weak.* 93 of the 140 autosomal raw-only loci peak below
  p = 1e-10, i.e. just over the threshold, in a single study, with no replication
  possible (D005).

**The alternative, and why it is not the default.** Linking raw significant variants
whenever the gap between neighbours is under 250 kb gives 400 Yap regions and puts the
whole 7.5 Mb AR block in one. That removes the chrX fragmentation but creates 26
regions over 1 Mb, each too wide to say anything about a gene. Neither rule is right
without LD. A statistical geneticist would reasonably prefer LD-based clumping or
conditional analysis (as Yap did: 624 conditionally independent variants), and would
treat the chrX pericentromeric block as a single region to be dissected by conditional
analysis.

**Independent review (2026-12-17).** A separate agent recomputed the signal and locus
tables from the Parquet files with its own code: every count above reproduced, and
shuffling the input rows gave identical output. It also confirmed the builds agree:
all 350 Yap credible-set leads sit on a Yap row at the same GRCh38 position, against
14 when compared with Yap's original GRCh37 positions. Defects it found (L2G rank
computed per file, NaN p-values able to lead a clump, a null study type passing the
GWAS check, incomplete cache key, misleading sensitivity label) are fixed with tests.
Known and not yet fixed: acquisition trusts one directory listing for the file count,
does not notice an edited URL for an already-fetched file, and resumes a partial
download on size alone when the server sends no ETag.

**Update 2026-12-18: shared-variant linking on, shoulders flagged.** With all 20
credible-set member files acquired (46,525 member rows for our 1,548 sets; every set
has members and contains its own lead), signals that share a credible-set variant are
also linked. This adds only 3 links: 578 -> 575 loci. One of them extends the
chromosome 17 locus to 1.81 Mb (17q21.31, a known inversion region where variants stay
correlated over more than a megabase), so there are now five loci with leads spanning
over 1 Mb.

Owner was offered three options for the raw-clump fragmentation; proceeding with
"keep the rule, flag shoulders" pending objection. A raw-only locus within 500 kb of a
stronger raw clump in another locus gets `shoulder_of = <that locus>`. Nothing is
deleted or merged. Result: 122 of 164 raw-only loci flagged, 42 isolated; 453 loci
not flagged (19 on chrX). In the chrX 62-70 Mb block, 12 of 18 loci are flagged.
The flag is a distance heuristic and will also catch a genuine second signal that
happens to sit near a stronger one; it marks "do not count separately without more
evidence", not "false".

## D017a — All data lives in S3; this computer holds only a cache (2026-12-18)

Owner decision. Raw files stream from the source straight into S3 in 32 MB pieces held
in memory; nothing from them is written to local disk, and checksums are computed by
reading the object back from S3 (so the manifest describes what S3 holds). Derived
tables are built locally for speed and copied to `derived/` in the same bucket after
every `aga normalize` / `aga loci` (`aga pull` restores them). Large downloads may be
run from a temporary cloud machine with access to this one bucket; it is deleted
afterwards and the manifest it produced is copied back.

## Planned (recorded now so they are not forgotten; detailed when implemented)

- **D017 — Rank by confidence in the gene assignment, not by p-value or effect size.**
  Drug-success studies (Minikel 2024) find success tracks causal-gene confidence, not
  effect size. [contestable]
- **D018 — A missing colocalisation is "no information", never evidence against.** We
  have leg and suprapubic skin, not scalp, and eQTL studies systematically miss the kind
  of genes GWAS hits sit near.
- **D019 — Transparent tiers, not a learned score.** [contestable]
- **D020 — Androgen-adjacent genes are labelled, not penalised.**

---

## Status

- 2026-12-17: Research and identifier verification complete
  (`docs/identifier-verification.md`). Step 2 (environment, skeleton, docs) complete.
- 2026-12-17: Step 3 (acquisition) partly complete. In S3 and the manifest, marked
  complete: Yap sumstats + README, Open Targets 26.12 study / credible_set /
  l2g_prediction / target / disease, Ensembl chain, HGNC, Pan-UKB phenotype manifest.
  **Not yet acquired:** Open Targets credible_set_variant (1 of 20 files), Jiang raw
  (x2), Pan-UKB per-variant files (x4). The EBI mirror delivers about 1 MB/s; downloads
  resume across runs (`aga acquire` is idempotent).
- 2026-12-17: Step 4 (normalization) complete for Yap (19,094,784 rows, all assertions
  pass, 0/2 chrX dosage confirmed), the gene index (78,733 genes) and Open Targets
  (counts equal the verified values). **Not yet run**, waiting on downloads: Pan-UKB
  normalization, the Jiang chromosome-set check, the Yap vs Pan-UKB allele check (D012)
  and the parsing consistency check (D006).
- 2026-12-17: Step 5 (locus collapsing) run with distance linking only: 2,184 signals
  -> 578 loci. See D016 for what that number does and does not mean. Stopped here for
  owner review.
- 2026-12-18: Step 3 complete: every declared source is in S3 and the manifest (D017a).
  Jiang confirmed autosomes-only on the full files (11,831,804 rows each). Step 5
  re-run with shared-variant linking and shoulder flags: 575 loci, 453 not flagged.
  Still running: Pan-UKB normalization, then the allele check (D012) and the parsing
  consistency check (D006).
- 2026-12-18: Step 4 complete. All four Pan-UKB tables normalized (23,822,482 rows
  each; 520 mirrored insertion/deletion rows per table kept out of joins). Parsing
  consistency check (D006) and allele check (D012) passed for all four patterns:
  on autosomes 14,520,080 of 18,036,864 Yap variants have alleles confirmed against
  Pan-UKB (80.5%), 17,811 conflict (0.10%), 3,498,973 unchecked (3,113,956 of them
  rarer than 0.1%; 7 genome-wide significant). On chrX 462,689 confirmed (48.1%),
  595 conflict, 499,356 unchecked (372,246 rare; 817 genome-wide significant, which
  therefore rest on Yap alone). Allele frequency agreement 100% (autosomes) and 99.85%
  (chrX); sign agreement where both are significant 100% and 99.98%, with pattern 1
  reversed as predicted. None of this is replication (D005). Derived tables mirrored
  to S3.
