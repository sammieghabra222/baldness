# Glossary

Plain-language definitions, in the order you are likely to meet them. Each entry ends
with how the idea can mislead.

## The basics

**Variant / SNP.** A position in the genome where people differ. A SNP is a
single-letter difference; an indel is a small insertion or deletion.

**Allele.** One of the versions of a variant (for example `A` or `G`). The **reference
allele** is the one in the reference genome; the **alternate allele** is the other.
The **effect allele** is the one a study's effect size refers to. *Misleads when:* two
sources pick different effect alleles for the same variant. The effect sign flips, and
nothing in the numbers warns you.

**Genome build.** A version of the reference genome's coordinate system. GRCh37 (also
called hg19) and GRCh38 (hg38) number the same DNA differently. *Misleads when:* two
tables on different builds are joined by position. Most rows silently fail to match and
a few match the wrong variant.

**Liftover.** Converting coordinates between builds using a chain file (a map of which
stretches correspond). Some positions do not convert, and some land on the opposite
strand.

**Strand flip.** DNA has two complementary strands (A pairs with T, C with G). If a
variant is described on the other strand, `A/G` becomes `T/C`. **Palindromic** variants
(`A/T` or `C/G`) look the same on both strands, so a flip cannot be detected from the
letters alone.

**rsID.** A catalogue name for a variant (for example `rs2292861`). *Misleads when:*
used as a join key. rsIDs get merged, retired, and can map to several positions.

**Gene identifiers.** A **symbol** (`AR`) is human-friendly but changes over time and
can collide. An **Ensembl gene ID** (`ENSG00000169083`) is stable. A version suffix
(`.12`) changes with each annotation release. **HGNC** is the body that assigns official
symbols.

## Association studies

**GWAS (genome-wide association study).** Tests millions of variants, one at a time,
for a statistical association with a trait. Output is **summary statistics**: per
variant, an effect size, its standard error and a p-value. *Misleads when:* read as
"this variant causes the trait". It usually only tags a nearby causal variant.

**Genome-wide significance.** The conventional threshold p < 5e-8, which corrects for
the roughly one million independent tests in a genome.

**Effect size (beta).** How much the trait changes per copy of the effect allele. Its
scale depends on how the trait was coded (a 1-4 score, a yes/no outcome, log-odds), so
betas from different studies are often not comparable.

**Z-score.** Beta divided by its standard error. Scale-free, so it is the safe quantity
to compare across studies of the same people.

**LD (linkage disequilibrium).** Nearby variants are inherited together, so their
associations are correlated. One real signal lights up hundreds of neighbours. This is
why a GWAS hit is a region, not a variant.

**Locus.** A genomic region containing one or more association signals. There is no
single agreed definition, which is why papers report different locus counts for the
same data.

**Lead variant.** The most significant variant in a signal.

**Conditional analysis (COJO).** A method that asks, after accounting for the lead
variant, is there a second independent signal nearby? Yap 2018's "624" are SNPs chosen
this way. They are not 624 separate regions.

**Winner's curse.** Effect sizes of freshly discovered hits are biased upward, most of
all for those that barely passed the threshold.

**Heritability.** The share of trait variation explained by genetic differences.
**SNP heritability** counts only what measured common variants explain.

**Polygenic.** Influenced by very many variants of small effect. Baldness is extremely
polygenic, which means almost every gene is near some hit and "has a GWAS hit nearby"
carries little information by itself.

**Replication.** Finding the same association in a different group of people. Without
it, a hit could be an artefact of one cohort. *In this project:* every large dataset is
the same UK Biobank men, so nothing here is replication.

## From variant to gene

**Clumping (by distance).** Reducing thousands of significant variants to a few
representatives: keep the most significant, discard its neighbours within a window,
repeat. *Misleads when* the window is the wrong size for the region: too small and one
association is counted several times (our chrX AR region), too large and neighbours
that are truly separate are swallowed. Real clumping uses LD, not distance.

**Single linkage.** A grouping rule: A joins B's group if A is close to *any* member.
Groups can therefore grow into long chains whose two ends are far apart. *Misleads
when* a chain is read as one biological unit.

**Raw clump (this project).** A distance clump of Yap's own genome-wide significant
variants. It says only "there is an association here in Yap's data". No fine-mapping,
no gene scores. See decisions D016.

**Fine-mapping.** Statistical methods that, within a locus, estimate the probability
each variant is the causal one, using the LD pattern.

**Credible set.** The output of fine-mapping: a set of variants that together have (say)
a 95% probability of containing the causal variant. Smaller is better.

**SuSiE / SuSiE-inf.** Fine-mapping methods that work from full summary statistics plus
an LD matrix. Reliable only if the LD matrix matches the people in the GWAS.

**PICS.** A cruder approximation that builds a credible set from only the lead variant
and reference LD. It is what Open Targets uses when a study has no usable full
statistics. Treat as lower confidence.

**Variant-to-gene problem.** Most GWAS hits lie outside genes, in DNA that regulates a
gene that may be hundreds of thousands of letters away. Deciding which gene a hit acts
through is the hardest and most error-prone step.

**Nearest gene.** The simplest answer: pick the closest gene. Right more than half the
time, which makes it a strong baseline.

**L2G (locus-to-gene).** Open Targets' machine-learned score (0 to 1) for how likely
each nearby gene is the causal one for a credible set. Uses distance, molecular QTL
evidence, coding variants and enhancer links. *Misleads when:* compared across loci or
across releases, or when read as a probability. It is partly trained on known drug
targets, so it favours well-studied genes.

**eQTL (expression quantitative trait locus).** A variant associated with how much a
gene is expressed in some tissue. If a GWAS variant is also an eQTL for a gene, that
gene becomes a suspect. *Misleads when:* the tissue is wrong (we have leg skin, not
scalp), or when the overlap is a coincidence of LD.

**pQTL / sQTL.** The same idea for protein levels and RNA splicing.

**Colocalization.** A test of whether a GWAS signal and an eQTL signal share the same
causal variant, as opposed to two different variants that happen to be close. Reported
as probabilities: H4 = shared, H3 = distinct. *Misleads when:* low H4 is read as
evidence against a gene. It usually just means low power or the wrong tissue.

**TWAS (transcriptome-wide association study).** Predicts gene expression from genotype
and tests the predicted expression against the trait. *Misleads when:* a hit is read as
naming a gene. Neighbouring genes share regulatory variants, so TWAS hits come in
clusters and nominate a region.

**Mendelian randomization (MR).** Uses genetic variants as a natural experiment to ask
whether changing an exposure (for example a protein level) would change an outcome.
Needs three assumptions: the variants affect the exposure, they are not confounded, and
they affect the outcome only through the exposure. The last is untestable with few
variants. The published MR literature on baldness is weak.

**Burden test.** Groups rare damaging variants in a gene and tests them together. When
positive it points directly at a gene and often gives direction of effect.

**Direction of effect.** Whether more or less of a gene's activity raises risk. Needed
to know whether a drug should inhibit or activate. Unknown for most GWAS-only genes.

**Pleiotropy.** One gene or variant affecting several traits. Relevant to side effects.

## The X chromosome

**Hemizygous.** Men have one X chromosome, so they carry one copy of each X variant,
not two.

**0/2 coding.** A convention where a man carrying an X allele is given dosage 2 (as if
he were a woman with two copies). Under it, a reported effect is per dosage unit, and
the carrier-versus-non-carrier difference in men is twice the reported effect. Yap, and
empirically Pan-UK Biobank and Neale, use this convention. See D007.

**PAR (pseudo-autosomal region).** The tips of X that pair with Y. Men have two copies
there, so the hemizygous rules do not apply.

## Drugs

**Target.** The molecule (usually a protein) a drug acts on.

**Tractability / druggability.** Whether a target can plausibly be hit by a drug of a
given kind. It is an assessment of feasibility, not of whether hitting it would help.

**Modality.** The kind of drug: small molecule, antibody, RNA therapeutic (siRNA,
antisense), or degrader (PROTAC).

**Clinical precedence.** A drug against this target has already reached trials or
approval, for any disease.

## Hair biology

**Miniaturization.** The progressive shrinking of follicles in balding scalp; thick
terminal hairs become fine vellus hairs.

**Anagen / catagen / telogen.** The growth, regression and resting phases of the hair
cycle.

**Dermal papilla.** A cluster of specialised cells at the follicle base that instructs
it to grow. The cell type where baldness genetics is most enriched.

**Onset versus reversal.** A GWAS finds genes affecting whether a man goes bald. That
is a different question from which genes can regrow hair in an already-bald scalp. This
project keeps them as two separate evidence axes.
