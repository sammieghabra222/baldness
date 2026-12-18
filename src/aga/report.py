"""Build the offline dashboard: one self-contained HTML file that shows everything.

What this step does
-------------------
Reads the tables the pipeline has already written (loci, regions, gene evidence,
regrowth evidence, tractability, candidates, the checks) and packs them, as JSON, into
a single HTML file together with hand-written CSS and JavaScript. Opening that file
from disk gives seven views (overview, genome map, region detail, candidates, gene
detail, regrowth evidence browser, data and checks) plus a glossary.

Why
---
The tables are the deliverable, but nobody can judge 2,000 genes from Parquet files.
The dashboard is a way to look at the same numbers; it computes nothing new except a
few display aids that are labelled as such (see "Display-only derivations" below).

Assumptions
-----------
- The upstream tables are correct. This module checks their schemas and that their
  gene IDs exist in the gene index; it does not re-derive any evidence.
- All tables are GRCh38 and Open Targets 26.12, as their own builders assert.

How it can mislead
------------------
- A picture looks more certain than a table. Every view therefore carries a "what this
  shows / how it can mislead" note, and those notes matter more than the charts.
- Display-only derivations:
  * The "skyline" behind the genome map is the strongest Yap 2018 association in each
    500 kb bin. It is a backdrop, not a list of findings.
  * A locus without a raw-scan p-value is drawn using the p-value of the lead variant
    of one of its credible sets (possibly a different study with a different trait
    coding) and is marked as such; if there is none it is drawn in a separate strip.
  * Credible-set variants with posterior probability under 0.01 are not embedded
    (counted in the build report).
- Agreement between studies is never replication here: every large dataset is the
  same UK Biobank men.

Licence separation
------------------
Known pharmacology (``data/evidence_chembl``) is share-alike (CC BY-SA 3.0). It is
embedded in its own JSON block and shown in its own labelled section.
``run(include_chembl=False)`` builds a dashboard without that block.

No network
----------
The HTML makes no network request: no CDN, no fonts, no fetch. A Content-Security-
Policy header in the page forbids it. Citations are ordinary links the reader may
choose to click. The manifest's storage keys, bucket name and version ids are never
embedded.

Entry point: ``run(log=print) -> dict``.
"""

from __future__ import annotations

import json
import re
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import polars as pl

from aga import config

ASSETS_DIR = Path(__file__).parent / "report_assets"
REPORTS_DIR = config.REPO_ROOT / "reports"

#: Bin width of the genome-wide backdrop of Yap 2018 associations.
SKYLINE_BIN_BP = 500_000
#: Bins whose strongest association is weaker than this are not embedded.
SKYLINE_MIN_NEGLOG10_P = 3.0
#: The zoomed chrX window around the androgen receptor, and its finer bin width.
XZOOM = ("X", 61_000_000, 71_000_000)
XZOOM_BIN_BP = 20_000
XZOOM_MIN_NEGLOG10_P = 2.0
#: Credible-set variants below this posterior probability are not embedded.
MIN_EMBEDDED_PP = 0.01
#: Chromosomes drawn on the genome map, in order.
MAP_CHROMS = [str(i) for i in range(1, 23)] + ["X"]
#: Soft size target for the HTML file; exceeding it is reported, not fatal.
SIZE_TARGET_BYTES = 15 * 1024 * 1024

CHEMBL_LABEL = "ChEMBL-derived, CC BY-SA 3.0"


@dataclass(frozen=True)
class ReportPaths:
    """Where the dashboard reads from and writes to. Tests point this at a temp dir."""

    data_dir: Path
    glossary: Path
    manifest_lock: Path
    out: Path

    @classmethod
    def default(cls) -> ReportPaths:
        return cls(
            data_dir=config.DATA_DIR,
            glossary=config.REPO_ROOT / "docs" / "glossary.md",
            manifest_lock=config.MANIFEST_LOCK,
            out=REPORTS_DIR / "dashboard.html",
        )


# name -> (path relative to data_dir, columns the dashboard needs, views that use it)
TABLES: dict[str, tuple[str, list[str], str]] = {
    "genes": (
        "normalized/genes/genes.parquet",
        ["gene_id", "symbol", "biotype", "chrom", "start", "end", "strand", "tss"],
        "region detail, genome map",
    ),
    "studies": (
        "normalized/opentargets/studies.parquet",
        [
            "study_id",
            "trait",
            "first_author",
            "publication_date",
            "pubmed_id",
            "n_samples",
            "n_cases",
            "has_sumstats",
            "cohorts",
        ],
        "region detail, data and checks",
    ),
    "credible_sets": (
        "normalized/opentargets/credible_sets.parquet",
        ["credible_set_id", "study_id", "lead_variant_id", "quality_controls"],
        "region detail",
    ),
    "l2g": (
        "normalized/opentargets/l2g.parquet",
        ["credible_set_id", "gene_id", "l2g_score", "rank_in_credible_set"],
        "region detail",
    ),
    "cs_variants": (
        "normalized/opentargets_variants/credible_set_variants.parquet",
        ["credible_set_id", "variant_id", "pos", "posterior_probability", "neglog10_p"],
        "region detail",
    ),
    "signals": (
        "loci/signals.parquet",
        [
            "signal_id",
            "source",
            "study_id",
            "chrom",
            "lead_pos",
            "lead_variant_id",
            "method",
            "confidence",
            "neglog10_p",
            "start",
            "end",
            "n_variants",
            "locus_id",
        ],
        "genome map, region detail",
    ),
    "loci": (
        "loci/loci.parquet",
        [
            "locus_id",
            "chrom",
            "lead_min",
            "lead_max",
            "n_signals",
            "n_studies",
            "best_confidence",
            "max_neglog10_p",
            "raw_only",
            "shoulder_of",
        ],
        "genome map",
    ),
    "regions": (
        "evidence/regions.parquet",
        [
            "region_id",
            "chrom",
            "start",
            "end",
            "lead_span",
            "n_loci",
            "n_signals",
            "n_studies",
            "max_neglog10_p",
            "best_confidence",
            "raw_only",
            "is_wide",
            "is_chrom_x",
            "manual_block",
            "locus_ids",
        ],
        "genome map, region detail",
    ),
    "gene_locus": (
        "evidence/gene_locus.parquet",
        [
            "gene_id",
            "symbol",
            "region_id",
            "evidence_type",
            "genetic_tier",
            "best_l2g",
            "n_credible_sets",
            "n_rank1",
            "n_studies",
            "n_publications",
            "best_confidence",
            "is_top_gene",
            "top_competitor_gene_id",
            "top_competitor_symbol",
            "top_competitor_l2g",
            "l2g_margin",
            "is_near_tie",
            "tss_distance_bp",
            "proximity_rank",
            "proximity_basis",
        ],
        "region detail, gene detail",
    ),
    "candidates": (
        "evidence/candidates.parquet",
        [
            "gene_id",
            "symbol",
            "biotype",
            "chrom",
            "universe_source",
            "evidence_quadrant",
            "evidence_quadrant_strict",
            "rank_genetic",
            "rank_genetic_non_androgen",
            "is_androgen_pathway",
            "androgen_pathway_role",
            "on_chrom_x",
            "flags",
            "plain_language_note",
            "has_genetic_evidence",
            "genetic_tier",
            "best_l2g",
            "n_regions",
            "n_credible_sets",
            "n_publications",
            "n_studies",
            "max_neglog10_p",
            "best_region_id",
            "has_near_tie",
            "top_competitor_symbol",
            "top_competitor_l2g",
            "has_regrowth_evidence",
            "regrowth_best_tier",
            "regrowth_best_literature_tier",
            "regrowth_n_r1",
            "regrowth_n_r2",
            "regrowth_n_r3",
            "regrowth_n_r4",
            "regrowth_n_r3_literature",
            "regrowth_n_r3_mouse_terms",
            "regrowth_n_counted",
            "regrowth_n_not_counted",
            "regrowth_n_literature_sources",
            "regrowth_has_aga_context",
            "regrowth_n_activity_helps_hair",
            "regrowth_n_activity_harms_hair",
            "regrowth_has_conflicting_direction",
            "regrowth_has_negative_result",
            "regrowth_summary",
            "in_tractability_table",
            "sm_category",
            "sm_tier",
            "ab_category",
            "ab_tier",
            "protac_category",
            "protac_tier",
            "other_clinical_category",
            "other_clinical_tier",
            "is_membrane",
            "is_secreted",
            "safety_event_count",
            "genetic_constraint",
        ],
        "candidates, gene detail",
    ),
    "tractability": (
        "evidence/gene_tractability.parquet",
        [
            "gene_id",
            "sm_buckets_true",
            "ab_buckets_true",
            "protac_buckets_true",
            "other_clinical_buckets_true",
            "mouse_ko_score",
            "paralog_identity_score",
            "safety_events",
            "safety_events_on_inhibition",
            "safety_events_on_activation",
            "target_classes",
            "uniprot_locations",
        ],
        "gene detail",
    ),
    "evidence": (
        "evidence/regrowth_evidence.parquet",
        [
            "evidence_id",
            "gene_id",
            "symbol",
            "tier",
            "evidence_kind",
            "direction",
            "context",
            "is_androgen_pathway",
            "model",
            "intervention",
            "finding",
            "source_pmid",
            "source_doi",
            "source_url",
            "source_title",
            "source_year",
            "supporting_quote",
            "curator_note",
            "verification",
            "verification_note",
            "origin",
            "counted",
            "not_counted_reason",
        ],
        "regrowth evidence, gene detail",
    ),
    "mouse": (
        "evidence/regrowth_mouse.parquet",
        [
            "gene_id",
            "mouse_gene",
            "mp_id",
            "mp_label",
            "category",
            "counted",
            "is_vibrissa",
            "n_models",
            "n_models_designed_null",
            "example_alleles",
            "direction",
        ],
        "gene detail",
    ),
}

# Share-alike tables, read only when include_chembl is true.
CHEMBL_TABLES: dict[str, tuple[str, list[str], str]] = {
    "pharmacology": (
        "evidence_chembl/gene_pharmacology.parquet",
        [
            "gene_id",
            "n_drugs",
            "n_parent_drugs",
            "n_drugs_single_protein",
            "max_stage",
            "n_approved",
            "modalities",
            "action_types",
            "n_alopecia_drugs",
            "n_aga_drugs",
            "aga_drug_names",
            "top_drugs",
            "has_chemical_probe",
            "n_probes",
            "n_high_quality_probes",
            "probe_names",
        ],
        "gene detail (pharmacology section)",
    ),
    "gene_drug": (
        "evidence_chembl/gene_drug.parquet",
        [
            "gene_id",
            "drug_id",
            "drug_name",
            "drug_type",
            "mechanisms_of_action",
            "action_types",
            "target_types",
            "is_single_protein_target",
            "curation",
            "max_stage",
            "max_stage_rank",
            "is_approved",
            "withdrawal_evidence",
            "has_aga_indication",
            "aga_stage",
            "has_alopecia_indication",
            "alopecia_best_stage",
            "hair_indications",
        ],
        "gene detail (pharmacology section)",
    ),
}

# JSON reports embedded whole (all are small). name -> path relative to data_dir.
REPORTS: dict[str, str] = {
    "loci": "loci/report.json",
    "consistency": "consistency/report.json",
    "genetic": "evidence/genetic_report.json",
    "regrowth": "evidence/regrowth_report.json",
    "tractability": "evidence/tractability_report.json",
    "candidates": "evidence/candidates_report.json",
}

# Terms the dashboard uses that docs/glossary.md may not define yet. The text is
# condensed from the notes of the modules that introduced each term. An entry in
# docs/glossary.md with the same key always wins over an entry here.
EXTRA_TERMS: list[tuple[str, str]] = [
    # Fallbacks, worded after docs/glossary.md, so the build still works without it.
    (
        "Genome build",
        "A version of the reference genome's coordinate system. GRCh37 and GRCh38 number "
        "the same DNA differently. *Misleads when* two tables on different builds are "
        "joined by position: most rows fail to match and a few match the wrong variant.",
    ),
    (
        "Liftover",
        "Converting coordinates between genome builds using a chain file. *Misleads "
        "when* assumed lossless: some positions do not convert, and some land on the "
        "opposite strand.",
    ),
    (
        "Locus",
        "A genomic region containing one or more association signals. *Misleads when* "
        "counted: there is no single agreed definition, which is why papers report "
        "different locus counts for the same data.",
    ),
    (
        "Replication",
        "Finding the same association in a different group of people. *Misleads when* "
        "claimed here: every large dataset in this project is the same UK Biobank men, "
        "so nothing here is replication.",
    ),
    (
        "Raw clump",
        "A distance clump of the genome-wide significant variants of the raw Yap 2018 "
        "scan. *Misleads when* treated as fine-mapped: it says only that there is an "
        "association here, with no credible set and no gene scores.",
    ),
    (
        "Credible set",
        "The output of fine-mapping: a set of variants that together have (say) a 95% "
        "probability of containing the causal variant. *Misleads when* the method is "
        "ignored: a set built from a published top hit knows only one variant.",
    ),
    (
        "SuSiE",
        "A fine-mapping method that works from full summary statistics plus a table of "
        "how variants travel together. *Misleads when* that table comes from other "
        "people than the study, as it does for every set here.",
    ),
    (
        "PICS",
        "A cruder approximation that builds a credible set from only the lead variant "
        "and reference data. *Misleads when* read like a full fine-mapping result; "
        "treat as lower confidence.",
    ),
    (
        "L2G (locus-to-gene)",
        "Open Targets' machine-learned score (0 to 1) for how likely each nearby gene "
        "is the causal one for a credible set. *Misleads when* read as a measured "
        "probability or compared across loci: it leans on distance, has no error bars "
        "and favours well-studied genes.",
    ),
    (
        "Tractability",
        "Whether a target can plausibly be hit by a drug of a given kind. *Misleads "
        "when* read as benefit: it is an assessment of feasibility, not of whether "
        "hitting the target would help hair, and it carries no direction.",
    ),
    (
        "Modality",
        "The kind of drug: small molecule, antibody, RNA therapeutic or degrader "
        "(PROTAC). *Misleads when* evidence for one kind is read as evidence for "
        "another.",
    ),
    (
        "-log10(p)",
        "How surprising an association would be if there were no real effect, on a "
        "scale where bigger is stronger: 8 means p = 1e-8, 100 means p = 1e-100. "
        "*Misleads when* read as effect size or importance: it grows with sample size "
        "and with how common a variant is, and the strongest signal is not the best "
        "drug target.",
    ),
    (
        "Signal",
        "One association reported by one source in one place: either an Open Targets "
        "credible set or a distance clump of the raw Yap 2018 scan. *Misleads when* "
        "counted as separate findings: the same association appears once per study, "
        "and every study here is largely the same men.",
    ),
    (
        "Shoulder",
        "A raw-clump-only locus that sits next to a much stronger locus and is "
        "probably the edge of that neighbour's association, not a finding of its own. "
        "It is flagged and folded into the neighbour's region. *Misleads when* the "
        "flag is read as proof: it is a distance rule, not a conditional analysis.",
    ),
    (
        "Raw-only",
        "A locus (or region) supported only by a distance clump of the raw Yap 2018 "
        "scan, with no fine-mapped credible set. *Misleads when* treated like a "
        "fine-mapped locus: there is no credible set and so no gene score.",
    ),
    (
        "Region",
        "One or more loci reported as a single unit: a locus plus any raw-only "
        "shoulder loci that point at it, or the hand-defined chrX AR block. *Misleads "
        "when* read as one independent association: it is a reporting unit built from "
        "distance rules, and a wide one can hold several causal genes.",
    ),
    (
        "Wide region",
        "A region whose lead variants span more than 800 kb. *Misleads when* its top "
        "gene is taken as the answer: over that distance the top-scoring gene and the "
        "causal gene of a given signal can differ.",
    ),
    (
        "chrX AR block",
        "chrX 62-70 Mb: 18 loci merged into one region because recombination is "
        "nearly absent there and variants megabases apart travel together. *Misleads "
        "when* the genes listed in it are counted as separate findings; the data "
        "cannot tell AR from its neighbours.",
    ),
    (
        "Fine-mapping confidence",
        "How a credible set was made. 3: SuSiE from full summary statistics (with "
        "linkage data from a reference panel, not the study itself). 2: PICS from "
        "summary statistics. 1: PICS from a published top hit only. *Misleads when* "
        "read as confidence in the gene: it describes the variant set, and even level "
        "3 used out-of-sample linkage data.",
    ),
    (
        "Near-tie",
        "The best other gene in the same region has an L2G score within 0.1 of this "
        "gene's. *Misleads when* the 0.1 is treated as a statistical test: L2G has no "
        "error bars, and scores from different credible sets are being compared.",
    ),
    (
        "Proximity-only",
        "A protein-coding gene whose start site is within 250 kb of a region that has "
        "no L2G score. *Misleads when* confused with a score: it says only that the "
        "gene is nearby, and most such genes are bystanders.",
    ),
    (
        "Genetic tier",
        "A rule-based label (G1 strongest to G4 proximity only) for how confidently "
        "the data assign a gene to an association. G1: ranked first in a SuSiE "
        "credible set at L2G of at least 0.5 and scored in two publications. G2: "
        "ranked first at 0.5 or more in some credible set. G3: scored but never first. "
        "G4: nearby only. *Misleads when* read as how good a drug target is, or as "
        "replicated evidence: it ignores effect size and direction, and the two "
        "publications mostly share the same UK Biobank men.",
    ),
    (
        "rank_genetic",
        "An ordering on the genetic axis alone: genetic tier, then best L2G, then "
        "number of regions; ties share a rank. *Misleads when* read as a ranking of "
        "drug targets: it measures how confidently a gene is assigned to a signal and "
        "ignores regrowth evidence, direction and tractability.",
    ),
    (
        "Androgen-pathway label",
        "A hand-picked list of 20 genes (receptor, 5-alpha-reductases, androgen "
        "synthesis, metabolism and transport, closest co-regulators). *Misleads when* "
        "treated as complete: a gene outside it can still act through androgens, and "
        "genes in the chrX block around AR are not on it.",
    ),
    (
        "Regrowth axis",
        "The second, separate line of evidence per gene: whether changing the gene's "
        "activity changes hair growth. *Misleads when* merged with genetic evidence "
        "or read as a ranking; it reflects what happens to have been studied.",
    ),
    (
        "Regrowth tier",
        "The kind of system an item of evidence comes from: R1 people, R2 human "
        "follicles or cells in culture, R3 animals, R4 gene expression in human scalp "
        "only. *Misleads when* taken as study quality: R1 includes tiny trials and "
        "inherited hair disorders, and R3 is mostly database phenotype terms.",
    ),
    (
        "Counted",
        "An evidence item that feeds a gene's regrowth summary: a literature row the "
        "checker marked confirmed or corrected, or a mouse row in a category about "
        "hair growth or structure. *Misleads when* read as positive: failed trials and "
        "no-effect experiments are counted too.",
    ),
    (
        "Verification status",
        "What a second pass found when re-opening the cited source: confirmed, "
        "corrected, unsupported, not checkable, unverified, or not applicable "
        "(database row). *Misleads when* confirmed is taken as true or reproduced; "
        "most checks were against the abstract only.",
    ),
    (
        "Best literature tier",
        "The strongest regrowth tier in which a gene has a counted item from the "
        "curated literature, ignoring the mouse phenotype database. *Misleads when* "
        "not compared with the all-evidence tier: hundreds of genes reach R3 only "
        "because a mutant mouse was annotated with a hair term.",
    ),
    (
        "Conflicting direction",
        "A gene has counted items implying both that more of its activity helps hair "
        "and that more of it harms hair. *Misleads when* read as a contradiction: it "
        "often reflects different tissues, species or doses.",
    ),
    (
        "AGA context",
        "At least one counted item is labelled as being about androgenetic alopecia "
        "itself. *Misleads when* taken as tested in balding scalp: some rows carry the "
        "label because the paper frames its result that way.",
    ),
    (
        "Evidence quadrant",
        "Which axes a gene has evidence on: genetics + regrowth, genetics only, or "
        "regrowth only. The inclusive version accepts any genetic tier and any "
        "counted regrowth item. *Misleads when* genetics + regrowth is read as strong "
        "on both: a gene merely near a signal with one mouse term qualifies.",
    ),
    (
        "Strict quadrant",
        "The quadrant with tighter rules: genetics needs tier G1 or G2, regrowth "
        "needs a counted curated-literature item. *Misleads when* read as a quality "
        "bar: expression-only (R4) evidence passes the regrowth side.",
    ),
    (
        "Flags",
        "A fixed list of short warnings attached to a gene. *Misleads when* an empty "
        "list is read as no concerns: every gene shares the unflagged caveat that "
        "there is no replication cohort.",
    ),
    (
        "Plain-language note",
        "Four sentences per gene written by fixed templates from that gene's "
        "columns. *Misleads when* read as expert judgement: it adds nothing beyond "
        "the columns and names only one caveat.",
    ),
    (
        "Tractability category",
        "The strongest Open Targets bucket that is true for a gene within one kind of "
        "drug. *Misleads when* used alone: it hides how many buckets support it, and "
        "a very weak bucket still gives a non-empty answer.",
    ),
    (
        "Tractability tier",
        "A coarse grouping of categories: clinical precedent, direct evidence, "
        "indirect or predicted, none, not assessed. *Misleads when* compared across "
        "kinds of drug as if it meant the same thing, and it says nothing about hair "
        "or about direction (blocking versus activating).",
    ),
    (
        "No evidence versus not assessed",
        "No evidence: Open Targets looked and every bucket was false. Not assessed: "
        "the gene is not in the tractability table. *Misleads when* both are merged "
        "into undruggable.",
    ),
    (
        "RNA therapeutic",
        "A short synthetic nucleic acid that stops a gene's messenger RNA being "
        "turned into protein. Open Targets does not assess it. *Misleads when* any "
        "gene can be targeted is taken to mean any gene can be drugged: delivery to "
        "hair follicles is not established.",
    ),
    (
        "Safety event",
        "A curated record that perturbing a target was associated with some effect. "
        "*Misleads when* the count is read as a risk score: it mostly tracks how much "
        "a target has been studied, and an empty list is not evidence of safety.",
    ),
    (
        "Genetic constraint",
        "How rarely people carry a broken copy of the gene, from -1 (almost never) "
        "to +1 (often). *Misleads when* read as hair-specific or as a verdict on a "
        "drug: it reflects lifelong loss of one copy everywhere in the body.",
    ),
    (
        "Mammalian Phenotype term",
        "A standard label for something abnormal seen in a mutant mouse. *Misleads "
        "when* a broad term such as abnormal coat appearance is read as a specific "
        "hair-growth finding.",
    ),
    (
        "Designed-null allele",
        "A mutation built by a knockout consortium to destroy a gene, recognised "
        "here from its name. *Misleads when* assumed to be a complete knockout.",
    ),
    (
        "Vibrissae",
        "Whiskers: large sensory hairs on the mouse snout. *Misleads when* a whisker "
        "phenotype is treated as equivalent to a coat or scalp-hair phenotype.",
    ),
    (
        "Mechanism of action",
        "A statement that a drug acts on a named target in a named way. *Misleads "
        "when* read as the reason a drug works for hair: it is the textbook "
        "mechanism, and some are machine-inferred.",
    ),
    (
        "Clinical stage",
        "How far a drug got in testing, for any disease. *Misleads when* a high stage "
        "is read as success: reaching phase 3 says a trial was run, not that it "
        "worked.",
    ),
    (
        "Approved",
        "The molecule reached marketing authorisation for some disease, somewhere, "
        "at some time. *Misleads when* read as approved for hair loss or still on the "
        "market.",
    ),
    (
        "Single-protein target",
        "The drug's mechanism names this protein alone, not a family or complex "
        "expanded to all members. *Misleads when* the non-single rows are read as "
        "proof the drug hits this member.",
    ),
    (
        "Chemical probe",
        "A research-grade small molecule for testing a protein's biology in the "
        "laboratory. *Misleads when* read as a drug lead.",
    ),
    (
        "Share-alike",
        "A licence condition (CC BY-SA): redistributing the data or something "
        "adapted from it requires credit and the same licence. *Misleads when* read "
        "as cannot be used commercially (it can) or as safe to merge into other "
        "tables.",
    ),
    (
        "Parsing consistency check",
        "A comparison of two files that describe the same people, to catch parsing "
        "mistakes such as swapped alleles or a flipped sign. *Misleads when* called "
        "replication: agreement is expected because the participants are the same.",
    ),
    (
        "Window sensitivity",
        "How the number of loci changes when the merging distance changes. *Misleads "
        "when* any one count is quoted as the number of baldness loci: the count is a "
        "convention.",
    ),
]


class ReportInputError(ValueError):
    """An input table exists but does not have the shape the dashboard needs."""


def _read_table(
    data_dir: Path, name: str, spec: tuple[str, list[str], str], missing: list[dict]
) -> pl.DataFrame | None:
    """Read one table. Absent file -> None and a 'missing' entry; bad schema -> error."""
    rel, required, views = spec
    path = data_dir / rel
    if not path.exists():
        missing.append({"table": name, "path": rel, "views": views})
        return None
    df = pl.read_parquet(path)
    absent = [c for c in required if c not in df.columns]
    if absent:
        raise ReportInputError(f"{rel}: missing columns {absent}")
    return df


def _read_json(path: Path) -> Any | None:
    return json.loads(path.read_text()) if path.exists() else None


def _pack(df: pl.DataFrame, columns: list[str] | None = None, digits: int = 3) -> dict:
    """A table as {cols, rows} with floats rounded, which is far smaller than records."""
    if columns is not None:
        df = df.select(columns)
    df = df.with_columns(pl.col(pl.Float64, pl.Float32).round(digits))
    return {"cols": df.columns, "rows": [list(r) for r in df.iter_rows()]}


def _assert_gene_ids(ids: pl.Series, known: set[str], context: str) -> None:
    unknown = sorted(set(ids.drop_nulls().to_list()) - known)
    if unknown:
        raise ReportInputError(
            f"{context}: {len(unknown)} gene IDs not in the gene index, e.g. {unknown[:5]}"
        )


def _assert_unique(df: pl.DataFrame, key: list[str], context: str) -> None:
    if df.select(pl.struct(key).n_unique()).item() != df.height:
        raise ReportInputError(f"{context}: duplicate rows on {key}")


def parse_glossary(text: str) -> list[dict]:
    """Split docs/glossary.md into entries.

    An entry is a paragraph that starts with ``**Term.**``; ``## Heading`` lines give
    the section. Paragraphs that do not start with a bold term are appended to the
    entry before them, so no text is lost.
    """
    entries: list[dict] = []
    section = ""
    for para in re.split(r"\n\s*\n", text):
        para = " ".join(line.strip() for line in para.strip().splitlines())
        if not para or para.startswith("# "):
            continue
        if para.startswith("## "):
            section = para[3:].strip()
            continue
        m = re.match(r"\*\*(.+?)\*\*\s*(.*)$", para)
        if m:
            term = m.group(1).rstrip(".:").strip()
            entries.append({"term": term, "section": section, "text": m.group(2).strip()})
        elif entries and entries[-1]["section"] == section:
            entries[-1]["text"] += " " + para
    return entries


def term_keys(term: str) -> list[str]:
    """Lookup keys for a glossary term: the whole term, its ' / ' parts, and each
    without a trailing parenthesis. 'L2G (locus-to-gene)' -> 'l2g (locus-to-gene)', 'l2g'.
    """
    keys: list[str] = []
    for part in [term, *term.split(" / ")]:
        for k in (part, re.sub(r"\s*\(.*?\)", "", part)):
            k = k.strip().lower()
            if k and k not in keys:
                keys.append(k)
    return keys


def build_glossary(path: Path) -> tuple[list[dict], dict]:
    """Glossary entries from docs/glossary.md plus the built-in extras it lacks."""
    entries = parse_glossary(path.read_text()) if path.exists() else []
    seen = {k for e in entries for k in term_keys(e["term"])}
    n_extra = 0
    for term, text in EXTRA_TERMS:
        if any(k in seen for k in term_keys(term)):
            continue
        entries.append({"term": term, "section": "Used by this dashboard", "text": text})
        seen.update(term_keys(term))
        n_extra += 1
    for e in entries:
        e["keys"] = term_keys(e["term"])
    info = {
        "glossary_file_found": path.exists(),
        "entries_from_file": len(entries) - n_extra,
        "entries_built_in": n_extra,
    }
    return entries, info


def build_sources(lock: dict) -> list[dict]:
    """One row per declared source. Storage keys and version ids are left out."""
    by_source: dict[str, dict] = {}
    for f in lock.get("files", []):
        s = by_source.setdefault(
            f["source_id"],
            {
                "source_id": f["source_id"],
                "n_files": 0,
                "bytes": 0,
                "licences": set(),
                "versions": set(),
                "access_dates": set(),
                "builds": set(),
            },
        )
        s["n_files"] += 1
        s["bytes"] += int(f.get("size") or 0)
        for key, field in (
            ("licences", "license"),
            ("versions", "version"),
            ("access_dates", "access_date"),
            ("builds", "build"),
        ):
            if f.get(field):
                s[key].add(str(f[field]))
    rows = []
    for sid in sorted(by_source):
        s = by_source[sid]
        licence = "; ".join(sorted(s["licences"]))
        rows.append(
            {
                "source_id": sid,
                "n_files": s["n_files"],
                "bytes": s["bytes"],
                "licence": licence,
                "version": "; ".join(sorted(s["versions"])),
                "access_date": max(s["access_dates"]) if s["access_dates"] else None,
                "build": "; ".join(sorted(s["builds"])) or None,
                "share_alike": "BY-SA" in licence,
            }
        )
    return rows


def _skyline(yap_dir: Path, log: Callable[[str], None]) -> tuple[dict | None, dict | None]:
    """Backdrop for the genome map from the normalized Yap 2018 table.

    Returns (genome-wide bins, chrX zoom bins), or (None, None) if the table is not
    there or its normalization did not finish. Each bin keeps only its strongest
    association, so this is a silhouette of the scan and not a list of variants.
    """
    if not (yap_dir / "_SUCCESS.json").exists() or not list(yap_dir.glob("chrom=*.parquet")):
        return None, None
    lf = pl.scan_parquet(str(yap_dir / "chrom=*.parquet"), hive_partitioning=False).select(
        "chrom", "pos", "neglog10_p"
    )
    genome = (
        lf.filter(pl.col("neglog10_p") >= SKYLINE_MIN_NEGLOG10_P)
        .with_columns((pl.col("pos") // SKYLINE_BIN_BP).alias("bin"))
        .group_by("chrom", "bin")
        .agg(pl.col("neglog10_p").max().round(1))
        .sort("chrom", "bin")
        .collect()
    )
    genome = genome.filter(pl.col("chrom").is_in(MAP_CHROMS))
    chrom, lo, hi = XZOOM
    zoom = (
        lf.filter(
            (pl.col("chrom") == chrom)
            & pl.col("pos").is_between(lo, hi)
            & (pl.col("neglog10_p") >= XZOOM_MIN_NEGLOG10_P)
        )
        .with_columns((pl.col("pos") // XZOOM_BIN_BP).alias("bin"))
        .group_by("bin")
        .agg(pl.col("neglog10_p").max().round(1))
        .sort("bin")
        .collect()
    )
    log(f"  skyline: {genome.height} genome-wide bins, {zoom.height} chrX zoom bins")
    by_chrom: dict[str, list] = {}
    for c, b, p in genome.iter_rows():
        by_chrom.setdefault(c, []).append([b, p])
    return (
        {"bin_bp": SKYLINE_BIN_BP, "min": SKYLINE_MIN_NEGLOG10_P, "bins": by_chrom},
        {
            "chrom": chrom,
            "start": lo,
            "end": hi,
            "bin_bp": XZOOM_BIN_BP,
            "min": XZOOM_MIN_NEGLOG10_P,
            "bins": [list(r) for r in zoom.iter_rows()],
        },
    )


def _signals_payload(
    t: dict[str, pl.DataFrame | None], dropped: dict
) -> tuple[dict | None, dict | None, dict | None]:
    """Signals with a p-value where one exists, their L2G rows and their variants.

    Open Targets signals carry no p-value in the signal table. Where the credible-set
    variant table has one for the lead variant it is attached and labelled
    'credible_set_lead'; raw clumps keep their own ('raw_scan').
    """
    sig = t["signals"]
    if sig is None:
        return None, None, None
    _assert_unique(sig, ["signal_id"], "signals")
    sig = sig.sort("chrom", "lead_pos", "signal_id").with_row_index("si")
    cs, var, l2g = t["credible_sets"], t["cs_variants"], t["l2g"]
    sig = sig.with_columns(
        pl.when(pl.col("neglog10_p").is_not_null())
        .then(pl.lit("raw_scan"))
        .otherwise(None)
        .alias("p_source"),
        pl.lit(None, dtype=pl.List(pl.String)).alias("quality_controls"),
        pl.lit(None, dtype=pl.String).alias("credible_set_id"),
    )
    l2g_pack = var_pack = None
    if cs is not None:
        _assert_unique(cs, ["study_id", "lead_variant_id"], "credible_sets")
        sig = sig.drop("quality_controls", "credible_set_id").join(
            cs.select("study_id", "lead_variant_id", "credible_set_id", "quality_controls"),
            on=["study_id", "lead_variant_id"],
            how="left",
        )
        ot = sig.filter(pl.col("source") == "opentargets_credible_set")
        unmatched = ot.filter(pl.col("credible_set_id").is_null()).height
        if unmatched:
            raise ReportInputError(f"{unmatched} Open Targets signals match no credible set")
        key = sig.filter(pl.col("credible_set_id").is_not_null()).select(
            "credible_set_id", "si", "lead_variant_id"
        )
        if var is not None:
            v = var.join(key, on="credible_set_id", how="inner")
            dropped["credible_set_variants_in_no_signal"] = var.height - v.height
            lead_p = (
                v.filter(pl.col("variant_id") == pl.col("lead_variant_id"))
                .group_by("si")
                .agg(pl.col("neglog10_p").max().alias("cs_p"))
            )
            sig = (
                sig.join(lead_p, on="si", how="left")
                .with_columns(
                    pl.when(pl.col("neglog10_p").is_null() & pl.col("cs_p").is_not_null())
                    .then(pl.lit("credible_set_lead"))
                    .otherwise(pl.col("p_source"))
                    .alias("p_source"),
                    pl.coalesce("neglog10_p", "cs_p").alias("neglog10_p"),
                )
                .drop("cs_p")
            )
            keep = v.filter(pl.col("posterior_probability") >= MIN_EMBEDDED_PP)
            dropped["credible_set_variants_below_pp_0.01_not_embedded"] = v.height - keep.height
            var_pack = _pack(
                keep.sort("si", "pos").select("si", "pos", "posterior_probability"), digits=2
            )
        if l2g is not None:
            lg = l2g.join(key.select("credible_set_id", "si"), on="credible_set_id", how="inner")
            if lg.height != l2g.height:
                raise ReportInputError(
                    f"{l2g.height - lg.height} L2G rows belong to no signal's credible set"
                )
            l2g_pack = _pack(
                lg.sort("si", "rank_in_credible_set", "gene_id").select(
                    "si", "gene_id", "l2g_score", "rank_in_credible_set"
                )
            )
    sig_pack = _pack(
        sig.sort("si").select(
            "signal_id",
            "source",
            "study_id",
            "chrom",
            "lead_pos",
            "lead_variant_id",
            "method",
            "confidence",
            "neglog10_p",
            "p_source",
            "start",
            "end",
            "n_variants",
            "locus_id",
            "quality_controls",
        ),
        digits=2,
    )
    return sig_pack, l2g_pack, var_pack


def build_payload(
    paths: ReportPaths, log: Callable[[str], None]
) -> tuple[dict, dict[str, pl.DataFrame | None]]:
    """Everything except the share-alike layer, as one JSON-serialisable dict."""
    missing: list[dict] = []
    dropped: dict[str, int] = {}
    t = {name: _read_table(paths.data_dir, name, spec, missing) for name, spec in TABLES.items()}
    for name, df in t.items():
        log(f"  {name}: " + ("NOT FOUND" if df is None else f"{df.height} rows"))

    genes = t["genes"]
    if genes is not None:
        _assert_unique(genes, ["gene_id"], "genes")
        known = set(genes["gene_id"].to_list())
        for name in ("l2g", "gene_locus", "candidates", "evidence", "mouse"):
            if t[name] is not None:
                _assert_gene_ids(t[name]["gene_id"], known, name)

    payload: dict[str, Any] = {
        "meta": {
            "open_targets_release": config.OPEN_TARGETS_RELEASE,
            "build": config.CANONICAL_BUILD,
            "ensembl_release": config.ENSEMBL_RELEASE,
            "map_chroms": MAP_CHROMS,
        }
    }

    cand = t["candidates"]
    referenced: set[str] = set()
    for name in ("l2g", "gene_locus", "candidates"):
        if t[name] is not None:
            referenced.update(t[name]["gene_id"].to_list())

    if genes is not None:
        shown = genes.filter(
            pl.col("chrom").is_in(MAP_CHROMS)
            & ((pl.col("biotype") == "protein_coding") | pl.col("gene_id").is_in(list(referenced)))
        ).sort("chrom", "start", "gene_id")
        dropped["genes_not_embedded_non_coding_or_off_map"] = genes.height - shown.height
        payload["genes"] = _pack(
            shown, ["gene_id", "symbol", "biotype", "chrom", "start", "end", "strand", "tss"]
        )
        lens = (
            genes.filter(pl.col("chrom").is_in(MAP_CHROMS))
            .group_by("chrom")
            .agg(pl.col("end").max())
        )
        chrom_len = dict(lens.iter_rows())
        for name, col in (("loci", "lead_max"), ("signals", "end")):
            if t[name] is not None:
                for c, v in t[name].group_by("chrom").agg(pl.col(col).max()).iter_rows():
                    if c in chrom_len:
                        chrom_len[c] = max(chrom_len[c], v)
        payload["chrom_len"] = {c: chrom_len[c] for c in MAP_CHROMS if c in chrom_len}
    else:
        payload["genes"] = None
        payload["chrom_len"] = None

    payload["signals"], payload["l2g"], payload["variants"] = _signals_payload(t, dropped)

    if t["loci"] is not None:
        _assert_unique(t["loci"], ["locus_id"], "loci")
        off_map = t["loci"].filter(~pl.col("chrom").is_in(MAP_CHROMS)).height
        if off_map:
            raise ReportInputError(f"{off_map} loci are on chromosomes the map does not draw")
        payload["loci"] = _pack(
            t["loci"].sort("chrom", "lead_min", "locus_id"), TABLES["loci"][1], digits=2
        )
    else:
        payload["loci"] = None

    if t["regions"] is not None:
        _assert_unique(t["regions"], ["region_id"], "regions")
        if t["loci"] is not None:
            members = set(t["regions"]["locus_ids"].explode().to_list())
            orphans = set(t["loci"]["locus_id"].to_list()) - members
            if orphans:
                raise ReportInputError(f"{len(orphans)} loci belong to no region")
        payload["regions"] = _pack(
            t["regions"].sort("chrom", "start", "region_id"), TABLES["regions"][1], digits=2
        )
    else:
        payload["regions"] = None

    payload["studies"] = (
        _pack(t["studies"].sort("study_id"), TABLES["studies"][1])
        if t["studies"] is not None
        else None
    )
    payload["gene_locus"] = (
        _pack(t["gene_locus"].sort("region_id", "gene_id"), TABLES["gene_locus"][1])
        if t["gene_locus"] is not None
        else None
    )

    if cand is not None:
        _assert_unique(cand, ["gene_id"], "candidates")
        axes_not_built = (
            sorted(set(cand["axes_not_built"].explode().drop_nulls().to_list()))
            if "axes_not_built" in cand.columns
            else []
        )
        payload["meta"]["axes_not_built"] = axes_not_built
        payload["candidates"] = _pack(cand, TABLES["candidates"][1])
        tr = t["tractability"]
        if tr is not None:
            tr = tr.filter(pl.col("gene_id").is_in(cand["gene_id"].to_list()))
            without = cand.height - tr.height
            if without:
                raise ReportInputError(f"{without} candidates have no tractability row")
            payload["tractability"] = _pack(tr.sort("gene_id"), TABLES["tractability"][1])
        else:
            payload["tractability"] = None
    else:
        payload["candidates"] = None
        payload["tractability"] = None
        payload["meta"]["axes_not_built"] = []

    payload["evidence"] = (
        _pack(t["evidence"].sort("evidence_id"), TABLES["evidence"][1])
        if t["evidence"] is not None
        else None
    )
    payload["mouse"] = (
        _pack(t["mouse"].sort("gene_id", "mp_id"), TABLES["mouse"][1])
        if t["mouse"] is not None
        else None
    )

    payload["skyline"], payload["xzoom"] = _skyline(paths.data_dir / "normalized" / "yap2018", log)
    if payload["skyline"] is None:
        missing.append(
            {
                "table": "yap2018 (normalized)",
                "path": "normalized/yap2018",
                "views": "genome map backdrop, chrX zoom backdrop",
            }
        )

    reports: dict[str, Any] = {}
    for name, rel in REPORTS.items():
        reports[name] = _read_json(paths.data_dir / rel)
        if reports[name] is None:
            missing.append({"table": f"{name} report", "path": rel, "views": "data and checks"})
    payload["reports"] = reports

    norm: dict[str, Any] = {}
    norm_dir = paths.data_dir / "normalized"
    if norm_dir.exists():
        for p in sorted(norm_dir.glob("*/_SUCCESS.json")):
            norm[p.parent.name] = json.loads(p.read_text()).get("report")
    payload["normalization"] = norm

    lock = _read_json(paths.manifest_lock)
    payload["sources"] = build_sources(lock) if lock is not None else None
    if lock is None:
        missing.append({"table": "manifest lock", "path": "manifest", "views": "data and checks"})

    payload["glossary"], glossary_info = build_glossary(paths.glossary)
    payload["meta"]["glossary"] = glossary_info
    payload["meta"]["missing"] = missing
    payload["meta"]["not_embedded"] = dropped
    return payload, t


def build_chembl_payload(
    paths: ReportPaths, candidates: pl.DataFrame | None, known_genes: set[str] | None, log
) -> dict:
    """The share-alike layer, restricted to candidate genes. Kept apart from the rest."""
    missing: list[dict] = []
    t = {
        name: _read_table(paths.data_dir, name, spec, missing)
        for name, spec in CHEMBL_TABLES.items()
    }
    out: dict[str, Any] = {"licence": CHEMBL_LABEL, "missing": missing}
    ids = candidates["gene_id"].to_list() if candidates is not None else None
    for name, df in t.items():
        if df is None:
            out[name] = None
            log(f"  chembl/{name}: NOT FOUND")
            continue
        if known_genes is not None:
            _assert_gene_ids(df["gene_id"], known_genes, f"chembl/{name}")
        kept = df.filter(pl.col("gene_id").is_in(ids)) if ids is not None else df
        sort_cols = ["gene_id"] if name == "pharmacology" else ["gene_id", "drug_id"]
        if name == "gene_drug":
            _assert_unique(kept, sort_cols, "gene_drug")
            sort_cols = ["gene_id", "max_stage_rank", "drug_name", "drug_id"]
            kept = kept.sort(sort_cols, descending=[False, True, False, False])
        else:
            kept = kept.sort(sort_cols)
        out[name] = _pack(kept, CHEMBL_TABLES[name][1])
        out[f"{name}_rows_not_for_candidate_genes"] = df.height - kept.height
        log(f"  chembl/{name}: {kept.height} of {df.height} rows are for candidate genes")
    note = paths.data_dir / "evidence_chembl" / "LICENSE_NOTE.txt"
    out["licence_note"] = note.read_text() if note.exists() else None
    out["report"] = _read_json(paths.data_dir / "evidence_chembl" / "pharmacology_report.json")
    return out


def _json_for_html(obj: Any) -> str:
    """JSON that is safe inside a <script> element (no '<', '>' or '&' characters)."""
    text = json.dumps(obj, ensure_ascii=False, separators=(",", ":"), allow_nan=False)
    return (
        text.replace("<", "\\u003c")
        .replace(">", "\\u003e")
        .replace("&", "\\u0026")
        .replace("\u2028", "\\u2028")
        .replace("\u2029", "\\u2029")
    )


def _check_term_keys(js: str, glossary: list[dict]) -> None:
    """Every glossary key the JavaScript asks for must exist. No silent blank tooltips."""
    known = {k for e in glossary for k in e["keys"]}
    used = set(re.findall(r"\bT\('([^']+)'", js))
    unknown = sorted(used - known)
    if unknown:
        raise ReportInputError(f"dashboard.js uses glossary keys with no entry: {unknown}")


def render_html(payload: dict, chembl: dict | None) -> str:
    """Put the data, CSS and JavaScript into the template. Pure function of its inputs."""
    template = (ASSETS_DIR / "template.html").read_text()
    css = (ASSETS_DIR / "dashboard.css").read_text()
    js = (ASSETS_DIR / "dashboard.js").read_text()
    _check_term_keys(js, payload["glossary"])
    if "</script" in js.lower() or "</style" in css.lower():
        raise ReportInputError("asset contains a closing tag that would end its block early")
    blocks = [
        '<script type="application/json" id="aga-data">' + _json_for_html(payload) + "</script>"
    ]
    if chembl is not None:
        blocks.append(
            '<script type="application/json" id="aga-chembl" '
            f'data-licence="{CHEMBL_LABEL}">' + _json_for_html(chembl) + "</script>"
        )
    parts = {
        "/*__CSS__*/": css,
        "<!--__DATA_BLOCKS__-->": "\n".join(blocks),
        "/*__JS__*/": js,
    }
    for marker in parts:
        if template.count(marker) != 1:
            raise ReportInputError(f"template.html must contain {marker} exactly once")
    # Split on the markers instead of chained replace, so marker-like text inside the
    # data or the script can never be substituted a second time.
    pattern = "|".join(re.escape(m) for m in parts)
    return re.sub(pattern, lambda m: parts[m.group(0)], template)


def run(
    log: Callable[[str], None] = print,
    *,
    include_chembl: bool = True,
    paths: ReportPaths | None = None,
) -> dict:
    """Build ``reports/dashboard.html`` from the tables on disk and report what was done.

    ``include_chembl=False`` leaves the share-alike pharmacology layer out entirely:
    its tables are not even opened. A missing input table does not stop the build;
    the views that need it say that it has not been built. A table that exists with
    the wrong columns, duplicate keys or unknown gene IDs does stop it.
    """
    paths = paths or ReportPaths.default()
    log("report: reading tables")
    payload, tables = build_payload(paths, log)
    payload["meta"]["include_chembl"] = include_chembl
    chembl = None
    if include_chembl:
        genes = tables["genes"]
        known = set(genes["gene_id"].to_list()) if genes is not None else None
        chembl = build_chembl_payload(paths, tables["candidates"], known, log)
    html = render_html(payload, chembl)
    paths.out.parent.mkdir(parents=True, exist_ok=True)
    paths.out.write_text(html, encoding="utf-8")
    size = len(html.encode("utf-8"))
    summary = {
        "path": str(paths.out),
        "bytes": size,
        "megabytes": round(size / 1024 / 1024, 2),
        "over_size_target": size > SIZE_TARGET_BYTES,
        "include_chembl": include_chembl,
        "rows": {
            k: len(v["rows"])
            for k, v in payload.items()
            if isinstance(v, dict) and "rows" in v and "cols" in v
        },
        "chembl_rows": (
            {k: len(v["rows"]) for k, v in chembl.items() if isinstance(v, dict) and "rows" in v}
            if chembl is not None
            else None
        ),
        "missing_inputs": payload["meta"]["missing"]
        + (chembl["missing"] if chembl is not None else []),
        "not_embedded": payload["meta"]["not_embedded"],
        "glossary": payload["meta"]["glossary"],
    }
    log(f"report: wrote {paths.out} ({summary['megabytes']} MB)")
    for m in summary["missing_inputs"]:
        log(f"  missing input: {m['path']} (affects: {m['views']})")
    if summary["over_size_target"]:
        log("  WARNING: file is over the 15 MB target")
    return summary
