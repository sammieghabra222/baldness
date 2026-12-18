"""Gene-level GENETIC evidence: which genes do the baldness associations point at?

What this step does, in plain language
--------------------------------------
A genome-wide association study (GWAS) finds *positions* in the genome where men who go
bald differ from men who do not. A position is not a gene: most signals sit between
genes, and the gene they act through may not be the nearest one. This module turns the
project's 575 association loci into a table of candidate *genes*, and says for every
gene how good the reason is for naming it.

It produces four files under ``data/evidence/``:

``regions.parquet``
    Loci grouped into the units we report on (see "Regions").
``gene_locus.parquet``
    One row per (gene, region): the evidence linking that gene to that region, and the
    strongest competing gene there.
``gene_genetic.parquet``
    One row per gene: its best evidence over all regions and a ``genetic_tier``.
``genetic_report.json``
    Counts, sanity checks, sensitivity of the tiers, and everything dropped.

This is the GENETIC axis only. Whether a gene has anything to do with hair *regrowth*
is a separate axis built elsewhere and is never folded into this one.

Regions
-------
* A locus (D016) is a group of signals whose lead variants chain within 250 kb.
* A "raw-only" locus has only clumps from Yap's raw statistics, no Open Targets
  credible set. If it lies within 500 kb of a stronger neighbour it carries
  ``shoulder_of``: it is probably the edge of that neighbour's signal. Here a shoulder
  joins the region of the locus it points at, following chains to the end.
* The chrX androgen receptor block (:data:`MANUAL_BLOCKS`) is one region. chrX
  62-70 Mb is a single unbroken run of significant variants next to the centromere,
  where almost no recombination happens, so variants megabases apart are inherited
  together. The locus rule cuts it into 18 pieces; treating those as 18 findings would
  imply a precision the data does not have (owner decision, see D016).
* ``region_id`` is the ``locus_id`` of the region's root: the member that is nobody's
  shoulder. A merged block has several such members; the strongest one names it.
* A region whose lead variants span more than 800 kb is ``is_wide``. A wide region can
  hold more than one causal gene, so "the region's top gene" means less there. 800 kb
  is the owner's cut; it is a convention, not a measurement.

Evidence types
--------------
``l2g``
    Open Targets "locus-to-gene" score (release 26.12) for a credible set: a
    machine-learned 0-1 score built from distance to the gene, predicted effect of the
    variants on the protein, and whether the same variants change the gene's activity
    in tissue data. Open Targets scores only protein-coding genes within 500 kb.
``proximity_only``
    The gene's transcription start site (TSS) is within 250 kb of a region for which we
    have no L2G score at all. This is used (a) for regions with no L2G-scored gene,
    which is every region built only from Yap raw clumps, and (b) for unscored genes
    inside a manual block, so that the block lists every candidate. Proximity is weak:
    in published benchmarks the nearest gene is the causal one in very roughly half to
    two thirds of loci, and a 250 kb window typically holds several genes. A proximity
    row carries no score and must never be read as one.
``rare_variant_burden``
    Open Targets gene-burden evidence (sequencing studies that test whether men who
    carry rare damaging variants in a gene differ). Release 26.12 has NO such rows for
    the two baldness disease IDs; the code checks, reports that plainly, and the
    ``has_burden_evidence`` column is all false.

Genetic tiers (the rules; nothing is learned or weighted)
--------------------------------------------------------
A tier is decided per (gene, region) and a gene takes its best tier over regions.
``T`` is the L2G threshold, default 0.5.

``G1``  In one region the gene is (a) ranked first in at least one SuSiE fine-mapped
        credible set (confidence 3) with L2G >= T, and (b) scored L2G >= T in credible
        sets from at least 2 different publications.
``G2``  Ranked first with L2G >= T in at least one credible set of the region, of any
        fine-mapping method, but not meeting G1.
``G3``  Has an L2G score in the region but is never ranked first at L2G >= T. This is a
        competitor or a bystander near a signal.
``G4``  Proximity only.

Why these thresholds
~~~~~~~~~~~~~~~~~~~~
* **L2G >= 0.5.** The score is trained as a probability, so 0.5 reads as "more likely
  than not the causal gene, by a model trained on known examples". It is the cut most
  users of the score apply. It is not a guarantee: the model was trained on
  well-understood loci of other traits, leans heavily on distance, and has little
  relevant tissue data here (no scalp). The report shows the tier counts at 0.4 and 0.6
  so the dependence on this number is visible.
* **Ranked first in a credible set, not "top gene of the region".** D016 says gene
  assignment stays per credible set and the locus is only a counting unit. A wide
  region can hold two real genes; requiring "top of the region" would demote the
  second. Whether a gene is the region's top gene is still reported
  (``is_top_gene``, ``n_regions_where_top_gene``).
* **SuSiE (confidence 3) for G1.** SuSiE fine-mapping works from full summary
  statistics and can separate several signals in one place. The alternative, PICS
  from a published top hit (confidence 1), assumes one signal and knows only the lead
  variant, so its credible sets, and the gene scores built on them, are cruder. Note
  that Open Targets ran SuSiE without the study's own correlation data (every set
  carries that quality flag), which is a known source of false signals.
* **Two publications, not two studies.** In release 26.12 every SuSiE set comes from
  one paper's four files (four codings of the same UK Biobank question). Counting those
  as four studies would make the rule empty. Requiring a second publication means a
  different group's analysis also put a signal there that scores the gene >= T.
  THIS IS NOT REPLICATION: the large studies analyse the same UK Biobank men. It
  guards against one file's artefact, not against a false association.

What the tier does NOT include: the p-value or effect size of the association (D017:
rank by confidence in the gene assignment, not by strength), and whether the gene is in
the androgen pathway (D020: labelled, not penalised).

chrX
~~~~
chrX genes are tiered on the same scale and flagged ``on_chrom_x``: chrX effect sizes
are on a male 0/2 dosage scale, Open Targets holds chrX only as published top hits
(PICS, never SuSiE, so no chrX gene can reach G1), and the AR block is one region.

How this can mislead
--------------------
* A tier is confidence in the gene *assignment by one model*, not evidence that drugging
  the gene would help, and says nothing about direction of effect.
* L2G never scores non-coding genes, so a causal non-coding RNA is invisible.
* In a wide region or the AR block several genes can each be "ranked first" in
  different credible sets that are in truth one signal. ``in_wide_region`` and
  ``in_manual_block`` mark those rows; near-ties are kept visible through
  ``top_competitor_*`` and ``is_near_tie``.
* ``n_studies`` and ``n_publications`` count appearances in overlapping data. They are
  never replication.
* G4 lists are long by construction (every protein-coding gene in a window) and most of
  those genes are bystanders.

What a statistical geneticist might dispute
-------------------------------------------
Using a fixed L2G cut at all; trusting SuSiE run on out-of-sample correlation data;
counting publications that share participants; merging shoulders by a distance rule
instead of conditional analysis; the 250 kb proximity window; and the membership of the
androgen-pathway list (:data:`ANDROGEN_PATHWAY`), which is a judgement call.
"""

from __future__ import annotations

import json
from pathlib import Path

import polars as pl

from aga.config import DATA_DIR, LOCI_DIR, NORMALIZED_DIR, OPEN_TARGETS_RELEASE
from aga.geneids import assert_known_gene_ids, resolve_symbols

EVIDENCE_DIR = DATA_DIR / "evidence"

L2G_THRESHOLD = 0.5
L2G_SENSITIVITY = (0.4, 0.5, 0.6)
MIN_PUBLICATIONS_G1 = 2
SUSIE_CONFIDENCE = 3
WIDE_REGION_BP = 800_000
PROXIMITY_BP = 250_000
# Two genes whose best scores differ by less than this are reported as a near-tie. The
# number is a reading aid, not a statistical test: L2G scores have no error bars.
NEAR_TIE_MARGIN = 0.1

TIERS = ("G1", "G2", "G3", "G4")
BURDEN_SOURCE = "opentargets_evidence_gene_burden"
BURDEN_DISEASE_IDS = ("MONDO_0005339", "EFO_0007825")
# Words that would appear in a source's own trait name if a baldness burden test were
# filed under some other disease ID. Used only to report, never to add evidence.
BURDEN_TEXT_PATTERN = r"(?i)bald|alopeci"

# name -> (chrom, start, end, expected number of member loci). Every locus whose lead
# variants lie inside the interval is merged into one region. The expected count is the
# 18 loci recorded in D016; if the locus table changes, the block must be looked at
# again by a person, so a different count is an error.
MANUAL_BLOCKS: dict[str, tuple[str, int, int, int]] = {
    "chrX_AR_block": ("X", 62_000_000, 70_000_000, 18),
}

# Androgen pathway label. A JUDGEMENT CALL, kept deliberately small. It marks genes a
# reader would recognise as "the known androgen story" so that novel biology can be
# told apart from it; it is a label, never a penalty (D020). Not included on purpose:
# EDA2R (next to AR on chrX and hard to separate from it genetically, but not an
# androgen-pathway gene), the upstream hormonal axis (GNRH1, LHCGR), and general
# nuclear-receptor co-activators shared by many receptors.
ANDROGEN_PATHWAY: dict[str, tuple[str, str]] = {
    "AR": ("receptor", "the androgen receptor itself"),
    "SRD5A1": ("5-alpha-reductase", "converts testosterone to DHT; dutasteride target"),
    "SRD5A2": ("5-alpha-reductase", "converts testosterone to DHT; finasteride target"),
    "SRD5A3": (
        "5-alpha-reductase",
        "third family member; mainly a polyprenol reductase, androgen role debated",
    ),
    "CYP17A1": ("androgen synthesis", "makes androgen precursors; abiraterone target"),
    "HSD3B1": ("androgen synthesis", "peripheral steroid synthesis, including skin"),
    "HSD3B2": ("androgen synthesis", "adrenal and gonadal steroid synthesis"),
    "HSD17B3": ("androgen synthesis", "androstenedione to testosterone in testis"),
    "AKR1C3": ("androgen synthesis", "androstenedione to testosterone outside testis"),
    "CYP11A1": ("androgen synthesis", "first step of all steroid hormone synthesis"),
    "STAR": ("androgen synthesis", "delivers cholesterol for steroid synthesis"),
    "AKR1C2": ("androgen metabolism", "inactivates DHT"),
    "CYP19A1": ("androgen metabolism", "aromatase: converts androgens to oestrogens"),
    "UGT2B17": ("androgen metabolism", "tags testosterone and DHT for excretion"),
    "UGT2B15": ("androgen metabolism", "tags DHT metabolites for excretion"),
    "SHBG": ("androgen transport", "binds testosterone in blood, limiting free hormone"),
    "FOXA1": ("AR co-regulator", "opens chromatin at androgen receptor binding sites"),
    "NCOA4": ("AR co-regulator", "ARA70, first described as an AR co-activator"),
    "FKBP4": ("AR co-regulator", "FKBP52, chaperone needed for AR hormone binding"),
    "NCOA2": ("AR co-regulator", "TIF2/SRC-2, co-activator with a well-studied AR role"),
}

POSITIVE_CONTROLS = (
    "AR",
    "SRD5A2",
    "WNT10A",
    "FGF5",
    "DKK2",
    "TWIST1",
    "IRF4",
    "EBF1",
    "RSPO2",
    "LGR4",
)

REGION_SCHEMA = {
    "region_id": pl.String,
    "chrom": pl.String,
    "start": pl.Int64,
    "end": pl.Int64,
    "lead_span": pl.Int64,
    "n_loci": pl.UInt32,
    "n_signals": pl.UInt32,
    "n_studies": pl.UInt32,
    "studies": pl.List(pl.String),
    "max_neglog10_p": pl.Float64,
    "best_confidence": pl.Int8,
    "raw_only": pl.Boolean,
    "is_wide": pl.Boolean,
    "is_chrom_x": pl.Boolean,
    "manual_block": pl.String,
    "locus_ids": pl.List(pl.String),
}

GENE_LOCUS_SCHEMA = {
    "gene_id": pl.String,
    "symbol": pl.String,
    "biotype": pl.String,
    "region_id": pl.String,
    "chrom": pl.String,
    "evidence_type": pl.String,
    "genetic_tier": pl.String,
    "best_l2g": pl.Float64,
    "n_credible_sets": pl.UInt32,
    "n_rank1": pl.UInt32,
    "n_studies": pl.UInt32,
    "n_publications": pl.UInt32,
    "best_confidence": pl.Int8,
    "is_top_gene": pl.Boolean,
    "top_competitor_gene_id": pl.String,
    "top_competitor_symbol": pl.String,
    "top_competitor_l2g": pl.Float64,
    "l2g_margin": pl.Float64,
    "is_near_tie": pl.Boolean,
    "tss_distance_bp": pl.Int64,
    "proximity_rank": pl.UInt32,
    "proximity_basis": pl.String,
    "in_wide_region": pl.Boolean,
    "in_manual_block": pl.Boolean,
    "on_chrom_x": pl.Boolean,
}

GENE_GENETIC_SCHEMA = {
    "gene_id": pl.String,
    "symbol": pl.String,
    "biotype": pl.String,
    "chrom": pl.String,
    "genetic_tier": pl.String,
    "tier_region_id": pl.String,
    "n_regions": pl.UInt32,
    "n_credible_sets": pl.UInt32,
    "best_l2g": pl.Float64,
    "best_region_id": pl.String,
    "n_regions_where_top_gene": pl.UInt32,
    "best_confidence": pl.Int8,
    "n_studies": pl.UInt32,
    "n_publications": pl.UInt32,
    "max_neglog10_p": pl.Float64,
    "has_burden_evidence": pl.Boolean,
    "on_chrom_x": pl.Boolean,
    "in_wide_region": pl.Boolean,
    "in_manual_block": pl.Boolean,
    "has_near_tie": pl.Boolean,
    "evidence_types": pl.List(pl.String),
    "is_androgen_pathway": pl.Boolean,
    "androgen_pathway_role": pl.String,
}


class GeneEvidenceError(ValueError):
    pass


def _require_columns(df: pl.DataFrame, columns: list[str], name: str) -> None:
    missing = [c for c in columns if c not in df.columns]
    if missing:
        raise GeneEvidenceError(f"{name}: missing columns {missing}")


# --------------------------------------------------------------------------------------
# Regions
# --------------------------------------------------------------------------------------


def shoulder_roots(loci: pl.DataFrame) -> dict[str, str]:
    """Follow every ``shoulder_of`` chain to its end. Returns locus_id -> root locus_id.

    A root is a locus that is nobody's shoulder. Fails if a pointer names a locus that
    does not exist or if the pointers form a loop (A is a shoulder of B, B of A), which
    would mean the upstream table is broken.
    """
    parent = dict(loci.select("locus_id", "shoulder_of").iter_rows())
    if len(parent) != loci.height:
        raise GeneEvidenceError("duplicate locus_id in the locus table")
    dangling = sorted({p for p in parent.values() if p is not None and p not in parent})
    if dangling:
        raise GeneEvidenceError(f"shoulder_of names unknown loci, e.g. {dangling[:3]}")
    roots: dict[str, str] = {}
    for locus in parent:
        seen = [locus]
        while parent[seen[-1]] is not None:
            nxt = parent[seen[-1]]
            if nxt in seen:
                raise GeneEvidenceError(f"shoulder_of cycle: {' -> '.join([*seen, nxt])}")
            seen.append(nxt)
        roots[locus] = seen[-1]
    return roots


def build_regions(
    loci: pl.DataFrame,
    manual_blocks: dict[str, tuple[str, int, int, int]] | None = None,
) -> tuple[pl.DataFrame, pl.DataFrame]:
    """Group loci into regions. Returns (locus -> region map, one row per region).

    Two rules, applied together: a shoulder joins the locus it points at, and every
    locus inside a manual block joins that block. Nothing is deleted: every input locus
    is a member of exactly one region.
    """
    blocks = MANUAL_BLOCKS if manual_blocks is None else manual_blocks
    _require_columns(
        loci,
        [
            "locus_id",
            "chrom",
            "lead_min",
            "lead_max",
            "n_signals",
            "studies",
            "best_confidence",
            "max_neglog10_p",
            "raw_only",
            "shoulder_of",
        ],
        "loci",
    )
    roots = shoulder_roots(loci)
    # group[root] is the root that names the merged region; starts as itself.
    group = {r: r for r in set(roots.values())}
    block_of: dict[str, str] = {}
    strength = {
        lid: (p if p is not None else float("-inf"))
        for lid, p in loci.select("locus_id", "max_neglog10_p").iter_rows()
    }
    for name, (chrom, start, end, expected) in blocks.items():
        inside = loci.filter(
            (pl.col("chrom") == chrom) & (pl.col("lead_min") >= start) & (pl.col("lead_max") <= end)
        )["locus_id"].to_list()
        straddling = loci.filter(
            (pl.col("chrom") == chrom)
            & (pl.col("lead_max") >= start)
            & (pl.col("lead_min") <= end)
            & ~pl.col("locus_id").is_in(inside)
        )
        if straddling.height:
            raise GeneEvidenceError(
                f"manual block {name}: loci straddle its boundary: "
                f"{straddling['locus_id'].to_list()}"
            )
        if len(inside) != expected:
            raise GeneEvidenceError(
                f"manual block {name}: expected {expected} loci, found {len(inside)}. "
                "The locus table changed; re-examine the block definition."
            )
        block_roots = sorted({group[roots[lid]] for lid in inside})
        already = sorted({block_of[r] for r in block_roots if r in block_of})
        if already:
            raise GeneEvidenceError(f"manual blocks {name} and {already} overlap")
        # The strongest root names the block; ties broken by locus_id for determinism.
        winner = min(block_roots, key=lambda r: (-strength[r], r))
        for r, g in list(group.items()):
            if g in block_roots:
                group[r] = winner
        block_of[winner] = name

    membership = pl.DataFrame(
        [(lid, group[root]) for lid, root in roots.items()],
        schema={"locus_id": pl.String, "region_id": pl.String},
        orient="row",
    ).sort("locus_id")
    if membership.height != loci.height or membership["locus_id"].n_unique() != loci.height:
        raise GeneEvidenceError("region membership does not cover every locus exactly once")

    regions = (
        loci.join(membership, on="locus_id", how="inner", validate="1:1")
        .group_by("region_id")
        .agg(
            pl.col("chrom").unique().alias("_chroms"),
            pl.col("lead_min").min().alias("start"),
            pl.col("lead_max").max().alias("end"),
            pl.len().cast(pl.UInt32).alias("n_loci"),
            pl.col("n_signals").sum().cast(pl.UInt32),
            pl.col("studies").explode().drop_nulls().unique().sort().alias("studies"),
            pl.col("max_neglog10_p").max(),
            pl.col("best_confidence").max(),
            pl.col("raw_only").all(),
            pl.col("locus_id").sort().alias("locus_ids"),
        )
    )
    if regions.filter(pl.col("_chroms").list.len() != 1).height:
        raise GeneEvidenceError("a region spans more than one chromosome")
    regions = (
        regions.with_columns(
            pl.col("_chroms").list.first().alias("chrom"),
            (pl.col("end") - pl.col("start")).alias("lead_span"),
            pl.col("studies").list.len().cast(pl.UInt32).alias("n_studies"),
            pl.col("region_id")
            .replace_strict(block_of, default=None, return_dtype=pl.String)
            .alias("manual_block"),
        )
        .with_columns(
            (pl.col("lead_span") > WIDE_REGION_BP).alias("is_wide"),
            (pl.col("chrom") == "X").alias("is_chrom_x"),
        )
        .select(list(REGION_SCHEMA))
        .cast(REGION_SCHEMA)
        .sort("region_id")
    )
    return membership, regions


# --------------------------------------------------------------------------------------
# L2G scores per credible set, with their region
# --------------------------------------------------------------------------------------


def score_table(
    l2g: pl.DataFrame,
    credible_sets: pl.DataFrame,
    signals: pl.DataFrame,
    membership: pl.DataFrame,
    studies: pl.DataFrame,
) -> pl.DataFrame:
    """One row per (credible set, gene) L2G score, labelled with region and publication.

    A credible set finds its locus through the signal table: the signal ID of a
    credible set is ``ot:<study_id>:<lead_variant_id>``. Every credible set must map to
    exactly one signal and every L2G row to a known credible set, or this fails.
    """
    _require_columns(
        l2g, ["credible_set_id", "gene_id", "l2g_score", "rank_in_credible_set"], "l2g"
    )
    cs = credible_sets.with_columns(
        ("ot:" + pl.col("study_id") + ":" + pl.col("lead_variant_id")).alias("signal_id")
    )
    if cs["credible_set_id"].n_unique() != cs.height:
        raise GeneEvidenceError("duplicate credible_set_id")
    if cs["signal_id"].n_unique() != cs.height:
        raise GeneEvidenceError("two credible sets share a (study, lead variant) signal ID")
    cs = cs.join(signals.select("signal_id", "locus_id"), on="signal_id", how="left").join(
        membership, on="locus_id", how="left"
    )
    if cs["region_id"].null_count():
        raise GeneEvidenceError(
            f"{cs['region_id'].null_count()} credible sets do not map to a signal and region"
        )
    # A publication is identified by its PubMed ID. Without one, the study counts as
    # its own publication rather than being silently grouped with others.
    pubs = studies.select(
        "study_id",
        pl.coalesce(pl.col("pubmed_id"), pl.col("study_id")).alias("publication"),
    )
    cs = cs.join(pubs, on="study_id", how="left")
    if cs["publication"].null_count():
        raise GeneEvidenceError("credible set from a study missing in the study table")
    if l2g.select("credible_set_id", "gene_id").is_duplicated().any():
        raise GeneEvidenceError("duplicate (credible set, gene) L2G rows")
    if l2g.filter(pl.col("l2g_score").is_null() | ~pl.col("l2g_score").is_between(0, 1)).height:
        raise GeneEvidenceError("L2G score null or outside 0-1")
    scores = l2g.select("credible_set_id", "gene_id", "l2g_score", "rank_in_credible_set").join(
        cs.select("credible_set_id", "study_id", "publication", "confidence", "region_id"),
        on="credible_set_id",
        how="left",
    )
    if scores["region_id"].null_count():
        raise GeneEvidenceError(
            f"{scores['region_id'].null_count()} L2G rows name an unknown credible set"
        )
    return scores


def tier_per_gene_region(scores: pl.DataFrame, threshold: float) -> pl.DataFrame:
    """Apply the G1/G2/G3 rules of the module docstring to L2G-scored (gene, region)s."""
    at = pl.col("l2g_score") >= threshold
    first = pl.col("rank_in_credible_set") == 1
    agg = scores.group_by("gene_id", "region_id").agg(
        (at & first & (pl.col("confidence") == SUSIE_CONFIDENCE)).any().alias("_susie_first"),
        (at & first).any().alias("_first"),
        pl.col("publication").filter(at).n_unique().alias("_pubs_at"),
    )
    return agg.select(
        "gene_id",
        "region_id",
        pl.when(pl.col("_susie_first") & (pl.col("_pubs_at") >= MIN_PUBLICATIONS_G1))
        .then(pl.lit("G1"))
        .when(pl.col("_first"))
        .then(pl.lit("G2"))
        .otherwise(pl.lit("G3"))
        .alias("genetic_tier"),
    )


def l2g_gene_locus(scores: pl.DataFrame, threshold: float = L2G_THRESHOLD) -> pl.DataFrame:
    """One row per (gene, region) with an L2G score, plus its strongest competitor.

    The competitor is the other gene with the highest best score in the same region.
    It is kept on the row so that a near-tie (AR against EDA2R, say) cannot be hidden by
    reporting only a winner. Genes tied for the best score are all ``is_top_gene``.
    """
    per = scores.group_by("gene_id", "region_id").agg(
        pl.col("l2g_score").max().alias("best_l2g"),
        pl.col("credible_set_id").n_unique().cast(pl.UInt32).alias("n_credible_sets"),
        (pl.col("rank_in_credible_set") == 1).sum().cast(pl.UInt32).alias("n_rank1"),
        pl.col("study_id").n_unique().cast(pl.UInt32).alias("n_studies"),
        pl.col("publication").n_unique().cast(pl.UInt32).alias("n_publications"),
        pl.col("confidence").max().alias("best_confidence"),
    )
    ranked = per.sort(["region_id", "best_l2g", "gene_id"], descending=[False, True, False])
    top2 = ranked.group_by("region_id", maintain_order=True).agg(
        pl.col("gene_id").head(2).alias("_g"), pl.col("best_l2g").head(2).alias("_s")
    )
    per = per.join(top2, on="region_id", how="left").with_columns(
        (pl.col("best_l2g") == pl.col("_s").list.get(0)).alias("is_top_gene"),
        (pl.col("gene_id") == pl.col("_g").list.get(0)).alias("_is_first"),
    )
    # The first-listed gene's competitor is the second-listed; everyone else's is the first.
    per = per.with_columns(
        pl.when(pl.col("_is_first"))
        .then(pl.col("_g").list.get(1, null_on_oob=True))
        .otherwise(pl.col("_g").list.get(0))
        .alias("top_competitor_gene_id"),
        pl.when(pl.col("_is_first"))
        .then(pl.col("_s").list.get(1, null_on_oob=True))
        .otherwise(pl.col("_s").list.get(0))
        .alias("top_competitor_l2g"),
    ).with_columns((pl.col("best_l2g") - pl.col("top_competitor_l2g")).alias("l2g_margin"))
    per = per.with_columns(
        (pl.col("l2g_margin").abs() < NEAR_TIE_MARGIN).fill_null(False).alias("is_near_tie"),
        pl.lit("l2g").alias("evidence_type"),
    )
    return per.join(
        tier_per_gene_region(scores, threshold),
        on=["gene_id", "region_id"],
        how="left",
        validate="1:1",
    ).drop("_g", "_s", "_is_first")


# --------------------------------------------------------------------------------------
# Proximity candidates
# --------------------------------------------------------------------------------------


def proximity_candidates(
    regions: pl.DataFrame,
    genes: pl.DataFrame,
    scored: pl.DataFrame,
    window_bp: int = PROXIMITY_BP,
) -> pl.DataFrame:
    """Protein-coding genes near a region that Open Targets did not score there.

    Applies to (a) regions with no L2G-scored gene at all, and (b) manual blocks, where
    genes already scored in the block are skipped. ``tss_distance_bp`` is the distance
    from the gene's transcription start site to the span of the region's lead variants
    (0 if inside); ``proximity_rank`` orders genes by it within the region.

    Assumption: the causal gene's TSS is within ``window_bp``. That is false for
    long-range regulation, and a region with no gene in the window gets no row (those
    regions are counted in the report).
    """
    scored_regions = set(scored["region_id"].unique().to_list())
    targets = regions.with_columns(
        pl.when(~pl.col("region_id").is_in(list(scored_regions)))
        .then(pl.lit("region_without_l2g"))
        .when(pl.col("manual_block").is_not_null())
        .then(pl.lit("unscored_gene_in_manual_block"))
        .otherwise(None)
        .alias("proximity_basis")
    ).filter(pl.col("proximity_basis").is_not_null())
    coding = genes.filter(pl.col("biotype") == "protein_coding").select("gene_id", "chrom", "tss")
    near = (
        targets.select("region_id", "chrom", "start", "end", "proximity_basis")
        .join(coding, on="chrom", how="inner")
        .with_columns(
            pl.when(pl.col("tss") < pl.col("start"))
            .then(pl.col("start") - pl.col("tss"))
            .when(pl.col("tss") > pl.col("end"))
            .then(pl.col("tss") - pl.col("end"))
            .otherwise(0)
            .alias("tss_distance_bp")
        )
        .filter(pl.col("tss_distance_bp") <= window_bp)
        .join(scored.select("gene_id", "region_id"), on=["gene_id", "region_id"], how="anti")
    )
    return near.with_columns(
        pl.col("tss_distance_bp")
        .rank("ordinal")
        .over("region_id", order_by=["tss_distance_bp", "gene_id"])
        .cast(pl.UInt32)
        .alias("proximity_rank"),
        pl.lit("proximity_only").alias("evidence_type"),
        pl.lit("G4").alias("genetic_tier"),
    ).select(
        "gene_id",
        "region_id",
        "evidence_type",
        "genetic_tier",
        "tss_distance_bp",
        "proximity_rank",
        "proximity_basis",
    )


def build_gene_locus(
    scores: pl.DataFrame,
    regions: pl.DataFrame,
    genes: pl.DataFrame,
    threshold: float = L2G_THRESHOLD,
) -> pl.DataFrame:
    """Stack L2G rows and proximity rows into the (gene, region) table."""
    scored = l2g_gene_locus(scores, threshold)
    near = proximity_candidates(regions, genes, scored)
    both = pl.concat([scored, near], how="diagonal")
    assert_known_gene_ids(both["gene_id"], genes, context="gene_locus")
    gene_cols = genes.select(
        "gene_id", "symbol", "biotype", "tss", pl.col("chrom").alias("_gchrom")
    )
    out = (
        both.join(gene_cols, on="gene_id", how="left", validate="m:1")
        .join(
            genes.select(
                pl.col("gene_id").alias("top_competitor_gene_id"),
                pl.col("symbol").alias("top_competitor_symbol"),
            ),
            on="top_competitor_gene_id",
            how="left",
        )
        .join(
            regions.select(
                "region_id",
                "chrom",
                "start",
                "end",
                pl.col("is_wide").alias("in_wide_region"),
                pl.col("manual_block").is_not_null().alias("in_manual_block"),
                pl.col("is_chrom_x").alias("on_chrom_x"),
            ),
            on="region_id",
            how="left",
            validate="m:1",
        )
    )
    off = out.filter(pl.col("chrom") != pl.col("_gchrom"))
    if off.height:
        raise GeneEvidenceError(
            f"{off.height} genes are on a different chromosome from their region, "
            f"e.g. {off['gene_id'].head(3).to_list()}"
        )
    out = out.with_columns(
        pl.when(pl.col("tss") < pl.col("start"))
        .then(pl.col("start") - pl.col("tss"))
        .when(pl.col("tss") > pl.col("end"))
        .then(pl.col("tss") - pl.col("end"))
        .otherwise(0)
        .alias("tss_distance_bp")
    )
    out = out.select(list(GENE_LOCUS_SCHEMA)).cast(GENE_LOCUS_SCHEMA).sort("region_id", "gene_id")
    if out.select("gene_id", "region_id").is_duplicated().any():
        raise GeneEvidenceError("duplicate (gene, region) rows")
    return out


# --------------------------------------------------------------------------------------
# Rare-variant burden
# --------------------------------------------------------------------------------------


def filter_burden(burden: pl.DataFrame) -> tuple[pl.DataFrame, dict]:
    """Keep burden-evidence rows for the baldness disease IDs. Reports what exists.

    A row is kept if ANY disease-ID column holds one of the IDs: Open Targets has both
    the ID it assigned (``diseaseId``) and the ones the source supplied (the
    ``...FromSource...`` columns). The source's own trait text is also searched for
    baldness words so that evidence filed under an unexpected ID is noticed; such rows
    are reported, not used.
    """
    id_cols = [
        c
        for c in burden.columns
        if "disease" in c.lower() and c.lower().endswith("id") and burden.schema[c] == pl.String
    ]
    if "diseaseId" not in id_cols or "targetId" not in burden.columns:
        raise GeneEvidenceError(
            f"burden evidence schema changed: disease ID columns {id_cols}, "
            f"targetId present: {'targetId' in burden.columns}"
        )
    kept = burden.filter(
        pl.any_horizontal([pl.col(c).is_in(list(BURDEN_DISEASE_IDS)) for c in id_cols])
    )
    text_hits = 0
    if "diseaseFromSource" in burden.columns:
        text_hits = burden.filter(
            pl.col("diseaseFromSource").str.contains(BURDEN_TEXT_PATTERN)
        ).height
    report = {
        "source": BURDEN_SOURCE,
        "rows_in_source": burden.height,
        "disease_id_columns_checked": id_cols,
        "disease_ids": list(BURDEN_DISEASE_IDS),
        "rows_per_id_column": {
            c: burden.filter(pl.col(c).is_in(list(BURDEN_DISEASE_IDS))).height for c in id_cols
        },
        "rows_kept": kept.height,
        "genes_kept": kept["targetId"].n_unique() if kept.height else 0,
        "rows_whose_source_trait_text_mentions_baldness": text_hits,
    }
    return kept, report


# --------------------------------------------------------------------------------------
# Androgen pathway label
# --------------------------------------------------------------------------------------


def androgen_pathway_table(genes: pl.DataFrame) -> pl.DataFrame:
    """Resolve :data:`ANDROGEN_PATHWAY` symbols to gene IDs. Fails if any is unresolved."""
    resolved = resolve_symbols(list(ANDROGEN_PATHWAY), genes)
    bad = resolved.filter(pl.col("gene_id").is_null())
    if bad.height:
        raise GeneEvidenceError(
            "androgen pathway symbols did not resolve to exactly one gene: "
            f"{dict(bad.select('input_symbol', 'resolution').iter_rows())}"
        )
    if resolved["gene_id"].n_unique() != resolved.height:
        raise GeneEvidenceError("two androgen pathway symbols resolved to one gene")
    return resolved.with_columns(
        pl.col("input_symbol")
        .replace_strict({k: v[0] for k, v in ANDROGEN_PATHWAY.items()})
        .alias("androgen_pathway_role"),
        pl.col("input_symbol")
        .replace_strict({k: v[1] for k, v in ANDROGEN_PATHWAY.items()})
        .alias("androgen_pathway_note"),
    )


# --------------------------------------------------------------------------------------
# One row per gene
# --------------------------------------------------------------------------------------


def build_gene_genetic(
    gene_locus: pl.DataFrame,
    regions: pl.DataFrame,
    genes: pl.DataFrame,
    burden_gene_ids: set[str],
    androgen: pl.DataFrame,
) -> pl.DataFrame:
    """Collapse (gene, region) rows to one row per gene.

    ``genetic_tier`` is the gene's best tier over its regions and ``tier_region_id`` the
    region that earned it. ``best_region_id`` is the region with the gene's highest L2G
    score (for proximity-only genes, the region whose leads are closest);
    ``max_neglog10_p`` is that region's strongest association and describes the REGION,
    not the gene. Counts of studies and publications are the maximum over regions.
    """
    gl = gene_locus.join(
        regions.select("region_id", "max_neglog10_p"), on="region_id", how="left", validate="m:1"
    ).with_columns(
        pl.col("genetic_tier")
        .replace_strict({t: i for i, t in enumerate(TIERS)}, return_dtype=pl.Int8)
        .alias("_tier_rank")
    )
    by_tier = gl.sort(
        ["gene_id", "_tier_rank", "best_l2g", "tss_distance_bp", "region_id"],
        descending=[False, False, True, False, False],
        nulls_last=True,
    ).unique("gene_id", keep="first", maintain_order=True)
    by_score = gl.sort(
        ["gene_id", "best_l2g", "tss_distance_bp", "region_id"],
        descending=[False, True, False, False],
        nulls_last=True,
    ).unique("gene_id", keep="first", maintain_order=True)
    agg = gl.group_by("gene_id").agg(
        pl.col("region_id").n_unique().cast(pl.UInt32).alias("n_regions"),
        pl.col("n_credible_sets").sum().fill_null(0).cast(pl.UInt32),
        pl.col("best_l2g").max(),
        pl.col("is_top_gene").sum().fill_null(0).cast(pl.UInt32).alias("n_regions_where_top_gene"),
        pl.col("best_confidence").max(),
        pl.col("n_studies").max().fill_null(0),
        pl.col("n_publications").max().fill_null(0),
        pl.col("in_wide_region").any(),
        pl.col("in_manual_block").any(),
        pl.col("is_near_tie").any().fill_null(False).alias("has_near_tie"),
        pl.col("evidence_type").unique().sort().alias("evidence_types"),
    )
    out = (
        agg.join(
            by_tier.select("gene_id", "genetic_tier", pl.col("region_id").alias("tier_region_id")),
            on="gene_id",
            validate="1:1",
        )
        .join(
            by_score.select(
                "gene_id", pl.col("region_id").alias("best_region_id"), "max_neglog10_p"
            ),
            on="gene_id",
            validate="1:1",
        )
        .join(genes.select("gene_id", "symbol", "biotype", "chrom"), on="gene_id", how="left")
        .join(androgen.select("gene_id", "androgen_pathway_role"), on="gene_id", how="left")
        .with_columns(
            pl.col("gene_id").is_in(list(burden_gene_ids)).alias("has_burden_evidence"),
            (pl.col("chrom") == "X").alias("on_chrom_x"),
            pl.col("androgen_pathway_role").is_not_null().alias("is_androgen_pathway"),
        )
        .with_columns(
            pl.when(pl.col("has_burden_evidence"))
            .then(pl.col("evidence_types").list.concat(pl.lit(["rare_variant_burden"])))
            .otherwise(pl.col("evidence_types"))
            .alias("evidence_types")
        )
    )
    out = out.select(list(GENE_GENETIC_SCHEMA)).cast(GENE_GENETIC_SCHEMA).sort("gene_id")
    if out["gene_id"].n_unique() != out.height:
        raise GeneEvidenceError("duplicate gene rows")
    assert_known_gene_ids(out["gene_id"], genes, context="gene_genetic")
    return out


def tier_counts(gene_genetic: pl.DataFrame) -> dict[str, int]:
    counts = dict(gene_genetic.group_by("genetic_tier").len().iter_rows())
    unknown = set(counts) - set(TIERS)
    if unknown:
        raise GeneEvidenceError(f"unknown tiers {unknown}")
    return {t: int(counts.get(t, 0)) for t in TIERS}


# --------------------------------------------------------------------------------------
# Run
# --------------------------------------------------------------------------------------


def _read_burden() -> pl.DataFrame:
    # Imported here so that the pure table functions above can be tested without
    # touching the storage layer.
    from aga.manifest import load_lock
    from aga.normalize import read_parquet_source

    return read_parquet_source(BURDEN_SOURCE, load_lock())


def run(log=print, *, out_dir: Path | None = None, burden: pl.DataFrame | None = None) -> dict:
    """Rebuild every output from the normalized tables. Returns the report dict.

    Deterministic: the same inputs give byte-identical tables (every table is sorted on
    its key and no step depends on row order). ``burden`` can be passed to avoid the S3
    read in tests; by default it is read through the manifest with checksum checks.
    """
    out_dir = EVIDENCE_DIR if out_dir is None else out_dir
    genes = pl.read_parquet(NORMALIZED_DIR / "genes" / "genes.parquet")
    studies = pl.read_parquet(NORMALIZED_DIR / "opentargets" / "studies.parquet")
    credible_sets = pl.read_parquet(NORMALIZED_DIR / "opentargets" / "credible_sets.parquet")
    l2g = pl.read_parquet(NORMALIZED_DIR / "opentargets" / "l2g.parquet")
    signals = pl.read_parquet(LOCI_DIR / "signals.parquet")
    loci = pl.read_parquet(LOCI_DIR / "loci.parquet")
    if genes["gene_id"].n_unique() != genes.height:
        raise GeneEvidenceError("duplicate gene_id in the gene table")
    assert_known_gene_ids(l2g["gene_id"], genes, context="l2g")

    membership, regions = build_regions(loci)
    log(
        f"regions: {loci.height} loci -> {regions.height} regions "
        f"({int(regions['is_wide'].sum())} wide, {int(regions['is_chrom_x'].sum())} on chrX)"
    )
    scores = score_table(l2g, credible_sets, signals, membership, studies)
    gene_locus = build_gene_locus(scores, regions, genes)

    burden_all = _read_burden() if burden is None else burden
    burden_kept, burden_report = filter_burden(burden_all)
    burden_ids = set(burden_kept["targetId"].unique().to_list())
    if burden_ids:
        assert_known_gene_ids(burden_kept["targetId"], genes, context="burden")
    in_table = set(gene_locus["gene_id"].unique().to_list())
    # A gene with burden evidence but no region row is NOT added to the gene table
    # (no tier rule covers it); it is listed here so that it cannot be lost quietly.
    burden_report["genes_with_burden_but_no_region"] = sorted(burden_ids - in_table)
    log(
        f"burden: {burden_report['rows_kept']} of {burden_report['rows_in_source']} rows "
        f"match {list(BURDEN_DISEASE_IDS)}"
    )

    androgen = androgen_pathway_table(genes)
    gene_genetic = build_gene_genetic(gene_locus, regions, genes, burden_ids, androgen)

    # ---- sanity checks ----------------------------------------------------------------
    covered = set(membership["locus_id"].to_list())
    if covered != set(loci["locus_id"].to_list()):
        raise GeneEvidenceError("region membership does not cover every locus")
    if int(regions["n_loci"].sum()) != loci.height:
        raise GeneEvidenceError("region member counts do not add up to the locus count")
    if int(regions["n_signals"].sum()) != signals.height:
        raise GeneEvidenceError("region signal counts do not add up to the signal count")
    scored_pairs = scores.select("gene_id", "region_id").unique().height
    if gene_locus.filter(pl.col("evidence_type") == "l2g").height != scored_pairs:
        raise GeneEvidenceError("an L2G-scored (gene, region) pair was lost or duplicated")
    if gene_genetic.height != gene_locus["gene_id"].n_unique():
        raise GeneEvidenceError("gene table does not match the (gene, region) table")

    controls = resolve_symbols(list(POSITIVE_CONTROLS), genes)
    if controls["gene_id"].null_count():
        raise GeneEvidenceError(f"positive control symbols unresolved: {controls}")
    control_rows = controls.join(
        gene_genetic.select(
            "gene_id", "genetic_tier", "best_l2g", "best_region_id", "n_regions", "on_chrom_x"
        ),
        on="gene_id",
        how="left",
    )
    missing = control_rows.filter(pl.col("genetic_tier").is_null())["input_symbol"].to_list()
    if missing:
        raise GeneEvidenceError(f"positive controls absent from the gene table: {missing}")

    # ---- sensitivity of the tiers to the L2G threshold -------------------------------
    sensitivity = {}
    for t in L2G_SENSITIVITY:
        gl_t = build_gene_locus(scores, regions, genes, threshold=t)
        gg_t = build_gene_genetic(gl_t, regions, genes, burden_ids, androgen)
        sensitivity[f"{t:.1f}"] = tier_counts(gg_t)
    if sensitivity[f"{L2G_THRESHOLD:.1f}"] != tier_counts(gene_genetic):
        raise GeneEvidenceError("default-threshold tier counts are not reproducible")

    cs_with_l2g = scores["credible_set_id"].n_unique()
    regions_with_cs = (
        credible_sets.with_columns(
            ("ot:" + pl.col("study_id") + ":" + pl.col("lead_variant_id")).alias("signal_id")
        )
        .join(signals.select("signal_id", "locus_id"), on="signal_id")
        .join(membership, on="locus_id")["region_id"]
        .unique()
    )
    scored_regions = set(scores["region_id"].unique().to_list())
    prox = gene_locus.filter(pl.col("evidence_type") == "proximity_only")
    prox_no_l2g = prox.filter(pl.col("proximity_basis") == "region_without_l2g")
    unscored_regions = regions.filter(~pl.col("region_id").is_in(list(scored_regions)))
    near_ties = gene_locus.filter(pl.col("is_top_gene") & pl.col("is_near_tie"))
    ar_block = regions.filter(pl.col("manual_block").is_not_null())
    by_tier_flags = (
        gene_genetic.group_by("genetic_tier")
        .agg(
            pl.len().alias("genes"),
            pl.col("on_chrom_x").sum().alias("on_chrom_x"),
            pl.col("in_wide_region").sum().alias("in_wide_region"),
            pl.col("in_manual_block").sum().alias("in_manual_block"),
            pl.col("is_androgen_pathway").sum().alias("androgen_pathway"),
            pl.col("has_near_tie").sum().alias("has_near_tie"),
        )
        .sort("genetic_tier")
    )
    report = {
        "open_targets_release": OPEN_TARGETS_RELEASE,
        "parameters": {
            "l2g_threshold": L2G_THRESHOLD,
            "min_publications_g1": MIN_PUBLICATIONS_G1,
            "susie_confidence": SUSIE_CONFIDENCE,
            "wide_region_bp": WIDE_REGION_BP,
            "proximity_bp": PROXIMITY_BP,
            "near_tie_margin": NEAR_TIE_MARGIN,
            "manual_blocks": {k: list(v) for k, v in MANUAL_BLOCKS.items()},
        },
        "regions": {
            "loci": loci.height,
            "loci_with_shoulder_of": int(loci["shoulder_of"].is_not_null().sum()),
            "regions": regions.height,
            "regions_with_more_than_one_locus": int((regions["n_loci"] > 1).sum()),
            "wide": int(regions["is_wide"].sum()),
            "wide_region_ids": regions.filter(pl.col("is_wide"))["region_id"].to_list(),
            "on_chrom_x": int(regions["is_chrom_x"].sum()),
            "raw_only": int(regions["raw_only"].sum()),
            "with_credible_sets": regions_with_cs.len(),
            "with_l2g_scored_gene": len(scored_regions),
            "without_l2g_scored_gene": unscored_regions.height,
            "with_credible_sets_but_no_l2g": len(set(regions_with_cs.to_list()) - scored_regions),
            "manual_blocks": ar_block.select(
                "manual_block", "region_id", "start", "end", "n_loci", "n_signals"
            ).to_dicts(),
        },
        "credible_sets": {
            "total": credible_sets.height,
            "with_l2g": cs_with_l2g,
            "without_l2g": credible_sets.height - cs_with_l2g,
        },
        "gene_locus": {
            "rows": gene_locus.height,
            "l2g_rows": gene_locus.height - prox.height,
            "proximity_rows": prox.height,
            "proximity_rows_by_basis": dict(prox.group_by("proximity_basis").len().iter_rows()),
            "unscored_regions_with_a_proximity_gene": prox_no_l2g["region_id"].n_unique(),
            "unscored_regions_with_no_gene_in_window": unscored_regions.height
            - prox_no_l2g["region_id"].n_unique(),
            "regions_whose_top_gene_is_in_a_near_tie": near_ties["region_id"].n_unique(),
        },
        "gene_genetic": {
            "genes": gene_genetic.height,
            "tier_counts": tier_counts(gene_genetic),
            "tier_counts_by_l2g_threshold": sensitivity,
            "flags_by_tier": by_tier_flags.to_dicts(),
            "genes_in_more_than_one_region": int((gene_genetic["n_regions"] > 1).sum()),
            "androgen_pathway_genes_present": gene_genetic.filter(pl.col("is_androgen_pathway"))
            .select("symbol", "genetic_tier", "best_l2g", "androgen_pathway_role")
            .sort("symbol")
            .to_dicts(),
        },
        "androgen_pathway_list": androgen.select(
            "input_symbol", "gene_id", "resolution", "androgen_pathway_role"
        ).to_dicts(),
        "burden": burden_report,
        "positive_controls": control_rows.select(
            pl.col("input_symbol").alias("symbol"),
            "gene_id",
            "genetic_tier",
            "best_l2g",
            "best_region_id",
            "n_regions",
            "on_chrom_x",
        ).to_dicts(),
        "checks_passed": [
            "every locus is in exactly one region",
            "region signal counts sum to the signal table",
            "every gene_id exists in the gene table",
            "no duplicate (gene, region) rows",
            "no L2G-scored (gene, region) pair lost",
            "all positive controls present",
            "default tier counts reproduce",
        ],
    }

    out_dir.mkdir(parents=True, exist_ok=True)
    regions.write_parquet(out_dir / "regions.parquet")
    gene_locus.write_parquet(out_dir / "gene_locus.parquet")
    gene_genetic.write_parquet(out_dir / "gene_genetic.parquet")
    (out_dir / "genetic_report.json").write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n"
    )
    log(f"gene_locus: {gene_locus.height} rows; gene_genetic: {gene_genetic.height} genes")
    log(f"tiers at L2G >= {L2G_THRESHOLD}: {report['gene_genetic']['tier_counts']}")
    return report
