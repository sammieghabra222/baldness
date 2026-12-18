"""Parsers for Open Targets Platform 26.12 bulk tables.

Open Targets has already fine-mapped the baldness GWAS and scored nearby genes. We
reuse that (decisions D004), restricted to the studies attached to our two disease IDs.

Traps these parsers exist to catch (all seen during identifier verification):

* The trait is split across two disease IDs holding different studies. We take the
  union and de-duplicate by study.
* The fine-mapping method is spelled differently across releases and surfaces
  (``SuSiE_inf``, ``SuSiE-inf``, ``SuSie``). Unknown spellings fail.
* The API spells chromosome X ``chrx``; the 26.12 bulk files spell it ``X``. Everything
  goes through ``normalize_chrom`` so either works and anything else fails.
* Credible-set IDs change every release. We keep them only as within-release join keys
  and expose ``(study_id, lead_variant_id)`` as the stable identity.
* ``locusStart``/``locusEnd`` are the fine-mapping window, not the credible set's
  extent, and for top-hit sets they equal the lead position.
"""

from __future__ import annotations

import polars as pl

from aga import config
from aga.genome import CHROMS, normalize_chrom_expr

DISEASE_IDS = ("MONDO_0005339", "EFO_0007825")  # androgenetic alopecia; balding measurement

#: Studies that must be present, or we are not looking at the data we verified.
REQUIRED_STUDIES = (
    "GCST007020",  # Yap 2018
    "GCST90043616", "GCST90043617", "GCST90043618", "GCST90043619",  # Jiang 2021
)  # fmt: skip

#: Every spelling seen so far -> canonical method name.
METHOD_SPELLINGS = {
    "PICS": "PICS",
    "SuSiE_inf": "SuSiE_inf",
    "SuSiE-inf": "SuSiE_inf",
    "SuSiE": "SuSiE",
    "SuSie": "SuSiE",
}

#: Confidence tiers per the 26.12 release notes.
CONFIDENCE_MEANING = {
    4: "SuSiE, in-sample LD",
    3: "SuSiE, out-of-sample LD",
    2: "PICS from summary statistics",
    1: "PICS from a published top hit",
}

#: Counts verified against the live 26.12 API on 2026-12-17. The release is pinned, so
#: any difference means we are reading something other than what was verified.
EXPECTED = {
    "studies": 34,
    "credible_sets": 1548,
    "susie_inf_sets": 799,
    "pics_sets": 749,
    "chrom_x_sets": 28,
    "yap_sets": 350,
    "yap_chrom_x_sets": 13,
}

CREDIBLE_SET_SCHEMA = {
    "credible_set_id": pl.String,  # valid within this Open Targets release only
    "ot_release": pl.String,
    "study_id": pl.String,
    "build": pl.String,
    "chrom": pl.String,
    "lead_pos": pl.Int64,
    "lead_variant_id": pl.String,
    "method": pl.String,
    "confidence": pl.Int8,
    "from_top_hit": pl.Boolean,
    "quality_controls": pl.List(pl.String),
}


class OpenTargetsFormatError(ValueError):
    pass


def select_studies(study: pl.DataFrame) -> pl.DataFrame:
    """GWAS studies attached to either disease ID, one row per study."""
    hit = study.filter(
        pl.col("diseaseIds").list.eval(pl.element().is_in(list(DISEASE_IDS))).list.any()
    )
    if hit["studyId"].n_unique() != hit.height:
        raise OpenTargetsFormatError("a study appears more than once in the study index")
    non_gwas = hit.filter((pl.col("studyType") != "gwas").fill_null(True))
    if non_gwas.height:
        raise OpenTargetsFormatError(f"{non_gwas.height} non-GWAS studies under the disease IDs")
    missing = set(REQUIRED_STUDIES) - set(hit["studyId"].to_list())
    if missing:
        raise OpenTargetsFormatError(f"required studies absent: {sorted(missing)}")
    out = hit.select(
        pl.col("studyId").alias("study_id"),
        pl.lit(config.OPEN_TARGETS_RELEASE).alias("ot_release"),
        pl.col("projectId").alias("project_id"),
        pl.col("traitFromSource").alias("trait"),
        pl.col("diseaseIds")
        .list.eval(pl.element().filter(pl.element().is_in(DISEASE_IDS)))
        .list.sort()
        .alias("disease_ids"),
        pl.col("publicationFirstAuthor").alias("first_author"),
        pl.col("publicationDate").alias("publication_date"),
        pl.col("pubmedId").alias("pubmed_id"),
        pl.col("nSamples").cast(pl.Int64).alias("n_samples"),
        pl.col("nCases").cast(pl.Int64).alias("n_cases"),
        pl.col("hasSumstats").alias("has_sumstats"),
        pl.col("cohorts").alias("cohorts"),
    )
    return out.sort("study_id")


def select_credible_sets(credible_set: pl.DataFrame, study_ids: list[str]) -> pl.DataFrame:
    """Credible sets of the given studies, on canonical conventions."""
    cs = credible_set.filter(pl.col("studyId").is_in(study_ids))
    if cs["id"].n_unique() != cs.height:
        raise OpenTargetsFormatError("duplicate credible set ids")
    methods = cs["fineMappingMethod"].cast(pl.String)
    unknown = set(methods.unique().to_list()) - METHOD_SPELLINGS.keys()
    if unknown:
        raise OpenTargetsFormatError(f"unknown fine-mapping method spellings {sorted(unknown)}")
    # leadVariantId is "chrom_pos_ref_alt"; ref/alt may themselves be long but never
    # contain "_", so splitting from the left is safe for the first two fields.
    parts = pl.col("leadVariantId").str.splitn("_", 3)
    out = cs.with_columns(
        normalize_chrom_expr("chromosome").alias("chrom"),
        parts.struct.field("field_0").alias("_id_chrom"),
        parts.struct.field("field_1").cast(pl.Int64, strict=False).alias("lead_pos"),
        methods.replace_strict(METHOD_SPELLINGS, return_dtype=pl.String).alias("method"),
    ).with_columns(normalize_chrom_expr("_id_chrom").alias("_id_chrom_norm"))
    bad = out.filter(
        pl.col("chrom").is_null()
        | pl.col("lead_pos").is_null()
        | (pl.col("lead_pos") < 1)
        | (pl.col("chrom") != pl.col("_id_chrom_norm")).fill_null(True)
    )
    if bad.height:
        raise OpenTargetsFormatError(
            f"{bad.height} credible sets with an unreadable chromosome or lead variant id, "
            f"e.g. {bad.select('chromosome', 'leadVariantId').head(3).rows()}"
        )
    conf = out["confidence"]
    if conf.null_count() or not set(conf.unique().to_list()) <= CONFIDENCE_MEANING.keys():
        raise OpenTargetsFormatError(
            f"confidence values outside 1-4: {sorted(conf.unique().to_list())}"
        )
    # Method and confidence tier must tell the same story.
    clash = out.filter(
        ((pl.col("method") == "PICS") & (pl.col("confidence") > 2))
        | ((pl.col("method") != "PICS") & (pl.col("confidence") < 3))
    )
    if clash.height:
        raise OpenTargetsFormatError(f"{clash.height} sets whose method and confidence disagree")
    dup = out.filter(pl.struct("studyId", "leadVariantId").is_duplicated())
    if dup.height:
        raise OpenTargetsFormatError(
            f"{dup.height} credible sets share (study, lead variant); the stable key is not unique"
        )
    out = out.select(
        pl.col("id").alias("credible_set_id"),
        pl.lit(config.OPEN_TARGETS_RELEASE).alias("ot_release"),
        pl.col("studyId").alias("study_id"),
        pl.lit(config.CANONICAL_BUILD).alias("build"),
        "chrom",
        "lead_pos",
        pl.col("leadVariantId").alias("lead_variant_id"),
        "method",
        pl.col("confidence").cast(pl.Int8),
        (pl.col("confidence") == 1).alias("from_top_hit"),
        pl.col("qualityControls").cast(pl.List(pl.String)).alias("quality_controls"),
    ).cast(CREDIBLE_SET_SCHEMA)
    return out.sort(
        pl.col("chrom").replace_strict({c: i for i, c in enumerate(CHROMS)}, return_dtype=pl.Int8),
        "lead_pos",
        "study_id",
        "credible_set_id",
    )


def observed_counts(studies: pl.DataFrame, cs: pl.DataFrame) -> dict[str, int]:
    yap = cs.filter(pl.col("study_id") == "GCST007020")
    return {
        "studies": studies.height,
        "credible_sets": cs.height,
        "susie_inf_sets": cs.filter(pl.col("method") == "SuSiE_inf").height,
        "pics_sets": cs.filter(pl.col("method") == "PICS").height,
        "chrom_x_sets": cs.filter(pl.col("chrom") == "X").height,
        "yap_sets": yap.height,
        "yap_chrom_x_sets": yap.filter(pl.col("chrom") == "X").height,
    }


def assert_expected(observed: dict[str, int], expected: dict[str, int] | None = None) -> None:
    expected = EXPECTED if expected is None else expected
    diff = {k: (observed.get(k), v) for k, v in expected.items() if observed.get(k) != v}
    if diff:
        raise OpenTargetsFormatError(
            f"Open Targets counts differ from the values verified on 2026-12-17 "
            f"(observed, expected): {diff}. The release is pinned, so this means the data "
            "read is not the data verified."
        )


def select_l2g(l2g: pl.DataFrame, credible_set_ids: list[str]) -> pl.DataFrame:
    """Locus-to-gene scores for the given credible sets, all candidate genes kept.

    Every scored gene is kept, not just the top one: at the main chrX locus AR and EDA2R
    are a near-tie, and a "top gene" column would hide that.
    """
    out = l2g.filter(pl.col("credibleSetId").is_in(credible_set_ids)).select(
        pl.col("credibleSetId").alias("credible_set_id"),
        pl.col("geneId").alias("gene_id"),
        pl.col("score").alias("l2g_score"),
        pl.col("features").alias("features"),
    )
    if out.filter(~pl.col("l2g_score").is_between(0, 1)).height or out["l2g_score"].null_count():
        raise OpenTargetsFormatError("L2G scores outside [0, 1] or null")
    if out.filter(pl.struct("credible_set_id", "gene_id").is_duplicated()).height:
        raise OpenTargetsFormatError("a gene is scored twice for one credible set")
    return out


def rank_l2g(l2g: pl.DataFrame) -> pl.DataFrame:
    """Rank genes within each credible set. Call once, on all L2G files together:

    the table is split across files with no promise that a set stays in one file.
    """
    if l2g.filter(pl.struct("credible_set_id", "gene_id").is_duplicated()).height:
        raise OpenTargetsFormatError("a (credible set, gene) pair appears twice across files")
    return l2g.sort("credible_set_id", pl.col("l2g_score") * -1, "gene_id").with_columns(
        pl.int_range(1, pl.len() + 1)
        .over("credible_set_id")
        .cast(pl.Int32)
        .alias("rank_in_credible_set"),
        pl.len().over("credible_set_id").cast(pl.Int32).alias("genes_scored"),
    )


VARIANT_COLUMNS = (
    "credibleSetId",
    "variantId",
    "posteriorProbability",
    "r2Overall",
    "pValueMantissa",
    "pValueExponent",
    "reportedBeta",
    "reportedStandardError",
)


def select_credible_set_variants(members: pl.DataFrame, cs: pl.DataFrame) -> pl.DataFrame:
    """Member variants of our credible sets, on canonical conventions.

    ``members`` holds rows already filtered to our credible-set ids (possibly from many
    files); ``cs`` is the normalized credible-set table. A credible set's members are
    the variants that together carry (usually) 95% of the probability of containing
    the causal variant. For PICS sets the members are an LD-based guess around a lead
    variant, not a statistical fine-mapping of the study's own data.
    """
    parts = pl.col("variantId").str.splitn("_", 3)
    out = members.with_columns(parts.struct.field("field_0").alias("_chrom")).select(
        pl.col("credibleSetId").alias("credible_set_id"),
        pl.col("variantId").alias("variant_id"),
        normalize_chrom_expr("_chrom").alias("chrom"),
        parts.struct.field("field_1").cast(pl.Int64, strict=False).alias("pos"),
        pl.col("posteriorProbability").cast(pl.Float64).alias("posterior_probability"),
        pl.col("r2Overall").cast(pl.Float64).alias("r2_with_lead"),
        # p = mantissa * 10^exponent, kept in log space (it underflows otherwise)
        (-(pl.col("pValueMantissa").cast(pl.Float64).log10() + pl.col("pValueExponent"))).alias(
            "neglog10_p"
        ),
        pl.col("reportedBeta").alias("beta"),
        pl.col("reportedStandardError").alias("se"),
    )
    if out.filter(pl.col("chrom").is_null() | pl.col("pos").is_null() | (pl.col("pos") < 1)).height:
        raise OpenTargetsFormatError("credible-set member with an unreadable variant id")
    if out.filter(pl.struct("credible_set_id", "variant_id").is_duplicated()).height:
        raise OpenTargetsFormatError("a variant is listed twice in one credible set")
    pip = out["posterior_probability"].drop_nulls()
    if pip.len() and (pip.min() < 0 or pip.max() > 1 + 1e-6):
        raise OpenTargetsFormatError("posterior probabilities outside [0, 1]")
    unknown = out.join(cs.select("credible_set_id"), on="credible_set_id", how="anti")
    if unknown.height:
        raise OpenTargetsFormatError(f"{unknown.height} member rows for credible sets not ours")
    wrong_chrom = out.join(
        cs.select("credible_set_id", pl.col("chrom").alias("set_chrom")), on="credible_set_id"
    ).filter(pl.col("chrom") != pl.col("set_chrom"))
    if wrong_chrom.height:
        raise OpenTargetsFormatError(f"{wrong_chrom.height} members on a different chromosome")
    return out.sort("credible_set_id", "pos", "variant_id")
