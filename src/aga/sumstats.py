"""The canonical summary-statistics table and its validation.

Every GWAS source is converted to this one shape before anything else touches it, so
that build, allele orientation and p-value representation are settled once.
"""

from __future__ import annotations

import polars as pl

from aga import config
from aga.genome import CHROMS, is_dna_expr

#: Column name -> dtype. Position columns are 1-based.
SCHEMA: dict[str, pl.DataType] = {
    "study": pl.String,  # our study label, e.g. "yap2018"
    "build": pl.String,  # always config.CANONICAL_BUILD
    "chrom": pl.String,  # canonical: 1..22, X
    "pos": pl.Int64,  # GRCh38
    "is_par": pl.Boolean,  # pseudo-autosomal region of X
    "effect_allele": pl.String,  # null when allele_status == "placeholder"
    "other_allele": pl.String,
    "eaf": pl.Float64,  # frequency of the effect allele
    "beta": pl.Float64,  # per effect-allele dosage unit, on the study's own scale
    "se": pl.Float64,
    "z": pl.Float64,  # beta / se: the cross-study comparable quantity
    "neglog10_p": pl.Float64,  # from z, never from a float p-value
    "pos_source": pl.Int64,  # position in the source build, for audit
    "source_build": pl.String,
    "strand_flipped": pl.Boolean,  # alleles were reverse-complemented during liftover
    "allele_status": pl.String,  # "ok" | "placeholder" | "mirror_pair"
    "effect_scale": pl.String,  # e.g. "score_1_4", "male_0_2_dosage:score_1_4", "logit"
    "source_variant_id": pl.String,
}

ALLELE_STATUSES = ("ok", "placeholder", "mirror_pair")
KEY = ["chrom", "pos", "effect_allele", "other_allele"]


class SumstatsValidationError(ValueError):
    pass


def validate(df: pl.DataFrame, *, context: str) -> None:
    """Fail loudly if a table breaks the canonical contract."""
    problems: list[str] = []
    if dict(df.schema) != SCHEMA:
        want, got = SCHEMA, dict(df.schema)
        diff = {k: (got.get(k), want.get(k)) for k in want.keys() | got.keys()}
        diff = {k: v for k, v in diff.items() if v[0] != v[1]}
        raise SumstatsValidationError(f"{context}: schema mismatch (got, want): {diff}")
    if df.height == 0:
        raise SumstatsValidationError(f"{context}: empty table")

    def count(expr: pl.Expr) -> int:
        return int(df.select(expr.sum()).item())

    checks = {
        "build is not canonical": pl.col("build") != config.CANONICAL_BUILD,
        "non-canonical chromosome": ~pl.col("chrom").is_in(list(CHROMS)),
        "position < 1": pl.col("pos") < 1,
        "se not positive and finite": ~((pl.col("se") > 0) & pl.col("se").is_finite()),
        "beta not finite": ~pl.col("beta").is_finite(),
        "eaf outside [0, 1]": ~pl.col("eaf").is_between(0, 1),
        "unknown allele_status": ~pl.col("allele_status").is_in(list(ALLELE_STATUSES)),
        "ok row with non-DNA allele": (pl.col("allele_status") == "ok")
        & ~(is_dna_expr("effect_allele") & is_dna_expr("other_allele")).fill_null(False),
        "ok row with identical alleles": (pl.col("allele_status") == "ok")
        & (pl.col("effect_allele") == pl.col("other_allele")),
        "placeholder row with alleles set": (pl.col("allele_status") == "placeholder")
        & (pl.col("effect_allele").is_not_null() | pl.col("other_allele").is_not_null()),
        "is_par outside chromosome X": pl.col("is_par") & (pl.col("chrom") != "X"),
    }
    for name, expr in checks.items():
        n = count(expr.fill_null(True))
        if n:
            problems.append(f"{n} rows: {name}")
    required = [c for c in SCHEMA if c not in ("effect_allele", "other_allele")]
    for col in required:
        n = df[col].null_count()
        if n:
            problems.append(f"{n} nulls in {col}")
    if problems:
        raise SumstatsValidationError(f"{context}: " + "; ".join(problems))


def duplicate_keys(df: pl.DataFrame) -> pl.DataFrame:
    """Rows sharing (chrom, pos, alleles) regardless of which allele is the effect allele.

    The same variant listed twice, or once in each orientation, would be double-counted
    or matched ambiguously in every join downstream.
    """
    ok = df.filter(pl.col("allele_status") == "ok")
    a, b = pl.col("effect_allele"), pl.col("other_allele")
    keyed = ok.with_columns(
        pl.min_horizontal(a, b).alias("_a"), pl.max_horizontal(a, b).alias("_b")
    )
    dup = keyed.filter(pl.struct("chrom", "pos", "_a", "_b").is_duplicated())
    return dup.drop("_a", "_b").sort("chrom", "pos")


def mark_mirror_pairs(df: pl.DataFrame) -> pl.DataFrame:
    """Set ``allele_status = "mirror_pair"`` on two real variants that mirror each other.

    A source that records reference and alternate alleles can hold, at one position,
    both an insertion (A -> AGATG) and the matching deletion (AGATG -> A). They are
    different variants with different frequencies, but their allele pair is the same
    set. A dataset that only gives "allele 1 / allele 2" (Yap) cannot say which of the
    two it means, so matching either by position and alleles would be a guess. Marking
    them takes both out of cross-dataset joins (which use ``allele_status == "ok"``)
    while keeping the rows.

    Only exact mirrors are marked: two rows, one in each orientation. The same
    orientation twice is a true duplicate and is left for ``duplicate_keys`` to reject.
    """
    a, b = pl.col("effect_allele"), pl.col("other_allele")
    keyed = df.with_columns(
        pl.min_horizontal(a, b).alias("_a"), pl.max_horizontal(a, b).alias("_b")
    )
    key = ["chrom", "pos", "_a", "_b"]
    mirror = (
        (pl.col("allele_status") == "ok")
        & (pl.len().over(key) == 2)
        & (a.n_unique().over(key) == 2)
    )
    return keyed.with_columns(
        pl.when(mirror)
        .then(pl.lit("mirror_pair"))
        .otherwise("allele_status")
        .alias("allele_status")
    ).drop("_a", "_b")
