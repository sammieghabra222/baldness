"""Parser for Pan-UK Biobank summary statistics, field 2395 (hair/balding pattern).

Four files, one per picture: "men who chose pattern k" versus all other men. GRCh37.
Facts verified 2026-12-17 (docs/identifier-verification.md).

Traps this parser exists to catch:

* The column set differs between files (46 columns for patterns 1-3, 34 for pattern 4),
  so columns are read by name, never by position.
* ``beta_meta`` is NOT the European effect: where the European result is flagged low
  confidence it silently becomes another ancestry's. We read the ``*_EUR`` columns.
* Pattern 1 is the non-bald picture, so a positive effect there means LESS baldness.
* None of the four passes Pan-UKB's own phenotype QC, so there are no ``*_meta_hq``
  columns to fall back on.
* The file is "bgzip": many gzip members concatenated. Python's gzip reads that
  transparently, which we rely on and test.
* Male dosage coding on chromosome X is undocumented (empirically 0/2).
"""

from __future__ import annotations

import io

import numpy as np
import polars as pl

from aga import config
from aga.genome import in_par_expr, neglog10_p_from_z, reverse_complement_expr
from aga.liftover import MAPPED, STATUS_NAMES, ChainMap
from aga.sumstats import SCHEMA

SOURCE_BUILD = "GRCh37"
ANCESTRY = "EUR"
VALID_CHROMS = {str(i) for i in range(1, 23)} | {"X"}

#: Columns we need, by name, and how to read them.
NEEDED = {
    "chr": pl.String,
    "pos": pl.Int64,
    "ref": pl.String,
    "alt": pl.String,
    f"af_cases_{ANCESTRY}": pl.Float64,
    f"af_controls_{ANCESTRY}": pl.Float64,
    f"beta_{ANCESTRY}": pl.Float64,
    f"se_{ANCESTRY}": pl.Float64,
    f"neglog10_pval_{ANCESTRY}": pl.Float64,
    f"low_confidence_{ANCESTRY}": pl.String,
}

#: Whether a positive effect means more baldness. Pattern 1 is "no hair loss"; patterns
#: 2 and 3 are intermediate pictures compared against both less-bald and more-bald men,
#: so their sign has no clean meaning.
RISK_SIGN = {1: -1, 2: None, 3: None, 4: 1}

#: Extra columns kept alongside the canonical ones.
EXTRA_SCHEMA = {
    "neglog10_p_source": pl.Float64,  # SAIGE's own value, for comparison with ours
    "low_confidence": pl.Boolean,
    "eaf_cases": pl.Float64,
}


class PanUkbFormatError(ValueError):
    pass


def study_label(coding: int) -> str:
    if coding not in RISK_SIGN:
        raise PanUkbFormatError(f"unknown field 2395 coding {coding}")
    return f"panukb_2395_{coding}"


def parse_header(line: bytes) -> list[str]:
    cols = line.decode().rstrip("\r\n").split("\t")
    missing = [c for c in NEEDED if c not in cols]
    if missing:
        raise PanUkbFormatError(f"header lacks required columns {missing}")
    if len(set(cols)) != len(cols):
        raise PanUkbFormatError("duplicate column names in header")
    return cols


def read_raw_chunk(chunk: bytes, columns: list[str]) -> pl.DataFrame:
    """Parse headerless rows, keeping only the needed columns, selected by name."""
    header = ("\t".join(columns) + "\n").encode()
    return pl.read_csv(
        io.BytesIO(header + chunk),
        separator="\t",
        has_header=True,
        columns=list(NEEDED),
        schema_overrides=NEEDED,
        null_values=["NA", "NaN", ""],
        quote_char=None,
    ).select(list(NEEDED))


class PanUkbStats:
    def __init__(self) -> None:
        self.rows = 0
        self.rows_without_eur_result = 0
        self.rows_low_confidence = 0
        self.lift_status: dict[str, int] = {}
        self.strand_flipped = 0
        self.mirror_pair_rows = 0
        self.rows_by_chrom: dict[str, int] = {}

    def add(self, target: dict, items: dict) -> None:
        for k, v in items.items():
            target[k] = target.get(k, 0) + int(v)


def normalize_chunk(
    raw: pl.DataFrame, coding: int, chain: ChainMap, stats: PanUkbStats
) -> pl.DataFrame:
    """Convert raw rows to the canonical schema plus EXTRA_SCHEMA."""
    out_schema = {**SCHEMA, **EXTRA_SCHEMA}
    if raw.height == 0:
        return pl.DataFrame(schema=out_schema)
    stats.rows += raw.height
    bad = set(raw["chr"].unique().to_list()) - VALID_CHROMS
    if bad:
        raise PanUkbFormatError(f"unexpected chromosome labels {sorted(bad)}")
    stats.add(stats.rows_by_chrom, dict(raw.group_by("chr").len().iter_rows()))
    not_dna = raw.filter(
        ~(pl.col("ref").str.contains(r"^[ACGT]+$") & pl.col("alt").str.contains(r"^[ACGT]+$"))
    )
    if not_dna.height:
        raise PanUkbFormatError(
            f"{not_dna.height} rows with non-DNA alleles, e.g. {not_dna.head(3).rows()}"
        )
    lc = raw[f"low_confidence_{ANCESTRY}"]
    unknown_flags = set(lc.drop_nulls().unique().to_list()) - {"true", "false"}
    if unknown_flags:
        raise PanUkbFormatError(f"unexpected low_confidence values {sorted(unknown_flags)}")

    beta, se = pl.col(f"beta_{ANCESTRY}"), pl.col(f"se_{ANCESTRY}")
    has_result = beta.is_not_null() & se.is_not_null() & (se > 0) & beta.is_finite()
    stats.rows_without_eur_result += raw.height - int(raw.select(has_result.sum()).item())
    df = raw.filter(has_result)
    if df.height == 0:
        return pl.DataFrame(schema=out_schema)
    stats.rows_low_confidence += int((df[f"low_confidence_{ANCESTRY}"] == "true").sum())

    new_pos = np.full(df.height, -1, dtype=np.int64)
    flipped = np.zeros(df.height, dtype=bool)
    status = np.zeros(df.height, dtype=np.int8)
    chrom_arr, pos_arr = df["chr"].to_numpy(), df["pos"].to_numpy()
    for chrom in np.unique(chrom_arr):
        mask = chrom_arr == chrom
        new_pos[mask], flipped[mask], status[mask] = chain.lift(str(chrom), pos_arr[mask])
    names, counts = np.unique(status, return_counts=True)
    stats.add(
        stats.lift_status, {STATUS_NAMES[int(n)]: c for n, c in zip(names, counts, strict=True)}
    )
    df = df.with_columns(
        pl.col("pos").alias("pos_source"),
        pl.Series("pos", new_pos),
        pl.Series("strand_flipped", flipped),
        pl.Series("_st", status),
        pl.col("chr").alias("chrom"),
    ).filter(pl.col("_st") == MAPPED)
    stats.strand_flipped += int(df["strand_flipped"].sum())

    z = df[f"beta_{ANCESTRY}"].to_numpy() / df[f"se_{ANCESTRY}"].to_numpy()
    flip = pl.col("strand_flipped")
    variant_id = pl.concat_str(
        [pl.col("chr"), pl.col("pos_source").cast(pl.String), pl.col("ref"), pl.col("alt")],
        separator=":",
    )
    return df.select(
        pl.lit(study_label(coding)).alias("study"),
        pl.lit(config.CANONICAL_BUILD).alias("build"),
        "chrom",
        "pos",
        in_par_expr(config.CANONICAL_BUILD).alias("is_par"),
        # Pan-UKB: alt is the effect allele.
        pl.when(flip)
        .then(reverse_complement_expr("alt"))
        .otherwise(pl.col("alt"))
        .alias("effect_allele"),
        pl.when(flip)
        .then(reverse_complement_expr("ref"))
        .otherwise(pl.col("ref"))
        .alias("other_allele"),
        pl.col(f"af_controls_{ANCESTRY}").alias("eaf"),
        pl.col(f"beta_{ANCESTRY}").alias("beta"),
        pl.col(f"se_{ANCESTRY}").alias("se"),
        pl.Series("z", z),
        pl.Series("neglog10_p", neglog10_p_from_z(z)),
        "pos_source",
        pl.lit(SOURCE_BUILD).alias("source_build"),
        "strand_flipped",
        pl.lit("ok").alias("allele_status"),
        pl.lit("logit_one_pattern_vs_rest").alias("effect_scale"),
        variant_id.alias("source_variant_id"),
        pl.col(f"neglog10_pval_{ANCESTRY}").alias("neglog10_p_source"),
        (pl.col(f"low_confidence_{ANCESTRY}") == "true").alias("low_confidence"),
        pl.col(f"af_cases_{ANCESTRY}").alias("eaf_cases"),
    )
