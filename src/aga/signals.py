"""Builds the table of association signals that locus collapsing works on.

Two kinds of signal:

* **Open Targets credible sets** for the 34 baldness studies. These carry Open Targets'
  fine-mapping and gene scores.
* **Raw clumps from Yap 2018.** Yap is the largest study and the only one with dense
  X-chromosome data, yet Open Targets holds it only as published top hits. So we also
  take every genome-wide significant variant in Yap's own statistics and clump them by
  distance. These signals say "Yap's raw data shows an association here"; they carry no
  fine-mapping and no gene scores (decisions D008).

A raw clump and a credible set at the same place are the same association and will fall
into one locus. A locus made only of raw clumps is NOT necessarily new: most are the
shoulder of a stronger neighbouring association (decisions D016).
"""

from __future__ import annotations

import polars as pl

from aga import config, loci

YAP_STUDY_ID = "GCST007020"
RAW_CLUMP_WINDOW_KB = 250


class SignalError(ValueError):
    pass


def from_credible_sets(cs: pl.DataFrame, variants: pl.DataFrame | None = None) -> pl.DataFrame:
    """Credible sets as signals. ``variants`` (credible_set_id, pos) gives real spans."""
    out = cs.select(
        pl.format("ot:{}:{}", "study_id", "lead_variant_id").alias("signal_id"),
        pl.lit("opentargets_credible_set").alias("source"),
        "study_id",
        "chrom",
        "lead_pos",
        "lead_variant_id",
        "method",
        "confidence",
        pl.lit(None, dtype=pl.Float64).alias("neglog10_p"),
        "credible_set_id",
    )
    if variants is not None:
        spans = variants.group_by("credible_set_id").agg(
            pl.col("pos").min().alias("start"),
            pl.col("pos").max().alias("end"),
            pl.len().cast(pl.Int64).alias("n_variants"),
        )
        out = out.join(spans, on="credible_set_id", how="left")
    else:
        out = out.with_columns(
            pl.lit(None, dtype=pl.Int64).alias("start"),
            pl.lit(None, dtype=pl.Int64).alias("end"),
            pl.lit(None, dtype=pl.Int64).alias("n_variants"),
        )
    # A span must contain its lead; where the span is unknown it is the lead itself.
    out = out.with_columns(
        pl.min_horizontal(pl.col("start").fill_null(pl.col("lead_pos")), "lead_pos").alias("start"),
        pl.max_horizontal(pl.col("end").fill_null(pl.col("lead_pos")), "lead_pos").alias("end"),
        pl.col("n_variants").fill_null(1),
    )
    return out.drop("credible_set_id").cast(loci.SIGNAL_SCHEMA).select(list(loci.SIGNAL_SCHEMA))


def from_yap_raw(yap: pl.DataFrame, window_kb: int = RAW_CLUMP_WINDOW_KB) -> pl.DataFrame:
    """Distance clumps of Yap's genome-wide significant variants, as signals.

    Input: normalized Yap rows (any subset of columns including chrom, pos, neglog10_p).
    """
    gws = yap.filter(pl.col("neglog10_p") > loci.GWS_NEGLOG10_P).select(
        "chrom", "pos", "neglog10_p"
    )
    if gws.height == 0:
        raise SignalError("no genome-wide significant variants in Yap: wrong table?")
    clumps = loci.clump_by_distance(gws, window_kb)
    return clumps.select(
        pl.format("yap_raw:{}:{}", "chrom", "lead_pos").alias("signal_id"),
        pl.lit("yap_raw_clump").alias("source"),
        pl.lit(YAP_STUDY_ID).alias("study_id"),
        "chrom",
        "lead_pos",
        pl.format("{}_{}", "chrom", "lead_pos").alias("lead_variant_id"),
        pl.lit("distance_clump").alias("method"),
        pl.lit(None, dtype=pl.Int8).alias("confidence"),
        "neglog10_p",
        "start",
        "end",
        "n_variants",
    ).cast(loci.SIGNAL_SCHEMA)


def build_all(*, log=print) -> tuple[pl.DataFrame, pl.DataFrame | None]:
    """Signals from the normalized tables, plus credible-set membership if available."""
    norm = config.NORMALIZED_DIR
    for needed in ("opentargets", "yap2018"):
        if not (norm / needed / "_SUCCESS.json").exists():
            raise SignalError(f"normalized table {needed!r} is missing or incomplete")
    cs = pl.read_parquet(norm / "opentargets" / "credible_sets.parquet")
    members_path = norm / "opentargets_variants" / "credible_set_variants.parquet"
    members = shared = None
    if (norm / "opentargets_variants" / "_SUCCESS.json").exists():
        members = pl.read_parquet(members_path)
    else:
        log("NOTE credible-set member variants not normalized yet: linking by distance only")
    ot = from_credible_sets(cs, members)
    if members is not None:
        ids = cs.select(
            "credible_set_id",
            pl.format("ot:{}:{}", "study_id", "lead_variant_id").alias("signal_id"),
        )
        shared = members.join(ids, on="credible_set_id").select("signal_id", "variant_id")
    yap = pl.scan_parquet(norm / "yap2018" / "chrom=*.parquet").select("chrom", "pos", "neglog10_p")
    raw = from_yap_raw(yap.filter(pl.col("neglog10_p") > loci.GWS_NEGLOG10_P).collect())
    signals = pl.concat([ot, raw])
    loci.validate_signals(signals)
    return signals, shared
