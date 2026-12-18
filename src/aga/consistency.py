"""Parsing consistency check and allele check (decisions D006, D012).

Yap 2018 and Pan-UK Biobank analysed the same UK Biobank men. If our parsing of both is
right (genome build conversion, which allele is the effect allele, sign conventions)
then at the same variant the two must agree on allele frequency and on the direction
of effect. Disagreement means a bug of ours.

Agreement is NOT evidence that any association is real, and is not replication: the
two analyses share their participants (D005).

What is compared, per Yap variant with usable alleles:

* ``confirmed``  the same position and allele pair exists in Pan-UK Biobank, which
  states its reference allele. This is the allele check of D012.
* ``conflict``   Pan-UK Biobank has the position, but with different alleles.
* ``unchecked``  Pan-UK Biobank has nothing at the position (or the variant is one of
  a mirrored indel pair). Not wrong; just not checked.

For confirmed variants, with both studies aligned to Yap's effect allele:

* allele frequency should match closely (a swap of effect and other allele shows up as
  a frequency of 1 - f);
* the sign of the effect should match, in the direction the phenotype coding predicts:
  Pan-UK Biobank pattern 4 is the most-bald category (same sign as Yap's 1-4 score),
  pattern 1 is "no hair loss" (opposite sign). Patterns 2 and 3 have no clean
  direction and are not tested.
"""

from __future__ import annotations

import json

import polars as pl

from aga import config
from aga.genome import CHROMS, reverse_complement_expr
from aga.loci import GWS_NEGLOG10_P
from aga.parsers.panukb import RISK_SIGN, study_label

#: Hard thresholds. Chosen far below what correct parsing gives (see the report) and
#: far above what any orientation or build bug would give (about 0.5 or 0.0).
MIN_SIGN_AGREEMENT = 0.99
MIN_FREQ_AGREEMENT = 0.99
MAX_CONFLICT_FRACTION = 0.01
FREQ_TOLERANCE = 0.05


class ConsistencyError(RuntimeError):
    pass


def _pair(df: pl.DataFrame) -> pl.DataFrame:
    a, b = pl.col("effect_allele"), pl.col("other_allele")
    return df.with_columns(pl.min_horizontal(a, b).alias("_a"), pl.max_horizontal(a, b).alias("_b"))


def compare_chromosome(yap: pl.DataFrame, pan: pl.DataFrame) -> pl.DataFrame:
    """One row per usable Yap variant with its allele check and aligned Pan-UKB values."""
    y = _pair(yap.filter(pl.col("allele_status") == "ok")).select(
        "chrom", "pos", "effect_allele", "other_allele", "eaf", "z", "neglog10_p", "_a", "_b"
    )
    usable = pan.filter(pl.col("allele_status") == "ok")
    p = _pair(usable).select(
        "pos", "_a", "_b",
        pl.col("effect_allele").alias("pan_effect_allele"),
        pl.col("eaf").alias("pan_eaf"),
        pl.col("z").alias("pan_z"),
        pl.col("neglog10_p").alias("pan_neglog10_p"),
        "low_confidence",
    )  # fmt: skip
    out = y.join(p, on=["pos", "_a", "_b"], how="left")
    swapped = pl.col("pan_effect_allele") != pl.col("effect_allele")
    out = out.with_columns(
        pl.when(swapped).then(1 - pl.col("pan_eaf")).otherwise("pan_eaf").alias("pan_eaf"),
        pl.when(swapped).then(-pl.col("pan_z")).otherwise("pan_z").alias("pan_z"),
        swapped.alias("pan_alleles_swapped"),
    )
    # Would the alleles match on the opposite DNA strand? That would be a strand bug.
    rc = _pair(
        usable.select(
            "pos",
            reverse_complement_expr("effect_allele").alias("effect_allele"),
            reverse_complement_expr("other_allele").alias("other_allele"),
        )
    ).select("pos", "_a", "_b", pl.lit(True).alias("_opposite_strand"))
    positions = pan.select("pos", pl.lit(True).alias("_pos_in_pan")).unique()
    out = out.join(rc.unique(), on=["pos", "_a", "_b"], how="left").join(
        positions, on="pos", how="left"
    )
    matched = pl.col("pan_effect_allele").is_not_null()
    out = out.with_columns(
        pl.when(matched)
        .then(pl.lit("confirmed"))
        .when(pl.col("_pos_in_pan").is_not_null())
        .then(pl.lit("conflict"))
        .otherwise(pl.lit("unchecked"))
        .alias("allele_check"),
        (~matched & pl.col("_opposite_strand").fill_null(False)).alias("matches_opposite_strand"),
    )
    return out.drop("_a", "_b", "_opposite_strand", "_pos_in_pan", "pan_effect_allele")


def summarize(compared: pl.DataFrame, expected_sign: int | None) -> dict:
    """Agreement statistics for one Pan-UKB pattern (``compared`` may span chromosomes)."""
    n = compared.height
    by_check = dict(compared.group_by("allele_check").len().iter_rows())
    ok = compared.filter(pl.col("allele_check") == "confirmed")
    common = ok.filter(pl.col("eaf").is_between(0.01, 0.99))
    freq_ok = common.filter((pl.col("eaf") - pl.col("pan_eaf")).abs() <= FREQ_TOLERANCE).height
    freq_mirrored = common.filter(
        ((pl.col("eaf") - (1 - pl.col("pan_eaf"))).abs() <= FREQ_TOLERANCE)
        & ((pl.col("eaf") - 0.5).abs() > FREQ_TOLERANCE)
    ).height
    report = {
        "yap_variants_compared": n,
        "allele_check": {k: by_check.get(k, 0) for k in ("confirmed", "conflict", "unchecked")},
        "conflict_fraction": by_check.get("conflict", 0) / n if n else None,
        "conflicts_that_match_on_the_opposite_strand": int(
            compared["matches_opposite_strand"].sum()
        ),
        "confirmed_with_alleles_swapped_between_studies": int(ok["pan_alleles_swapped"].sum()),
        "common_variants_compared_on_frequency": common.height,
        "frequency_agreement": freq_ok / common.height if common.height else None,
        "frequency_looks_mirrored": freq_mirrored,
    }
    maf = pl.min_horizontal(pl.col("eaf"), 1 - pl.col("eaf"))
    unchecked = compared.filter(pl.col("allele_check") == "unchecked")
    report["unchecked_that_are_rare_maf_below_0.1_percent"] = unchecked.filter(maf < 0.001).height
    report["unchecked_genome_wide_significant_in_yap"] = unchecked.filter(
        pl.col("neglog10_p") > GWS_NEGLOG10_P
    ).height
    if expected_sign is not None:
        strong = ok.filter(
            (pl.col("neglog10_p") > GWS_NEGLOG10_P)
            & (pl.col("pan_neglog10_p") > GWS_NEGLOG10_P)
            & ~pl.col("low_confidence")
        )
        agree = strong.filter((pl.col("z") * pl.col("pan_z") * expected_sign) > 0).height
        rank = ok.select(pl.corr("z", "pan_z", method="spearman")).item() if ok.height > 2 else None
        report.update(
            {
                "expected_sign_relative_to_yap": expected_sign,
                "variants_significant_in_both": strong.height,
                "sign_agreement_among_those": agree / strong.height if strong.height else None,
                "rank_correlation_of_z_all_confirmed": rank,
            }
        )
    return report


def assert_consistent(report: dict, label: str) -> None:
    problems = []
    if (
        report["conflict_fraction"] is not None
        and report["conflict_fraction"] > MAX_CONFLICT_FRACTION
    ):
        problems.append(f"allele conflicts {report['conflict_fraction']:.4f}")
    freq = report["frequency_agreement"]
    if freq is not None and freq < MIN_FREQ_AGREEMENT:
        problems.append(f"frequency agreement {freq:.4f}")
    sign = report.get("sign_agreement_among_those")
    if sign is not None and sign < MIN_SIGN_AGREEMENT:
        problems.append(f"sign agreement {sign:.4f}")
    if report.get("expected_sign_relative_to_yap") and not report["variants_significant_in_both"]:
        problems.append("no variants significant in both: nothing was tested")
    if problems:
        raise ConsistencyError(f"Yap vs {label}: parsing looks wrong: " + "; ".join(problems))


def run(*, log=print) -> dict:
    norm = config.NORMALIZED_DIR
    out_dir = config.DATA_DIR / "consistency"
    out_dir.mkdir(parents=True, exist_ok=True)
    report: dict = {}
    for coding in sorted(RISK_SIGN):
        label = study_label(coding)
        if not (norm / label / "_SUCCESS.json").exists():
            raise ConsistencyError(f"normalized table {label} is missing")
        parts = []
        for chrom in CHROMS:
            y_path, p_path = (
                norm / "yap2018" / f"chrom={chrom}.parquet",
                norm / label / f"chrom={chrom}.parquet",
            )
            if not (y_path.exists() and p_path.exists()):
                continue
            parts.append(compare_chromosome(pl.read_parquet(y_path), pl.read_parquet(p_path)))
        compared = pl.concat(parts)
        autosomes, x = (
            compared.filter(pl.col("chrom") != "X"),
            compared.filter(pl.col("chrom") == "X"),
        )
        report[label] = {
            "autosomes": summarize(autosomes, RISK_SIGN[coding]),
            "chrom_x": summarize(x, RISK_SIGN[coding]),
        }
        log(f"== Yap vs {label}", flush=True)
        log(json.dumps(report[label], indent=1), flush=True)
        if coding == 4:  # one allele-check table is enough: positions and alleles are shared
            compared.select(
                "chrom", "pos", "effect_allele", "other_allele", "allele_check",
                "matches_opposite_strand",
            ).write_parquet(out_dir / "yap_allele_check.parquet", compression="zstd")  # fmt: skip
        (out_dir / "report.json").write_text(json.dumps(report, indent=1) + "\n")
        assert_consistent(report[label]["autosomes"], f"{label} autosomes")
        assert_consistent(report[label]["chrom_x"], f"{label} chrX")
    return report
