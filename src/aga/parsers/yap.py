"""Parser for Yap et al. 2018 male pattern baldness summary statistics (GCST007020).

The file is BOLT-LMM output for 205,327 UK Biobank men on GRCh37. Facts below were
verified against the live file and README on 2026-12-17
(docs/identifier-verification.md).

Traps this parser exists to catch:

* Chromosome codes are PLINK's: 23 is X outside the pseudo-autosomal region, 25 is the
  pseudo-autosomal region. Nothing is labelled "X".
* On chromosome X, indels carry the placeholder letters Y and Z where alleles should
  be. The real alleles are only in the variant ID, and which placeholder is the effect
  allele is undocumented (decisions D013).
* P-values reach 1e-1951 and cannot be parsed as floats (D014).
* Variant IDs come in several formats, so nothing may join on them.
* Men are coded 0/2 on non-PAR X. BETA and SE are kept exactly as reported; the scale is
  asserted, not corrected (D007).
"""

from __future__ import annotations

import io
import struct
import zlib
from collections.abc import Iterator
from dataclasses import dataclass, field
from typing import BinaryIO

import numpy as np
import polars as pl

from aga import config
from aga.genome import (
    in_par_expr,
    neglog10_p_from_z,
    reverse_complement_expr,
)
from aga.liftover import MAPPED, STATUS_NAMES, ChainMap
from aga.sumstats import SCHEMA

STUDY = "yap2018"
SOURCE_BUILD = "GRCh37"
N_SAMPLES = 205_327
EXPECTED_HEADER = (
    "SNP\tCHR\tBP\tGENPOS\tALLELE1\tALLELE0\tA1FREQ\tF_MISS\tBETA\tSE\tP_BOLT_LMM_INF\tP_BOLT_LMM"
)
#: Integrity facts read from the zip's own directory on 2026-12-17. The publisher gives
#: no checksum, so these are what we hold the content to.
EXPECTED_MEMBER = "mpb_bolt_lmm_aut_x.tab"
EXPECTED_CRC32 = 0xE9FF7F63
EXPECTED_UNCOMPRESSED_SIZE = 1_797_086_829

CODE_X_NONPAR, CODE_X_PAR = 23, 25
VALID_CODES = set(range(1, 23)) | {CODE_X_NONPAR, CODE_X_PAR}
PLACEHOLDERS = ("Y", "Z")

#: (chromosome code, GRCh37 position) -> expected GRCh38 position. If the file were on
#: another build, or liftover were wrong, these would not line up.
BUILD_SENTINELS = {(1, 2_023_854): 2_092_415, (23, 66_670_566): 67_450_724}

RAW_SCHEMA = {
    "SNP": pl.String,
    "CHR": pl.Int64,
    "BP": pl.Int64,
    "GENPOS": pl.Float64,
    "ALLELE1": pl.String,
    "ALLELE0": pl.String,
    "A1FREQ": pl.Float64,
    "F_MISS": pl.Float64,
    "BETA": pl.Float64,
    "SE": pl.Float64,
    "P_BOLT_LMM_INF": pl.String,  # kept as text: underflows as a float
    "P_BOLT_LMM": pl.String,
}


class YapFormatError(ValueError):
    pass


def iter_single_member_zip(
    stream: BinaryIO,
    *,
    expected_name: str | None,
    expected_crc32: int | None,
    expected_size: int | None,
    chunk_size: int = 1 << 22,
) -> Iterator[bytes]:
    """Stream-decompress a zip holding exactly one deflate member.

    Python's ``zipfile`` needs a seekable file; ours is an S3 stream. A zip member is a
    small header followed by a raw deflate stream, so we read the header ourselves and
    check the CRC-32 and length it promises once the stream ends.
    """
    header = stream.read(30)
    if len(header) != 30 or header[:4] != b"PK\x03\x04":
        raise YapFormatError("not a zip local file header")
    (_, flags, method, _, _, crc, comp_size, size, name_len, extra_len) = struct.unpack(
        "<HHHHHIIIHH", header[4:]
    )
    name = stream.read(name_len).decode()
    stream.read(extra_len)
    if method != 8:
        raise YapFormatError(f"zip member is not deflate (method {method})")
    if flags & 0x08:
        raise YapFormatError("zip uses a trailing data descriptor; sizes unknown up front")
    if expected_name is not None and name != expected_name:
        raise YapFormatError(f"zip member is {name!r}, expected {expected_name!r}")
    inflater = zlib.decompressobj(-15)
    running_crc, total = 0, 0
    while not inflater.eof:
        chunk = stream.read(chunk_size)
        if not chunk:
            raise YapFormatError("zip stream ended before the deflate stream did")
        out = inflater.decompress(chunk)
        running_crc = zlib.crc32(out, running_crc)
        total += len(out)
        if out:
            yield out
    while stream.read(chunk_size):  # drain the central directory so the hash covers it
        pass
    for label, got, want in (
        ("CRC-32 vs zip header", running_crc, crc),
        ("size vs zip header", total, size),
        ("CRC-32 vs verified value", running_crc, expected_crc32),
        ("size vs verified value", total, expected_size),
    ):
        if want is not None and got != want:
            raise YapFormatError(f"zip member {label}: got {got}, expected {want}")


def iter_line_chunks(pieces: Iterator[bytes], target: int = 96 << 20) -> Iterator[bytes]:
    """Regroup a byte stream into chunks that end on a line boundary."""
    buf = bytearray()
    for piece in pieces:
        buf += piece
        if len(buf) >= target:
            cut = buf.rfind(b"\n") + 1
            if cut:
                yield bytes(buf[:cut])
                del buf[:cut]
    if buf:
        yield bytes(buf)


def read_raw_chunk(chunk: bytes) -> pl.DataFrame:
    """Parse headerless tab-separated rows into the raw schema."""
    return pl.read_csv(
        io.BytesIO(chunk),
        separator="\t",
        has_header=False,
        schema=RAW_SCHEMA,
        quote_char=None,
    )


@dataclass
class YapStats:
    """Everything counted while parsing, for assertions and the run report."""

    rows: int = 0
    rows_by_code: dict[int, int] = field(default_factory=dict)
    placeholder_rows: int = 0
    lift_status: dict[str, int] = field(default_factory=dict)
    strand_flipped: int = 0
    par_mismatch: int = 0
    sentinels_seen: dict[str, int] = field(default_factory=dict)
    a1freq_above_half: int = 0
    scale_samples: dict[str, list[np.ndarray]] = field(default_factory=dict)

    def add_counts(self, target: dict, items: dict) -> None:
        for k, v in items.items():
            target[k] = target.get(k, 0) + int(v)


def normalize_chunk(raw: pl.DataFrame, chain: ChainMap, stats: YapStats) -> pl.DataFrame:
    """Convert raw rows to the canonical schema. Unmappable rows are counted and dropped."""
    if raw.height == 0:
        return pl.DataFrame(schema=SCHEMA)
    bad_codes = set(raw["CHR"].unique().to_list()) - VALID_CODES
    if bad_codes:
        raise YapFormatError(f"unexpected chromosome codes {sorted(bad_codes)}")
    stats.rows += raw.height
    stats.add_counts(stats.rows_by_code, dict(raw.group_by("CHR").len().iter_rows()))
    stats.a1freq_above_half += int((raw["A1FREQ"] > 0.5).sum())

    a1, a0 = pl.col("ALLELE1"), pl.col("ALLELE0")
    is_placeholder = a1.is_in(PLACEHOLDERS) | a0.is_in(PLACEHOLDERS)
    is_dna = a1.str.contains(r"^[ACGT]+$") & a0.str.contains(r"^[ACGT]+$")
    df = raw.with_columns(
        is_placeholder.alias("_ph"),
        is_dna.alias("_dna"),
        pl.when(pl.col("CHR") <= 22)
        .then(pl.col("CHR").cast(pl.String))
        .otherwise(pl.lit("X"))
        .alias("chrom"),
        (pl.col("CHR") == CODE_X_PAR).alias("_par_source"),
    )
    # Placeholders must be both-or-neither, only on X, and every other row must be DNA.
    bad = df.filter(
        (pl.col("_ph") & ~(a1.is_in(PLACEHOLDERS) & a0.is_in(PLACEHOLDERS) & (a1 != a0)))
        | (pl.col("_ph") & (pl.col("CHR") <= 22))
        | (~pl.col("_ph") & ~pl.col("_dna"))
    )
    if bad.height:
        raise YapFormatError(
            f"{bad.height} rows with alleles that are neither DNA nor a Y/Z placeholder "
            f"pair on X, e.g. {bad.select('SNP', 'CHR', 'ALLELE1', 'ALLELE0').head(3).rows()}"
        )
    stats.placeholder_rows += int(df["_ph"].sum())

    # Build sentinels.
    for (code, pos37), _ in BUILD_SENTINELS.items():
        n = df.filter((pl.col("CHR") == code) & (pl.col("BP") == pos37)).height
        if n:
            stats.add_counts(stats.sentinels_seen, {f"{code}:{pos37}": n})

    # Scale test inputs (D007): q = SE * sqrt(N * (1 - F_MISS) * p * (1 - p)).
    common = df.filter(pl.col("A1FREQ").is_between(0.05, 0.95) & (pl.col("F_MISS") < 0.02))
    for label, expr in (
        ("autosome", pl.col("CHR") <= 22),
        ("x_nonpar", pl.col("CHR") == CODE_X_NONPAR),
        ("x_par", pl.col("CHR") == CODE_X_PAR),
    ):
        sub = common.filter(expr)
        if label == "autosome":
            sub = sub.gather_every(25)  # a 4% sample is ample for a median
        if sub.height:
            p = sub["A1FREQ"].to_numpy()
            q = sub["SE"].to_numpy() * np.sqrt(
                N_SAMPLES * (1 - sub["F_MISS"].to_numpy()) * p * (1 - p)
            )
            stats.scale_samples.setdefault(label, []).append(q)

    # Liftover, chromosome by chromosome.
    new_pos = np.full(df.height, -1, dtype=np.int64)
    flipped = np.zeros(df.height, dtype=bool)
    status = np.zeros(df.height, dtype=np.int8)
    chrom_arr = df["chrom"].to_numpy()
    bp = df["BP"].to_numpy()
    for chrom in np.unique(chrom_arr):
        mask = chrom_arr == chrom
        new_pos[mask], flipped[mask], status[mask] = chain.lift(str(chrom), bp[mask])
    names, counts = np.unique(status, return_counts=True)
    stats.add_counts(
        stats.lift_status, {STATUS_NAMES[int(n)]: c for n, c in zip(names, counts, strict=True)}
    )
    df = df.with_columns(
        pl.Series("pos", new_pos), pl.Series("strand_flipped", flipped), pl.Series("_st", status)
    )
    for (code, pos37), pos38 in BUILD_SENTINELS.items():
        hit = df.filter((pl.col("CHR") == code) & (pl.col("BP") == pos37))
        if hit.height and set(hit["pos"].to_list()) != {pos38}:
            raise YapFormatError(
                f"build sentinel {code}:{pos37} lifted to {hit['pos'].to_list()}, expected "
                f"{pos38}: the file is not on GRCh37 or liftover is wrong"
            )
    df = df.filter(pl.col("_st") == MAPPED)
    stats.strand_flipped += int(df["strand_flipped"].sum())

    z = df["BETA"].to_numpy() / df["SE"].to_numpy()
    flip = pl.col("strand_flipped")
    ok = ~pl.col("_ph")
    out = df.with_columns(
        pl.Series("z", z),
        pl.Series("neglog10_p", neglog10_p_from_z(z)),
        in_par_expr(config.CANONICAL_BUILD).alias("is_par"),
        pl.when(ok)
        .then(pl.when(flip).then(reverse_complement_expr("ALLELE1")).otherwise(a1))
        .alias("effect_allele"),
        pl.when(ok)
        .then(pl.when(flip).then(reverse_complement_expr("ALLELE0")).otherwise(a0))
        .alias("other_allele"),
        pl.when(ok).then(pl.lit("ok")).otherwise(pl.lit("placeholder")).alias("allele_status"),
        pl.when(pl.col("CHR") == CODE_X_NONPAR)
        .then(pl.lit("male_0_2_dosage:score_1_4"))
        .otherwise(pl.lit("score_1_4"))
        .alias("effect_scale"),
    )
    # A row coded pseudo-autosomal in the source should land in a GRCh38 PAR, and
    # vice versa. Disagreement is counted, and the GRCh38 coordinates win.
    stats.par_mismatch += int((out["is_par"] != out["_par_source"]).sum())
    return out.select(
        pl.lit(STUDY).alias("study"),
        pl.lit(config.CANONICAL_BUILD).alias("build"),
        "chrom",
        "pos",
        "is_par",
        "effect_allele",
        "other_allele",
        pl.col("A1FREQ").alias("eaf"),
        pl.col("BETA").alias("beta"),
        pl.col("SE").alias("se"),
        "z",
        "neglog10_p",
        pl.col("BP").alias("pos_source"),
        pl.lit(SOURCE_BUILD).alias("source_build"),
        "strand_flipped",
        "allele_status",
        "effect_scale",
        pl.col("SNP").alias("source_variant_id"),
    )


def scale_test(stats: YapStats) -> dict[str, float]:
    """Implied residual SD under each genotype coding (decisions D007).

    For a quantitative trait, SE = sigma / sqrt(N * var(genotype)). With allele
    frequency p, var(genotype) is 2p(1-p) for a diploid 0/1/2 count and 4p(1-p) for men
    coded 0/2. Solving for sigma under each assumption tells us which coding the file
    used: the right one gives the same sigma as the autosomes.
    """
    out: dict[str, float] = {}
    for label, parts in stats.scale_samples.items():
        q = np.concatenate(parts)
        out[f"{label}_n"] = float(q.size)
        out[f"{label}_sigma_if_2pq"] = float(np.median(q) * np.sqrt(2))
        out[f"{label}_sigma_if_4pq"] = float(np.median(q) * np.sqrt(4))
    return out


def assert_scale(result: dict[str, float], tolerance: float = 0.03) -> None:
    """Assert non-PAR X is on the male 0/2 dosage scale and PAR is diploid."""
    ref = result["autosome_sigma_if_2pq"]
    checks = [
        ("non-PAR X under 0/2 coding", result["x_nonpar_sigma_if_4pq"], True),
        ("non-PAR X under 0/1 coding", result["x_nonpar_sigma_if_2pq"], False),
    ]
    if "x_par_sigma_if_2pq" in result:
        checks.append(("PAR under diploid coding", result["x_par_sigma_if_2pq"], True))
    for label, value, should_match in checks:
        matches = abs(value - ref) <= tolerance
        if matches != should_match:
            raise YapFormatError(
                f"chrX scale test failed: {label} gives sigma {value:.4f} against autosomal "
                f"{ref:.4f}. The assumption behind decisions D007 does not hold."
            )
