"""Genome conventions: builds, chromosome names, alleles, strand, p-values.

Everything here exists to stop two tables that disagree about a convention from being
joined without anyone noticing.
"""

from __future__ import annotations

import numpy as np
import polars as pl
from scipy.special import log_ndtr

BUILDS = ("GRCh37", "GRCh38")

#: Canonical chromosome names, in genomic order.
CHROMS = tuple(str(i) for i in range(1, 23)) + ("X", "Y", "MT")
CHROM_RANK = {c: i for i, c in enumerate(CHROMS)}

# Pseudo-autosomal regions on X (1-based, inclusive). Men are diploid here.
PAR_X = {
    "GRCh37": ((60_001, 2_699_520), (154_931_044, 155_260_560)),
    "GRCh38": ((10_001, 2_781_479), (155_701_383, 156_030_895)),
}

_ALIASES = {"23": "X", "24": "Y", "M": "MT", "MT": "MT", "X": "X", "Y": "Y"}
_COMPLEMENT = str.maketrans("ACGT", "TGCA")


class GenomeConventionError(ValueError):
    """A value does not follow a convention we know how to interpret."""


def assert_build(build: str) -> str:
    if build not in BUILDS:
        raise GenomeConventionError(f"unknown genome build {build!r}; expected one of {BUILDS}")
    return build


def normalize_chrom(value: object) -> str:
    """Map one source chromosome label to the canonical name, or fail.

    Accepts ``7``, ``"7"``, ``"chr7"``, ``"chrx"``, ``"chrX"``, ``"23"`` (PLINK's X),
    ``"chrmt"``/``"M"``. Deliberately does NOT accept ``25`` (PLINK's pseudo-autosomal
    code): a parser that meets it must handle it explicitly, because those rows need
    ``is_par`` set.
    """
    text = str(value).strip()
    if text.lower().startswith("chr"):
        text = text[3:]
    text = text.upper()
    text = _ALIASES.get(text, text)
    if text not in CHROM_RANK:
        raise GenomeConventionError(f"unrecognised chromosome label {value!r}")
    return text


def normalize_chrom_expr(col: str) -> pl.Expr:
    """Polars version of :func:`normalize_chrom`. Unknown labels become null.

    Callers must assert there are no nulls afterwards (see ``assert_no_nulls``).
    """
    cleaned = pl.col(col).cast(pl.String).str.strip_chars().str.to_uppercase()
    cleaned = cleaned.str.replace(r"^CHR", "")
    cleaned = cleaned.replace(_ALIASES)
    return pl.when(cleaned.is_in(list(CHROMS))).then(cleaned).otherwise(None)


def chrom_rank_expr(col: str = "chrom") -> pl.Expr:
    return pl.col(col).replace_strict(CHROM_RANK, return_dtype=pl.Int8)


def in_par_expr(build: str, chrom: str = "chrom", pos: str = "pos") -> pl.Expr:
    """True where a position lies in a pseudo-autosomal region of X."""
    assert_build(build)
    (a1, a2), (b1, b2) = PAR_X[build]
    p = pl.col(pos)
    return (pl.col(chrom) == "X") & (p.is_between(a1, a2) | p.is_between(b1, b2))


def reverse_complement(allele: str) -> str:
    """The same allele read off the opposite DNA strand."""
    if not is_dna(allele):
        raise GenomeConventionError(f"not a DNA allele: {allele!r}")
    return allele.translate(_COMPLEMENT)[::-1]


def reverse_complement_expr(col: str) -> pl.Expr:
    c = pl.col(col)
    swapped = (
        c.str.replace_all("A", "t", literal=True)
        .str.replace_all("T", "a", literal=True)
        .str.replace_all("C", "g", literal=True)
        .str.replace_all("G", "c", literal=True)
        .str.to_uppercase()
    )
    return swapped.str.reverse()


def is_dna(allele: str | None) -> bool:
    return bool(allele) and set(allele) <= set("ACGT")


def is_dna_expr(col: str) -> pl.Expr:
    return pl.col(col).str.contains(r"^[ACGT]+$")


def is_palindromic(a: str, b: str) -> bool:
    """True for A/T and C/G SNPs, whose strand cannot be told from the letters."""
    return len(a) == 1 and len(b) == 1 and reverse_complement(a) == b


def neglog10_p_from_z(z: np.ndarray) -> np.ndarray:
    """Two-sided -log10(p) for a z-score, accurate far into the tail.

    A float64 p-value underflows to 0 near |z| = 38. Yap's AR-region variants have
    |z| near 95, so we stay in log space throughout.
    """
    z = np.asarray(z, dtype=np.float64)
    return -(np.log(2.0) + log_ndtr(-np.abs(z))) / np.log(10.0)


def assert_no_nulls(df: pl.DataFrame, cols: list[str], context: str) -> None:
    for col in cols:
        n = df[col].null_count()
        if n:
            raise GenomeConventionError(f"{context}: {n} null values in {col!r}")
