from __future__ import annotations

import polars as pl
import pytest

from aga import geneids
from aga.geneids import GeneIdError


def target(
    gene_id, symbol, chrom="1", start=100, end=200, strand=1, tss=100, biotype="protein_coding"
):
    return {
        "id": gene_id,
        "approvedSymbol": symbol,
        "biotype": biotype,
        "genomicLocation": {"chromosome": chrom, "start": start, "end": end, "strand": strand},
        "tss": tss,
    }


TARGETS = [
    target("ENSG00000169083", "AR", chrom="X", start=67543353, end=67730619, tss=67544021),
    target(
        "ENSG00000131080", "EDA2R", chrom="X", start=66594384, end=66639326, strand=-1, tss=66639078
    ),
    target("ENSG00000000001", "OLDNAME"),  # HGNC has since renamed this gene
    target("ENSG00000000002", "5S_rRNA", biotype="rRNA"),
    target("ENSG00000000003", "5S_rRNA", biotype="rRNA"),  # symbol reused by another gene
    target("ENSG00000000004", "TWOHGNC"),
]
HGNC = [
    {"hgnc_id": "HGNC:644", "symbol": "AR", "ensembl_gene_id": "ENSG00000169083"},
    {"hgnc_id": "HGNC:17756", "symbol": "EDA2R", "ensembl_gene_id": "ENSG00000131080"},
    {"hgnc_id": "HGNC:1", "symbol": "NEWNAME", "ensembl_gene_id": "ENSG00000000001"},
    {"hgnc_id": "HGNC:2", "symbol": "TWOHGNC", "ensembl_gene_id": "ENSG00000000004"},
    {"hgnc_id": "HGNC:3", "symbol": "TWOHGNC2", "ensembl_gene_id": "ENSG00000000004"},
    {"hgnc_id": "HGNC:4", "symbol": "NOENSG", "ensembl_gene_id": ""},
    {"hgnc_id": "HGNC:5", "symbol": "GONE", "ensembl_gene_id": "ENSG00000999999"},
]


@pytest.fixture
def index():
    return geneids.build_gene_index(pl.DataFrame(TARGETS), pl.DataFrame(HGNC))


def test_gene_index_schema_and_report(index):
    genes, report = index
    assert dict(genes.schema) == geneids.GENE_INDEX_SCHEMA
    assert genes["gene_id"].is_sorted()
    assert report["genes"] == 6
    assert report["genes_sharing_a_symbol"] == 2
    assert report["hgnc_records_sharing_an_ensembl_id"] == 2
    assert report["hgnc_ensembl_ids_absent_from_index"] == 1
    assert report["symbol_differs_from_current_hgnc"] == 1
    ar = genes.filter(pl.col("symbol") == "AR").row(0, named=True)
    assert (ar["gene_id"], ar["chrom"], ar["tss"], ar["hgnc_id"]) == (
        "ENSG00000169083",
        "X",
        67544021,
        "HGNC:644",
    )


def test_gene_with_two_hgnc_records_gets_neither(index):
    genes, _ = index
    row = genes.filter(pl.col("gene_id") == "ENSG00000000004").row(0, named=True)
    assert row["hgnc_id"] is None and row["hgnc_symbol"] is None


@pytest.mark.parametrize(
    ("mutate", "match"),
    [
        (lambda t: t.append(target("ENSG00000169083", "AR2")), "duplicate gene IDs"),
        (lambda t: t.append(target("ENSG00000169083.12", "V")), "unversioned"),
        (
            lambda t: t.append(target("ENSG00000000009", "P", chrom="CHR_HSCHR1_1_CTG31")),
            "non-canonical",
        ),
        (
            lambda t: t.append(target("ENSG00000000009", "R", start=300, end=200, tss=250)),
            "start > end",
        ),
        (lambda t: t.append(target("ENSG00000000009", "T", tss=999)), "TSS"),
    ],
)
def test_malformed_gene_index_fails(mutate, match):
    rows = list(TARGETS)
    mutate(rows)
    with pytest.raises(GeneIdError, match=match):
        geneids.build_gene_index(pl.DataFrame(rows), pl.DataFrame(HGNC))


def test_strip_version():
    ids = [
        "ENSG00000169083.12",
        "ENSG00000169083",
        "ENSG00000002586.20_PAR_Y",
        "AR",
        "ENST00000374690.9",
    ]
    out = pl.DataFrame({"g": ids}).select(geneids.strip_version_expr("g"))["g"].to_list()
    # The Y copy of a pseudo-autosomal gene must not be merged into the X gene.
    assert out == ["ENSG00000169083", "ENSG00000169083", None, None, None]


def test_assert_known_gene_ids(index):
    genes, _ = index
    geneids.assert_known_gene_ids(pl.Series(["ENSG00000169083"]), genes, context="t")
    for bad, match in [
        (["ENSG00000169083.12"], "unversioned"),
        (["ENSG00000123456"], "not in the gene index"),
        ([None], "null"),
        (["AR"], "unversioned"),
    ]:
        with pytest.raises(GeneIdError, match=match):
            geneids.assert_known_gene_ids(pl.Series(bad, dtype=pl.String), genes, context="t")


def test_resolve_symbols_records_how_and_never_guesses(index):
    genes, _ = index
    out = geneids.resolve_symbols(["AR", "NEWNAME", "OLDNAME", "5S_rRNA", "NOPE", "ar"], genes)
    got = {r["input_symbol"]: (r["gene_id"], r["resolution"]) for r in out.iter_rows(named=True)}
    assert got == {
        "AR": ("ENSG00000169083", "index_symbol"),
        "NEWNAME": ("ENSG00000000001", "hgnc_symbol"),
        "OLDNAME": ("ENSG00000000001", "index_symbol"),
        "5S_rRNA": (None, "ambiguous"),
        "NOPE": (None, "unknown"),
        "ar": (None, "unknown"),  # symbols are case-sensitive
    }
