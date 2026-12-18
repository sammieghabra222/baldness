"""Gene identifiers.

The one gene key in this project is the unversioned Ensembl gene ID
(``ENSG00000169083``) as it exists in the pinned gene index (Open Targets 26.12, which
is Ensembl 116). Symbols (``AR``) are for display.

Why this needs a module: sources name genes differently. Some give versioned IDs
(``ENSG00000169083.12``), some give symbols only, and annotation releases retire, merge
and rename genes. A join on symbols quietly loses renamed genes and can attach evidence
to the wrong gene when a symbol is reused.

How it can mislead: a symbol that resolves cleanly today is still a guess about what the
source's authors meant if their annotation was older. Every symbol resolution therefore
records HOW it was resolved.
"""

from __future__ import annotations

import polars as pl

from aga.genome import CHROMS

ENSG_PATTERN = r"^ENSG\d{11}$"
VERSIONED_ENSG_PATTERN = r"^ENSG\d{11}(\.\d+)?(_PAR_Y)?$"

GENE_INDEX_SCHEMA = {
    "gene_id": pl.String,
    "symbol": pl.String,
    "biotype": pl.String,
    "chrom": pl.String,
    "start": pl.Int64,
    "end": pl.Int64,
    "strand": pl.Int8,
    "tss": pl.Int64,
    "symbol_is_unique": pl.Boolean,
    "hgnc_id": pl.String,
    "hgnc_symbol": pl.String,
}


class GeneIdError(ValueError):
    pass


def strip_version_expr(col: str) -> pl.Expr:
    """``ENSG00000169083.12`` -> ``ENSG00000169083``. Null if not an Ensembl gene ID.

    GENCODE's ``_PAR_Y`` suffix marks the Y-chromosome copy of a pseudo-autosomal gene.
    Stripping it would merge the Y copy into the X gene, so those become null and the
    caller's null check reports them.
    """
    c = pl.col(col)
    ok = c.str.contains(VERSIONED_ENSG_PATTERN) & ~c.str.ends_with("_PAR_Y")
    return pl.when(ok).then(c.str.replace(r"\.\d+$", "")).otherwise(None)


def build_gene_index(targets: pl.DataFrame, hgnc: pl.DataFrame) -> tuple[pl.DataFrame, dict]:
    """Build the canonical gene table from the Open Targets target index and HGNC.

    Returns the table and a report of every identifier irregularity found.
    """
    if targets["id"].n_unique() != targets.height:
        raise GeneIdError("duplicate gene IDs in the target index")
    bad = targets.filter(~pl.col("id").str.contains(ENSG_PATTERN))
    if bad.height:
        raise GeneIdError(f"{bad.height} target IDs are not unversioned Ensembl gene IDs")
    genes = targets.select(
        pl.col("id").alias("gene_id"),
        pl.col("approvedSymbol").alias("symbol"),
        "biotype",
        pl.col("genomicLocation").struct.field("chromosome").alias("chrom"),
        pl.col("genomicLocation").struct.field("start").alias("start"),
        pl.col("genomicLocation").struct.field("end").alias("end"),
        pl.col("genomicLocation").struct.field("strand").cast(pl.Int8).alias("strand"),
        "tss",
    )
    off = genes.filter(~pl.col("chrom").is_in(list(CHROMS)))
    if off.height:
        raise GeneIdError(f"{off.height} genes on non-canonical chromosomes")
    if genes.filter((pl.col("start") > pl.col("end")) | (pl.col("start") < 1)).height:
        raise GeneIdError("gene with start > end or start < 1")
    if genes.filter(~pl.col("tss").is_between(pl.col("start"), pl.col("end"))).height:
        raise GeneIdError("gene whose TSS lies outside its own span")
    genes = genes.with_columns((~pl.col("symbol").is_duplicated()).alias("symbol_is_unique"))

    hg = hgnc.filter(pl.col("ensembl_gene_id").is_not_null() & (pl.col("ensembl_gene_id") != ""))
    if hgnc["symbol"].n_unique() != hgnc.height:
        raise GeneIdError("HGNC symbols are not unique")
    # Several HGNC records can point at one Ensembl gene. Attaching one of them at
    # random would be a silent choice, so those genes get no HGNC annotation.
    many_to_one = hg.filter(pl.col("ensembl_gene_id").is_duplicated())
    hg_unique = hg.filter(~pl.col("ensembl_gene_id").is_duplicated()).select(
        pl.col("ensembl_gene_id").alias("gene_id"),
        "hgnc_id",
        pl.col("symbol").alias("hgnc_symbol"),
    )
    genes = genes.join(hg_unique, on="gene_id", how="left").select(list(GENE_INDEX_SCHEMA))
    genes = genes.cast(GENE_INDEX_SCHEMA).sort("gene_id")

    pc = genes.filter(pl.col("biotype") == "protein_coding")
    report = {
        "genes": genes.height,
        "protein_coding": pc.height,
        "genes_sharing_a_symbol": int((~genes["symbol_is_unique"]).sum()),
        "protein_coding_genes_sharing_a_symbol": int((~pc["symbol_is_unique"]).sum()),
        "hgnc_records_sharing_an_ensembl_id": many_to_one.height,
        "hgnc_ensembl_ids_absent_from_index": hg_unique.join(
            genes, on="gene_id", how="anti"
        ).height,
        "genes_with_hgnc_record": int(genes["hgnc_id"].is_not_null().sum()),
        "symbol_differs_from_current_hgnc": genes.filter(
            pl.col("hgnc_symbol").is_not_null() & (pl.col("hgnc_symbol") != pl.col("symbol"))
        ).height,
        "protein_coding_without_hgnc_record": int(pc["hgnc_id"].is_null().sum()),
    }
    return genes, report


def assert_known_gene_ids(ids: pl.Series, genes: pl.DataFrame, *, context: str) -> None:
    """Every ID must be an unversioned Ensembl gene ID present in the gene index."""
    if ids.null_count():
        raise GeneIdError(f"{context}: {ids.null_count()} null gene IDs")
    malformed = ids.filter(~ids.str.contains(ENSG_PATTERN))
    if malformed.len():
        raise GeneIdError(
            f"{context}: {malformed.len()} IDs are not unversioned Ensembl gene IDs, "
            f"e.g. {malformed.head(3).to_list()}"
        )
    unknown = set(ids.unique().to_list()) - set(genes["gene_id"].to_list())
    if unknown:
        raise GeneIdError(
            f"{context}: {len(unknown)} gene IDs are not in the gene index, "
            f"e.g. {sorted(unknown)[:3]}"
        )


def resolve_symbols(symbols: list[str], genes: pl.DataFrame) -> pl.DataFrame:
    """Map gene symbols to gene IDs, recording how each was resolved.

    ``resolution`` is one of:

    * ``index_symbol``: the symbol is the index's own symbol for exactly one gene
    * ``hgnc_symbol``: not an index symbol, but HGNC's current symbol for exactly one gene
    * ``ambiguous``: matches more than one gene; ``gene_id`` is null
    * ``unknown``: matches nothing; ``gene_id`` is null

    Nothing is guessed: an ambiguous or unknown symbol stays unresolved for a human to
    decide, and callers must check for them.
    """
    by_symbol: dict[str, list[str]] = {}
    for gene_id, symbol in genes.select("gene_id", "symbol").iter_rows():
        by_symbol.setdefault(symbol, []).append(gene_id)
    by_hgnc: dict[str, list[str]] = {}
    for gene_id, symbol in (
        genes.filter(pl.col("hgnc_symbol").is_not_null())
        .select("gene_id", "hgnc_symbol")
        .iter_rows()
    ):
        by_hgnc.setdefault(symbol, []).append(gene_id)
    rows = []
    for symbol in symbols:
        hits = by_symbol.get(symbol, [])
        how = "index_symbol"
        if not hits:
            hits, how = by_hgnc.get(symbol, []), "hgnc_symbol"
        if len(hits) == 1:
            rows.append((symbol, hits[0], how))
        elif hits:
            rows.append((symbol, None, "ambiguous"))
        else:
            rows.append((symbol, None, "unknown"))
    return pl.DataFrame(
        rows,
        schema={"input_symbol": pl.String, "gene_id": pl.String, "resolution": pl.String},
        orient="row",
    )
