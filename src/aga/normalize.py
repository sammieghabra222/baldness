"""Stage 2: normalization.

What it does: turns each raw source into Parquet tables on one set of conventions
(GRCh38, canonical chromosome names, unversioned Ensembl gene IDs, z-scores and
-log10 p-values), asserting along the way on everything that would corrupt results
without raising an error.

Why: every later stage joins tables from different sources. If build, allele
orientation or identifiers are settled here once, a join downstream is either right or
fails.

Caching: each table directory gets a ``_SUCCESS.json`` recording the sha256 of every
raw input and of the code that built it. A table is rebuilt only if one of those
changes (or with ``--force``). The same inputs and code always give the same output.
"""

from __future__ import annotations

import gzip
import hashlib
import io
import json
import shutil
import sys
from collections.abc import Callable
from pathlib import Path

import polars as pl

from aga import config, geneids, sumstats
from aga.genome import normalize_chrom
from aga.liftover import ChainMap
from aga.manifest import LockEntry, entries_for, load_lock
from aga.parsers import opentargets, panukb, yap
from aga.storage import open_raw, read_raw_bytes


class NormalizationError(RuntimeError):
    pass


def _code_fingerprint(*modules) -> str:
    h = hashlib.sha256()
    for module in modules:
        h.update(Path(module.__file__).read_bytes())
    return h.hexdigest()[:16]


def _cache_key(inputs: list[LockEntry], code: str) -> dict:
    return {"inputs": {e.key: e.sha256 for e in inputs}, "code": code}


def _is_cached(out_dir: Path, key: dict) -> bool:
    marker = out_dir / "_SUCCESS.json"
    if not marker.exists():
        return False
    return json.loads(marker.read_text()).get("cache_key") == key


def _finish(out_dir: Path, key: dict, report: dict) -> None:
    payload = {"cache_key": key, "report": report}
    (out_dir / "_SUCCESS.json").write_text(json.dumps(payload, indent=1, sort_keys=True) + "\n")


def _fresh_dir(out_dir: Path) -> Path:
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True)
    return out_dir


def load_chain(lock: dict[str, LockEntry]) -> tuple[ChainMap, LockEntry]:
    entry = entries_for("ensembl_chain_37_to_38", lock)[0]
    return ChainMap.from_bytes(read_raw_bytes(entry), "GRCh37", "GRCh38"), entry


# --------------------------------------------------------------------------------------
# Yap 2018
# --------------------------------------------------------------------------------------


def normalize_yap(lock: dict[str, LockEntry], *, force: bool = False, log=print) -> dict:
    out_dir = config.NORMALIZED_DIR / "yap2018"
    entry = entries_for("yap2018_sumstats", lock)[0]
    chain, chain_entry = load_chain(lock)
    key = _cache_key([entry, chain_entry], _code_fingerprint(yap, sumstats))
    if not force and _is_cached(out_dir, key):
        log("cached yap2018")
        return json.loads((out_dir / "_SUCCESS.json").read_text())["report"]
    _fresh_dir(out_dir)

    stats = yap.YapStats()
    reader = open_raw(entry)
    pieces = yap.iter_single_member_zip(
        io.BufferedReader(reader, buffer_size=1 << 22),
        expected_name=yap.EXPECTED_MEMBER,
        expected_crc32=yap.EXPECTED_CRC32,
        expected_size=yap.EXPECTED_UNCOMPRESSED_SIZE,
    )
    pending: dict[str, list[pl.DataFrame]] = {}
    written: set[str] = set()
    current_code: int | None = None
    first = True

    def flush(chrom: str) -> None:
        if chrom in written:
            raise NormalizationError(f"chromosome {chrom} appears in two separate runs of rows")
        df = pl.concat(pending.pop(chrom)).sort("pos", "source_variant_id")
        sumstats.validate(df, context=f"yap2018 chrom {chrom}")
        df.write_parquet(out_dir / f"chrom={chrom}.parquet", compression="zstd")
        written.add(chrom)
        log(f"  yap2018 chrom {chrom}: {df.height:,} rows", flush=True)

    for chunk in yap.iter_line_chunks(pieces):
        if first:
            header, _, chunk = chunk.partition(b"\n")
            if header.decode().rstrip("\r") != yap.EXPECTED_HEADER:
                raise NormalizationError(f"unexpected Yap header: {header[:200]!r}")
            first = False
        raw = yap.read_raw_chunk(chunk)
        codes = raw["CHR"].to_list()
        if any(b < a for a, b in zip(codes, codes[1:], strict=False)) or (
            current_code is not None and codes and codes[0] < current_code
        ):
            raise NormalizationError("Yap rows are not ordered by chromosome code")
        if codes:
            current_code = codes[-1]
        out = yap.normalize_chunk(raw, chain, stats)
        for (chrom,), part in out.partition_by("chrom", as_dict=True).items():
            pending.setdefault(chrom, []).append(part)
        # X is fed by two codes (23 then 25), so it is flushed only at the end.
        for chrom in [c for c in pending if c != "X" and c != str(current_code)]:
            flush(chrom)
    for chrom in list(pending):
        flush(chrom)
    reader.verify()

    scale = yap.scale_test(stats)
    yap.assert_scale(scale)
    sentinel_keys = [f"{c}:{p}" for c, p in yap.BUILD_SENTINELS]
    missing = [k for k in sentinel_keys if k not in stats.sentinels_seen]
    if missing:
        raise NormalizationError(f"build sentinel variants not found in the file: {missing}")

    full = pl.scan_parquet(out_dir / "chrom=*.parquet").collect()
    dups = sumstats.duplicate_keys(full)
    report = {
        "rows_in_file": stats.rows,
        "rows_written": full.height,
        "rows_by_source_code": {str(k): v for k, v in sorted(stats.rows_by_code.items())},
        "readme_row_counts": {"stated_total": 19_123_863, "stated_parts_sum": 19_129_689},
        "liftover_status": stats.lift_status,
        "strand_flipped_rows": stats.strand_flipped,
        "placeholder_allele_rows": stats.placeholder_rows,
        "par_label_disagreements": stats.par_mismatch,
        "rows_with_effect_allele_freq_above_half": stats.a1freq_above_half,
        "duplicate_variant_rows": dups.height,
        "scale_test": scale,
        "genome_wide_significant_rows": int((full["neglog10_p"] > 7.30103).sum()),
    }
    if stats.rows != sum(stats.lift_status.values()):
        raise NormalizationError("liftover accounting does not add up to the rows read")
    if full.height != stats.lift_status.get("mapped", 0):
        raise NormalizationError("rows written differ from rows mapped")
    if dups.height:
        dups.write_parquet(out_dir / "_duplicates.parquet")
        raise NormalizationError(
            f"{dups.height} rows share a variant key in Yap after normalization; "
            f"see {out_dir / '_duplicates.parquet'}"
        )
    _finish(out_dir, key, report)
    return report


# --------------------------------------------------------------------------------------
# Pan-UK Biobank field 2395
# --------------------------------------------------------------------------------------


def _iter_gzip_line_chunks(reader, target: int = 96 << 20):
    """Decompress a (multi-member) gzip stream into chunks ending on a line boundary."""
    gz = gzip.GzipFile(fileobj=io.BufferedReader(reader, buffer_size=1 << 22))

    def pieces():
        while True:
            block = gz.read(1 << 23)
            if not block:
                return
            yield block

    yield from yap.iter_line_chunks(pieces(), target=target)


def _normalize_panukb(coding: int):
    def build(lock: dict[str, LockEntry], *, force: bool = False, log=print) -> dict:
        label = panukb.study_label(coding)
        out_dir = config.NORMALIZED_DIR / label
        entry = entries_for(label, lock)[0]
        chain, chain_entry = load_chain(lock)
        key = _cache_key([entry, chain_entry], _code_fingerprint(panukb, sumstats))
        if not force and _is_cached(out_dir, key):
            log(f"cached {label}")
            return json.loads((out_dir / "_SUCCESS.json").read_text())["report"]
        _fresh_dir(out_dir)
        stats = panukb.PanUkbStats()
        reader = open_raw(entry)
        columns: list[str] | None = None
        pending: dict[str, list[pl.DataFrame]] = {}
        written: set[str] = set()
        last_chrom: str | None = None
        schema = {**sumstats.SCHEMA, **panukb.EXTRA_SCHEMA}

        def flush(chrom: str) -> None:
            if chrom in written:
                raise NormalizationError(f"{label}: chromosome {chrom} appears in two runs of rows")
            parts = pending.pop(chrom)
            df = sumstats.mark_mirror_pairs(pl.concat(parts).sort("pos", "source_variant_id"))
            stats.mirror_pair_rows += int((df["allele_status"] == "mirror_pair").sum())
            if dict(df.schema) != schema:
                raise NormalizationError(f"{label}: unexpected output schema")
            sumstats.validate(df.select(list(sumstats.SCHEMA)), context=f"{label} chrom {chrom}")
            dups = sumstats.duplicate_keys(df.select(list(sumstats.SCHEMA)))
            if dups.height:
                raise NormalizationError(
                    f"{label}: {dups.height} duplicate variant rows on {chrom}"
                )
            df.write_parquet(out_dir / f"chrom={chrom}.parquet", compression="zstd")
            written.add(chrom)
            log(f"  {label} chrom {chrom}: {df.height:,} rows", flush=True)

        for chunk in _iter_gzip_line_chunks(reader):
            if columns is None:
                header, _, chunk = chunk.partition(b"\n")
                columns = panukb.parse_header(header)
            raw = panukb.read_raw_chunk(chunk, columns)
            out = panukb.normalize_chunk(raw, coding, chain, stats)
            chroms_here = raw["chr"].unique(maintain_order=True).to_list()
            for (chrom,), part in out.partition_by("chrom", as_dict=True).items():
                pending.setdefault(chrom, []).append(part)
            if chroms_here:
                last_chrom = chroms_here[-1]
            for chrom in [c for c in pending if c != last_chrom]:
                flush(chrom)
        for chrom in list(pending):
            flush(chrom)
        reader.verify()

        if set(stats.rows_by_chrom) != panukb.VALID_CHROMS:
            raise NormalizationError(
                f"{label}: chromosome set {sorted(stats.rows_by_chrom)} is not 1-22 plus X"
            )
        full = pl.scan_parquet(out_dir / "chrom=*.parquet")
        agg = (
            full.select(
                pl.len().alias("rows"),
                (pl.col("neglog10_p") > 7.30103).sum().alias("gws"),
                ((pl.col("neglog10_p") > 7.30103) & ~pl.col("low_confidence"))
                .sum()
                .alias("gws_hc"),
                (pl.col("neglog10_p") - pl.col("neglog10_p_source")).abs().median().alias("p_gap"),
                (pl.col("chrom") == "X").sum().alias("x_rows"),
            )
            .collect()
            .row(0, named=True)
        )
        report = {
            "rows_in_file": stats.rows,
            "rows_without_eur_result": stats.rows_without_eur_result,
            "mirror_indel_pair_rows_excluded_from_joins": stats.mirror_pair_rows,
            "rows_low_confidence": stats.rows_low_confidence,
            "rows_written": agg["rows"],
            "chrom_x_rows_written": agg["x_rows"],
            "liftover_status": stats.lift_status,
            "strand_flipped_rows": stats.strand_flipped,
            "genome_wide_significant_rows": agg["gws"],
            "genome_wide_significant_not_low_confidence": agg["gws_hc"],
            "median_abs_gap_between_our_and_source_neglog10_p": agg["p_gap"],
            "risk_sign": panukb.RISK_SIGN[coding],
            "column_count": len(columns or []),
        }
        if agg["rows"] != stats.lift_status.get("mapped", 0):
            raise NormalizationError(f"{label}: rows written differ from rows mapped")
        _finish(out_dir, key, report)
        return report

    return build


# --------------------------------------------------------------------------------------
# Jiang 2021: assert the chromosome set (claimed autosomes only)
# --------------------------------------------------------------------------------------


def _check_jiang(source_id: str):
    def build(lock: dict[str, LockEntry], *, force: bool = False, log=print) -> dict:
        out_dir = config.NORMALIZED_DIR / f"check_{source_id}"
        entry = entries_for(source_id, lock)[0]
        key = _cache_key([entry], _code_fingerprint(sys.modules[__name__]))
        if not force and _is_cached(out_dir, key):
            log(f"cached check_{source_id}")
            return json.loads((out_dir / "_SUCCESS.json").read_text())["report"]
        _fresh_dir(out_dir)
        reader = open_raw(entry)
        counts: dict[str, int] = {}
        chrom_col: int | None = None
        header: list[str] = []
        for chunk in _iter_gzip_line_chunks(reader, target=64 << 20):
            if chrom_col is None:
                head, _, chunk = chunk.partition(b"\n")
                header = head.decode().rstrip("\r").split("\t")
                candidates = [i for i, c in enumerate(header) if c.lower() in ("chr", "chromosome")]
                if len(candidates) != 1:
                    raise NormalizationError(
                        f"{source_id}: no single chromosome column in {header}"
                    )
                chrom_col = candidates[0]
            df = pl.read_csv(
                io.BytesIO(chunk),
                separator="\t",
                has_header=False,
                new_columns=header,
                schema_overrides=dict.fromkeys(header, pl.String),
                quote_char=None,
            ).select(pl.col(header[chrom_col]).alias("chrom"))
            for chrom, n in df.group_by("chrom").len().iter_rows():
                counts[chrom] = counts.get(chrom, 0) + n
        reader.verify()
        labels = {normalize_chrom(c) for c in counts}
        report = {
            "header": header,
            "rows": sum(counts.values()),
            "rows_by_chromosome": dict(sorted(counts.items(), key=lambda kv: (len(kv[0]), kv[0]))),
            "has_chrom_x": "X" in labels,
            "is_autosomes_only": labels == {str(i) for i in range(1, 23)},
        }
        _finish(out_dir, key, report)
        return report

    return build


# --------------------------------------------------------------------------------------
# Gene index (Open Targets 26.12 target index = Ensembl 116, annotated with HGNC)
# --------------------------------------------------------------------------------------


def read_parquet_source(source_id: str, lock: dict[str, LockEntry], **kwargs) -> pl.DataFrame:
    """Read every Parquet part of a source from S3, verifying each checksum."""
    parts = [
        pl.read_parquet(io.BytesIO(read_raw_bytes(e)), **kwargs)
        for e in entries_for(source_id, lock)
    ]
    return pl.concat(parts)


def normalize_genes(lock: dict[str, LockEntry], *, force: bool = False, log=print) -> dict:
    out_dir = config.NORMALIZED_DIR / "genes"
    inputs = entries_for("opentargets_target", lock) + entries_for("hgnc_complete_set", lock)
    key = _cache_key(inputs, _code_fingerprint(geneids))
    if not force and _is_cached(out_dir, key):
        log("cached genes")
        return json.loads((out_dir / "_SUCCESS.json").read_text())["report"]
    _fresh_dir(out_dir)
    targets = read_parquet_source(
        "opentargets_target",
        lock,
        columns=["id", "approvedSymbol", "biotype", "genomicLocation", "tss"],
    )
    hgnc = pl.read_csv(
        io.BytesIO(read_raw_bytes(entries_for("hgnc_complete_set", lock)[0])),
        separator="\t",
        infer_schema=False,
        quote_char=None,
    ).select("hgnc_id", "symbol", "ensembl_gene_id")
    genes, report = geneids.build_gene_index(targets, hgnc)
    genes.write_parquet(out_dir / "genes.parquet", compression="zstd")
    report["build"] = config.CANONICAL_BUILD
    report["ensembl_release"] = config.ENSEMBL_RELEASE
    _finish(out_dir, key, report)
    return report


# --------------------------------------------------------------------------------------
# Open Targets 26.12: studies, credible sets, locus-to-gene scores
# --------------------------------------------------------------------------------------


def normalize_opentargets(lock: dict[str, LockEntry], *, force: bool = False, log=print) -> dict:
    out_dir = config.NORMALIZED_DIR / "opentargets"
    ids = ("opentargets_study", "opentargets_credible_set", "opentargets_l2g_prediction")
    inputs = [e for sid in ids for e in entries_for(sid, lock)]
    for sid in ids:  # the release is part of the version string; refuse anything else
        for e in entries_for(sid, lock):
            if f"Open Targets Platform {config.OPEN_TARGETS_RELEASE}" not in e.version:
                raise NormalizationError(
                    f"{e.key} is not Open Targets {config.OPEN_TARGETS_RELEASE}"
                )
    genes_path = config.NORMALIZED_DIR / "genes" / "genes.parquet"
    if not genes_path.exists():
        raise NormalizationError("build the `genes` table first")
    key = _cache_key(inputs, _code_fingerprint(opentargets, geneids, sys.modules[__name__]))
    key["genes_sha256"] = hashlib.sha256(genes_path.read_bytes()).hexdigest()
    key["ot_release"] = config.OPEN_TARGETS_RELEASE
    if not force and _is_cached(out_dir, key):
        log("cached opentargets")
        return json.loads((out_dir / "_SUCCESS.json").read_text())["report"]
    genes = pl.read_parquet(genes_path)
    _fresh_dir(out_dir)

    studies = opentargets.select_studies(read_parquet_source("opentargets_study", lock))
    study_ids = studies["study_id"].to_list()
    cs = opentargets.select_credible_sets(
        read_parquet_source("opentargets_credible_set", lock), study_ids
    )
    observed = opentargets.observed_counts(studies, cs)
    opentargets.assert_expected(observed)
    cs_ids = cs["credible_set_id"].to_list()
    l2g = pl.concat(
        [
            opentargets.select_l2g(pl.read_parquet(io.BytesIO(read_raw_bytes(e))), cs_ids)
            for e in entries_for("opentargets_l2g_prediction", lock)
        ]
    )
    l2g = opentargets.rank_l2g(l2g)
    geneids.assert_known_gene_ids(l2g["gene_id"], genes, context="Open Targets L2G")
    l2g = l2g.join(genes.select("gene_id", "symbol", "biotype"), on="gene_id", how="left")
    without = cs.join(l2g.select("credible_set_id").unique(), on="credible_set_id", how="anti")

    studies.write_parquet(out_dir / "studies.parquet", compression="zstd")
    cs.write_parquet(out_dir / "credible_sets.parquet", compression="zstd")
    l2g.write_parquet(out_dir / "l2g.parquet", compression="zstd")
    report = {
        "open_targets_release": config.OPEN_TARGETS_RELEASE,
        "counts_match_verification": True,
        **observed,
        "credible_sets_by_confidence": {
            opentargets.CONFIDENCE_MEANING[k]: v
            for k, v in sorted(dict(cs.group_by("confidence").len().iter_rows()).items())
        },
        "l2g_rows": l2g.height,
        "genes_with_any_l2g_score": l2g["gene_id"].n_unique(),
        "credible_sets_without_l2g": without.height,
        "non_protein_coding_l2g_rows": l2g.filter(pl.col("biotype") != "protein_coding").height,
        "chromosome_labels_in_bulk_file": "X (not chrx as in the API)",
    }
    _finish(out_dir, key, report)
    return report


def normalize_opentargets_variants(
    lock: dict[str, LockEntry], *, force: bool = False, log=print
) -> dict:
    """Member variants of our credible sets, from the 20-file credible_set_variant table."""
    out_dir = config.NORMALIZED_DIR / "opentargets_variants"
    cs_path = config.NORMALIZED_DIR / "opentargets" / "credible_sets.parquet"
    if not cs_path.exists():
        raise NormalizationError("build the `opentargets` table first")
    inputs = entries_for("opentargets_credible_set_variant", lock)
    key = _cache_key(inputs, _code_fingerprint(opentargets, sys.modules[__name__]))
    key["credible_sets_sha256"] = hashlib.sha256(cs_path.read_bytes()).hexdigest()
    if not force and _is_cached(out_dir, key):
        log("cached opentargets_variants")
        return json.loads((out_dir / "_SUCCESS.json").read_text())["report"]
    cs = pl.read_parquet(cs_path)
    ours = cs["credible_set_id"].to_list()
    _fresh_dir(out_dir)
    kept, rows_scanned = [], 0
    for entry in inputs:  # each file is held in memory once, filtered, and dropped
        raw = pl.read_parquet(
            io.BytesIO(read_raw_bytes(entry)), columns=list(opentargets.VARIANT_COLUMNS)
        )
        rows_scanned += raw.height
        kept.append(raw.filter(pl.col("credibleSetId").is_in(ours)))
        log(f"  {entry.filename}: {raw.height:,} rows, {kept[-1].height:,} ours", flush=True)
        del raw
    members = opentargets.select_credible_set_variants(pl.concat(kept), cs)
    per_set = members.group_by("credible_set_id").len()
    empty = cs.join(per_set, on="credible_set_id", how="anti")
    lead_in_set = cs.join(
        members.select("credible_set_id", pl.col("variant_id").alias("lead_variant_id")),
        on=["credible_set_id", "lead_variant_id"],
        how="semi",
    ).height
    if empty.height:
        raise NormalizationError(
            f"{empty.height} credible sets have no member variants: files missing or wrong release"
        )
    members.write_parquet(out_dir / "credible_set_variants.parquet", compression="zstd")
    sizes = per_set["len"]
    report = {
        "files": len(inputs),
        "rows_scanned": rows_scanned,
        "member_rows_kept": members.height,
        "credible_sets_with_members": per_set.height,
        "credible_sets_whose_lead_is_a_member": lead_in_set,
        "variants_per_set_median": float(sizes.median()),
        "variants_per_set_max": int(sizes.max()),
        "single_variant_sets": int((sizes == 1).sum()),
        "rows_with_posterior_probability": members["posterior_probability"].is_not_null().sum(),
        "rows_with_p_value": members["neglog10_p"].is_not_null().sum(),
    }
    _finish(out_dir, key, report)
    return report


TABLES: dict[str, Callable[..., dict]] = {
    "genes": normalize_genes,
    "opentargets": normalize_opentargets,
    "opentargets_variants": normalize_opentargets_variants,
    "yap2018": normalize_yap,
    **{panukb.study_label(k): _normalize_panukb(k) for k in (4, 1, 2, 3)},
    "check_jiang2021_pattern1_raw": _check_jiang("jiang2021_pattern1_raw"),
    "check_jiang2021_pattern4_raw": _check_jiang("jiang2021_pattern4_raw"),
}


def run(tables: list[str] | None = None, *, force: bool = False, log=print) -> None:
    lock = load_lock()
    names = tables or list(TABLES)
    unknown = set(names) - TABLES.keys()
    if unknown:
        raise NormalizationError(f"unknown tables {sorted(unknown)}; known: {sorted(TABLES)}")
    for name in names:
        log(f"== {name}", flush=True)
        report = TABLES[name](lock, force=force, log=log)
        log(json.dumps(report, indent=1, sort_keys=True), flush=True)
