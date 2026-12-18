"""Stage 3: collapsing association signals into loci.

What it does: takes every association signal we have (Open Targets credible sets from
34 studies, plus clumps of genome-wide significant variants taken straight from Yap's
raw statistics) and groups the ones that are the same piece of genome into a "locus".

Why: the same UK Biobank men appear in Yap, Jiang (four files), Kichaev and others. One
real association therefore shows up as many signals. If each counted as a vote, a gene
would look better supported simply because more papers re-analysed the same people. A
locus counts once (decisions D005).

How: two signals are linked if their lead variants lie within a window of each other,
or if their credible sets share a variant. Loci are the connected groups.

Assumptions:
* Signals close together reflect the same underlying association. This is a stand-in
  for LD, which we do not have (it needs UK Biobank genotypes).

How it can mislead:
* Over-merging. Linking is transitive, so a chain of signals each within the window of
  the next becomes one locus however long the chain. Dense regions (and the AR region
  on X, where LD spans megabases) become very large loci. The run report shows locus
  spans and how counts change with the window so this is visible.
* Under-merging. One association with long-range LD can leave signals further apart
  than the window and be counted twice.
* A locus can hold several genuinely independent signals pointing at different genes.
  Signals are therefore kept, nested inside their locus; collapsing only controls how
  evidence is counted.
"""

from __future__ import annotations

import json

import numpy as np
import polars as pl

from aga import config
from aga.genome import CHROMS, chrom_rank_expr

DEFAULT_WINDOW_KB = 250
SENSITIVITY_WINDOWS_KB = (50, 100, 250, 500, 1000)
GWS_NEGLOG10_P = 7.30103  # p = 5e-8

SIGNAL_SCHEMA = {
    "signal_id": pl.String,
    "source": pl.String,  # "opentargets_credible_set" | "yap_raw_clump"
    "study_id": pl.String,
    "chrom": pl.String,
    "lead_pos": pl.Int64,  # GRCh38
    "lead_variant_id": pl.String,
    "method": pl.String,  # "SuSiE_inf" | "PICS" | "distance_clump"
    "confidence": pl.Int8,  # Open Targets tier; null for raw clumps
    "neglog10_p": pl.Float64,  # null where the source gives none
    "start": pl.Int64,  # span of the signal's variants
    "end": pl.Int64,
    "n_variants": pl.Int64,
}


class LocusError(ValueError):
    pass


class _UnionFind:
    def __init__(self, n: int) -> None:
        self.parent = list(range(n))

    def find(self, i: int) -> int:
        root = i
        while self.parent[root] != root:
            root = self.parent[root]
        while self.parent[i] != root:
            self.parent[i], i = root, self.parent[i]
        return root

    def union(self, a: int, b: int) -> None:
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.parent[max(ra, rb)] = min(ra, rb)


def validate_signals(signals: pl.DataFrame) -> None:
    if dict(signals.schema) != SIGNAL_SCHEMA:
        raise LocusError(f"signal schema mismatch: {dict(signals.schema)}")
    if signals["signal_id"].n_unique() != signals.height:
        raise LocusError("duplicate signal_id")
    for col in ("signal_id", "source", "study_id", "chrom", "lead_pos", "method", "start", "end"):
        if signals[col].null_count():
            raise LocusError(f"null values in {col}")
    if signals.filter(~pl.col("chrom").is_in(list(CHROMS))).height:
        raise LocusError("non-canonical chromosome in signals")
    bad = signals.filter(
        (pl.col("start") > pl.col("lead_pos")) | (pl.col("end") < pl.col("lead_pos"))
    )
    if bad.height:
        raise LocusError(f"{bad.height} signals whose lead lies outside their own span")


def clump_by_distance(variants: pl.DataFrame, window_kb: int) -> pl.DataFrame:
    """Greedy distance clumping of significant variants on one study.

    Take the most significant variant, absorb every variant within the window of it,
    repeat with what is left. Input columns: chrom, pos, neglog10_p. Returns one row per
    clump: chrom, lead_pos, neglog10_p, start, end, n_variants.

    This is what "clumping" means when there is no LD information. It cannot tell an
    independent second signal from the first signal's shadow.
    """
    window = window_kb * 1000
    bad = variants["neglog10_p"]
    if bad.null_count() or bad.is_nan().any() or bad.is_infinite().any():
        raise LocusError("null, NaN or infinite neglog10_p: cannot rank variants")
    rows = []
    for (chrom,), part in variants.partition_by("chrom", as_dict=True).items():
        part = part.sort(["neglog10_p", "pos"], descending=[True, False])
        pos = part["pos"].to_numpy()
        nlp = part["neglog10_p"].to_numpy()
        free = np.ones(pos.size, dtype=bool)
        for i in range(pos.size):  # in order of decreasing significance
            if not free[i]:
                continue
            members = free & (np.abs(pos - pos[i]) <= window)
            free[members] = False
            rows.append(
                (chrom, int(pos[i]), float(nlp[i]), int(pos[members].min()),
                 int(pos[members].max()), int(members.sum()))
            )  # fmt: skip
    out = pl.DataFrame(
        rows,
        schema={
            "chrom": pl.String,
            "lead_pos": pl.Int64,
            "neglog10_p": pl.Float64,
            "start": pl.Int64,
            "end": pl.Int64,
            "n_variants": pl.Int64,
        },
        orient="row",
    )
    return out.sort(chrom_rank_expr(), "lead_pos")


def collapse(
    signals: pl.DataFrame,
    window_kb: int,
    shared_variants: pl.DataFrame | None = None,
) -> tuple[pl.DataFrame, pl.DataFrame]:
    """Group signals into loci.

    ``shared_variants`` (optional) has columns ``signal_id``, ``variant_id``: the
    variants in each signal's credible set. Two signals sharing any variant are linked
    whatever the distance between their leads.

    Returns ``(signals_with_locus_id, loci)``.
    """
    validate_signals(signals)
    if window_kb < 0:
        raise LocusError("window must be non-negative")
    window = window_kb * 1000
    s = signals.sort(chrom_rank_expr(), "lead_pos", "signal_id").with_row_index("_i")
    uf = _UnionFind(s.height)
    chrom = s["chrom"].to_list()
    pos = s["lead_pos"].to_list()
    for i in range(1, s.height):  # sorted, so only neighbours need checking
        if chrom[i] == chrom[i - 1] and pos[i] - pos[i - 1] <= window:
            uf.union(i, i - 1)
    links_from_sharing = 0
    if shared_variants is not None and shared_variants.height:
        index = dict(zip(s["signal_id"].to_list(), s["_i"].to_list(), strict=True))
        unknown = set(shared_variants["signal_id"].unique().to_list()) - index.keys()
        if unknown:
            raise LocusError(f"{len(unknown)} signal ids in shared_variants are not signals")
        groups = shared_variants.group_by("variant_id").agg(pl.col("signal_id").unique())
        for members in groups.filter(pl.col("signal_id").list.len() > 1)["signal_id"].to_list():
            first = index[members[0]]
            for other in members[1:]:
                j = index[other]
                if chrom[first] != chrom[j]:
                    raise LocusError("signals on different chromosomes share a variant id")
                if uf.find(first) != uf.find(j):
                    links_from_sharing += 1
                uf.union(first, j)
    roots = [uf.find(i) for i in range(s.height)]
    s = s.with_columns(pl.Series("_root", roots, dtype=pl.Int64))
    loci = (
        s.group_by("_root")
        .agg(
            pl.col("chrom").first(),
            pl.col("lead_pos").min().alias("lead_min"),
            pl.col("lead_pos").max().alias("lead_max"),
            pl.col("start").min().alias("start"),
            pl.col("end").max().alias("end"),
            pl.len().alias("n_signals"),
            pl.col("study_id").n_unique().alias("n_studies"),
            pl.col("study_id").unique().sort().alias("studies"),
            pl.col("source").unique().sort().alias("sources"),
            pl.col("method").unique().sort().alias("methods"),
            pl.col("confidence").max().alias("best_confidence"),
            pl.col("neglog10_p").max().alias("max_neglog10_p"),
        )
        .with_columns(
            pl.format("{}:{}-{}", "chrom", "lead_min", "lead_max").alias("locus_id"),
            (pl.col("lead_max") - pl.col("lead_min")).alias("lead_span"),
        )
        .sort(chrom_rank_expr(), "lead_min")
    )
    if loci["locus_id"].n_unique() != loci.height:
        raise LocusError("locus ids are not unique")
    out = (
        s.join(loci.select("_root", "locus_id"), on="_root", how="left")
        .drop("_i", "_root")
        .sort(chrom_rank_expr(), "lead_pos", "signal_id")
    )
    loci = loci.drop("_root").select(
        "locus_id", "chrom", "lead_min", "lead_max", "lead_span", "start", "end", "n_signals",
        "n_studies", "studies", "sources", "methods", "best_confidence", "max_neglog10_p",
    )  # fmt: skip
    if out["locus_id"].null_count() or loci["n_signals"].sum() != signals.height:
        raise LocusError("locus assignment lost or duplicated signals")
    loci = loci.with_columns(pl.lit(links_from_sharing).alias("_links_from_sharing"))
    return out, loci


SHOULDER_KB = 500


def flag_shoulders(
    signals: pl.DataFrame, loci: pl.DataFrame, kb: int = SHOULDER_KB
) -> pl.DataFrame:
    """Mark loci that are probably the edge of a stronger neighbouring association.

    A locus made only of raw clumps is flagged when one of its clumps lies within
    ``kb`` of a *stronger* raw clump belonging to a different locus. Distance clumping
    manufactures such loci: a strong lead absorbs 250 kb either side, and significant
    variants just beyond become a new clump that links to nothing.

    Adds ``raw_only`` and ``shoulder_of`` (the locus_id of the strongest such
    neighbour, else null). Nothing is deleted or merged: a flagged locus stays in the
    table and can be un-flagged by better evidence (LD, conditional analysis). This is
    a distance heuristic, not a test. A real second signal 400 kb from a stronger one
    is flagged too.
    """
    raw_only = loci.select("locus_id", (pl.col("sources") == ["yap_raw_clump"]).alias("raw_only"))
    raw = signals.filter(pl.col("source") == "yap_raw_clump").select(
        "locus_id", "chrom", "lead_pos", "neglog10_p"
    )
    candidates = raw.join(raw_only.filter("raw_only"), on="locus_id", how="semi")
    pairs = candidates.join(raw, on="chrom", suffix="_nb").filter(
        (pl.col("locus_id") != pl.col("locus_id_nb"))
        & ((pl.col("lead_pos") - pl.col("lead_pos_nb")).abs() <= kb * 1000)
        & (pl.col("neglog10_p_nb") > pl.col("neglog10_p"))
    )
    best = (
        pairs.sort("neglog10_p_nb", "locus_id_nb", descending=[True, False])
        .group_by("locus_id", maintain_order=True)
        .agg(pl.col("locus_id_nb").first().alias("shoulder_of"))
    )
    return loci.join(raw_only, on="locus_id").join(best, on="locus_id", how="left")


def summarize(signals: pl.DataFrame, loci: pl.DataFrame) -> dict:
    spans = loci["lead_span"]
    per_study = (
        signals.group_by("study_id")
        .agg(pl.len().alias("signals"), pl.col("locus_id").n_unique().alias("loci"))
        .sort("signals", descending=True)
    )
    return {
        "signals": signals.height,
        "loci": loci.height,
        "loci_on_chrom_x": loci.filter(pl.col("chrom") == "X").height,
        "signals_on_chrom_x": signals.filter(pl.col("chrom") == "X").height,
        "loci_with_one_signal": loci.filter(pl.col("n_signals") == 1).height,
        "loci_seen_in_one_study_only": loci.filter(pl.col("n_studies") == 1).height,
        "median_signals_per_locus": float(loci["n_signals"].median()),
        "max_signals_in_a_locus": int(loci["n_signals"].max()),
        "loci_with_lead_span_over_1mb": int((spans > 1_000_000).sum()),
        "largest_lead_span_bp": int(spans.max()),
        "per_study": {r["study_id"]: [r["signals"], r["loci"]] for r in per_study.to_dicts()},
    }


def run(window_kb: int | None = None, *, log=print) -> None:
    """Build signals from normalized tables, collapse, and write tables plus a report."""
    from aga import signals as signal_builder  # local import: needs normalized data

    window_kb = DEFAULT_WINDOW_KB if window_kb is None else window_kb
    signals, shared = signal_builder.build_all(log=log)
    out_dir = config.LOCI_DIR
    out_dir.mkdir(parents=True, exist_ok=True)
    assigned, loci = collapse(signals, window_kb, shared)
    loci = flag_shoulders(assigned, loci)
    report = {"window_kb": window_kb, **summarize(assigned, loci)}
    flagged = loci.filter(pl.col("shoulder_of").is_not_null())
    report["raw_only_loci"] = int(loci["raw_only"].sum())
    report["raw_only_loci_flagged_as_shoulders"] = flagged.height
    report["raw_only_loci_isolated"] = report["raw_only_loci"] - flagged.height
    report["loci_not_flagged"] = loci.height - flagged.height
    report["loci_not_flagged_on_chrom_x"] = loci.filter(
        pl.col("shoulder_of").is_null() & (pl.col("chrom") == "X")
    ).height
    report["links_from_shared_variants"] = int(loci["_links_from_sharing"][0])
    report["sensitivity_to_window_kb"] = {}
    # Only the linking window varies here; raw clumps are always built at 250 kb.
    variants_of = [("distance_only", None)]
    if shared is not None:  # never print a row for a linking rule that was not applied
        variants_of.append(("distance_and_shared_variants", shared))
    report["shared_variant_linking_applied"] = shared is not None
    for w in SENSITIVITY_WINDOWS_KB:
        for label, sv in variants_of:
            _, l2 = collapse(signals, w, sv)
            report["sensitivity_to_window_kb"].setdefault(label, {})[str(w)] = l2.height
    assigned.write_parquet(out_dir / "signals.parquet", compression="zstd")
    loci.drop("_links_from_sharing").write_parquet(out_dir / "loci.parquet", compression="zstd")
    (out_dir / "report.json").write_text(json.dumps(report, indent=1) + "\n")
    log(json.dumps(report, indent=1))
