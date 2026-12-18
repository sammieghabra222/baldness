"""Runs the gene-level evidence stages in dependency order.

Order matters: the candidate list reads every table before it. The pharmacology stage
writes only to the share-alike layer (``data/evidence_chembl/``); everything else
writes CC0-derived tables to ``data/evidence/`` (decisions D010).
"""

from __future__ import annotations

from aga import (
    candidates,
    gene_evidence,
    mouse_phenotypes,
    pharmacology,
    regrowth,
    tractability,
)

STAGES = (
    ("genetic evidence", gene_evidence),
    ("tractability", tractability),
    ("pharmacology (share-alike layer)", pharmacology),
    ("mouse hair phenotypes", mouse_phenotypes),
    ("regrowth evidence", regrowth),
    ("candidate list", candidates),
)


def run(*, log=print) -> None:
    for name, module in STAGES:
        log(f"== {name}", flush=True)
        module.run(log=log)
