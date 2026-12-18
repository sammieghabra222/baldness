"""The regrowth-evidence axis: does changing this gene's activity change hair growth?

What this does
--------------
The genetic axis (GWAS, fine-mapping, L2G) answers "which genes sit near DNA variation
that tracks with who goes bald". It does not say whether doing something to the gene
changes hair. This module assembles the second, separate axis (decision D009) from two
inputs and writes it in one schema:

1. **Curated literature** in ``curation/regrowth/*.verified.jsonl``: one JSON object per
   line, each a single finding about one gene from one source (a trial, a drug label, a
   family with a hair disorder, a cultured-follicle experiment, a mouse experiment, a
   scalp expression study). A second agent re-opened every cited source and recorded a
   ``verification`` status per row.
2. **Systematic mouse phenotypes** in ``data/evidence/regrowth_mouse.parquet`` (built by
   ``aga.mouse_phenotypes``): one row per (human gene, mouse hair phenotype term).

Evidence is sorted into four tiers, strongest first:

* ``R1`` people: a drug changed hair in a trial, or a human genetic condition has too
  little or too much hair.
* ``R2`` human hair follicles or follicle cells kept alive in a dish.
* ``R3`` animals (mostly mice; a few macaque and human-scalp-grafted-on-mouse studies).
* ``R4`` the gene is switched on in human scalp or follicle cells. Presence only.

Outputs
-------
* ``regrowth_evidence.parquet``: every evidence item, counted or not, with the reason it
  is not counted.
* ``gene_regrowth.parquet``: one row per gene: how many counted items per tier, the best
  tier, whether any is about androgenetic alopecia itself, which directions were
  reported, whether they disagree, whether there is a negative result, and a sentence
  generated mechanically from those fields.
* ``regrowth_report.json``: counts, everything dropped or excluded, and the overlap with
  genes that have an L2G score.

What "counted" means
--------------------
* Literature row: counted only when the verifier marked it ``confirmed`` or
  ``corrected``. ``unsupported`` (the source does not back the claim), ``not_checkable``
  (the verifier could not see the text that would back it) and ``unverified`` (nobody
  checked) rows stay in the table, visibly flagged, and never contribute to a gene's
  summary.
* Literature row whose ``evidence_kind`` records **no outcome** (today only
  ``clinical_trial_aga_results_not_posted``: a trial is registered, nothing has been
  reported) is never counted, however well the registry record was verified.
  "Confirmed" there means the registration exists, not that anything was observed
  about hair. Such a row stays in the table with a ``not_counted_reason``, never adds
  to a tier count and never raises ``best_tier``; the gene table reports how many a
  gene has in ``n_no_outcome_items``.
* Mouse row: follows the mouse table's own ``counted`` flag (coat-colour and vague
  "abnormal coat" terms are not counted).

Every ``evidence_kind`` must be listed in ``EVIDENCE_KIND_RULES``, which says for each
kind whether it carries an outcome and whether it is a negative result. A kind that is
not listed stops the build, so a new kind cannot slip in without someone deciding
whether it counts.

A counted row is not a positive row. Failed trials and "no effect" experiments are
counted, because knowing a target was tried and failed is evidence too.

Negative results
----------------
Each evidence row carries an explicit ``is_negative_result``. It is true when the row's
``direction`` is ``no_effect`` or its ``evidence_kind`` is one of the kinds registered
as negative (a failed trial, a trial with mixed endpoints, a drug switch that argues
against the target, a human-tissue test that did not support the hypothesis, an
expression comparison that did not support the gene). It is derived from those two
labels only, never from the free text. The free text is used for one thing: the build
fails if a counted row's ``finding`` or ``curator_note`` opens with the word NEGATIVE
(or "effectively negative") while its labels do not say negative, so the text and the
labels cannot drift apart silently. ``has_negative_result`` at gene level is "any
counted row has ``is_negative_result``".

A negative row still counts towards its tier. A gene whose only R1 row is a failed
trial has ``best_tier = R1``: the tier says in what kind of system the gene was tested,
not that the test came out in its favour. The report lists such genes under
``genes_best_tier_only_negative_rows``.

Review corrections
------------------
A verified curation row may carry an optional ``review_correction`` string saying which
labels were changed after verification and why. It is copied into the evidence table.
The verifier's own fields (source, quote, verification status and note) are never
changed by a correction.

This is a categorical summary, NOT a score. Nothing here is a number to rank on, and
nothing here is ever added to, multiplied with or otherwise folded into genetic
evidence. The L2G overlap in the report is a count of genes appearing on both axes and
nothing more.

Assumptions
-----------
* The curated ``direction`` label is taken from the row as verified. To detect
  disagreement the six directional labels are reduced to one question, "is more activity
  of this gene good or bad for hair?":

  - good for hair: ``activation_promotes_growth``,
    ``loss_of_function_causes_hair_loss``, ``gain_of_function_causes_excess_hair``
  - bad for hair: ``inhibition_promotes_growth``,
    ``loss_of_function_causes_excess_hair``, ``gain_of_function_causes_hair_loss``

  ``has_conflicting_direction`` is true when a gene has counted rows on both sides.
* Mouse phenotype rows get ``context = "normal_hair_biology"``. That is an assignment by
  this module (a mutant mouse coat is not a model of androgenetic alopecia), not
  something read from a paper. They get ``verification = "not_applicable"`` because no
  one read the underlying papers; they come from a database.
* ``n_sources`` counts distinct literature sources (PubMed id, else DOI, else URL) plus
  one for the mouse phenotype database if the gene has any counted mouse row.
* ``is_androgen_pathway`` is copied from the rows. At gene level it is reported as "any
  counted row says so" plus the count, because curators did not use it identically (see
  the report's ``androgen_flag_inconsistent_genes``).

How this axis can mislead
-------------------------
* **Publication bias.** Experiments that find an effect get published; ones that find
  nothing mostly do not. A gene with five positive mouse papers and no negatives may
  just be a gene nobody reported failing on. Negative rows here are the exception that
  got written up.
* **Mouse and dish results often fail in people.** Mouse coat hair cycles in
  synchronised waves and does not depend on androgens; a cultured follicle lives about a
  week, cut off from blood, nerves and immune cells. Most R2 and R3 findings have never
  been tested in a human scalp, and many that were did not hold.
* **Expression is not function.** R4 says the gene is switched on in the right cells. It
  does not say that changing it does anything. An R4-only gene has no evidence that it
  affects hair growth at all.
* **A curated list reflects where people looked.** Famous pathways (androgen, WNT,
  prostaglandins, JAK) are over-represented because they are over-studied. The number of
  rows for a gene measures research attention, not biological importance.
* **Absence of evidence is not evidence of absence.** A gene with no row here has, in
  almost every case, simply not been studied in hair. It must never be read as "does not
  affect hair".
* **Item counts are not independent experiments.** One paper testing a drug with three
  protein targets yields three rows, one per gene, from one experiment. One mouse gene
  with six phenotype terms yields six R3 rows, often from the same animals. Use
  ``n_sources`` and the literature/mouse split, not the raw counts, to judge breadth.
* **Tier is about the kind of system, not the quality of the study.** An R1 row can be a
  12-person trial or a drug-label side effect; R1 includes inherited hair disorders that
  show a gene is needed to build a hair, which is far from showing a drug on it regrows
  one. ``has_aga_context`` narrows this but is itself a curator's reading: some rows are
  labelled androgenetic alopecia because the paper frames them that way, although the
  tissue tested was normal follicles or mice given DHT.
* **Target assignment.** For many drugs the cited trial does not name the protein
  target (minoxidil, bimatoprost, spironolactone). The gene on the row is the accepted
  pharmacology, sometimes one of several targets. Each ``curator_note`` says so.
  For minoxidil the two layers of this project disagree: the curation follows the hair
  follicle literature and files it under ABCC9 and KCNJ8, while the Open Targets drug
  table used by the pharmacology layer files it under ABCC9 and KCNJ11. Neither is
  preferred. Every minoxidil row says so in its ``curator_note`` and the report lists
  those rows under ``rows_noting_target_disagreement``.
* **Direction labels are a small vocabulary.** ``gain_of_function_causes_hair_loss`` and
  ``loss_of_function_causes_hair_loss`` are also used for non-genetic experiments
  (adding a protein or an agonist; deleting a gene in adult skin or giving an inhibitor)
  and for outcomes short of visible hair loss (premature regression, failure to enter
  the growth phase). The row's note says which. Where no label describes what was done
  to the gene itself, the row is ``unclear``.
* **"Mixed endpoints" is a blunt flag.** ``clinical_trial_aga_mixed_endpoints`` marks a
  controlled trial in which one hair endpoint was met and another missed. It sets
  ``has_negative_result`` although the trial was not a failure, and a gene so flagged
  may still have a positive direction from the same row.
* **A "conflict" is a prompt to read the rows, not a verdict.** Opposite directions can
  be real (dose, tissue, species, development versus adult) or an artefact of forcing a
  nuanced finding into one label. Equally, no conflict flag does not mean agreement:
  ``unclear`` and ``expressed_in_follicle`` rows carry no direction.
* **Verification was mostly abstract-level.** "confirmed" means the cited abstract (or
  open full text where available) says what the row says. It does not mean the finding
  is true or reproduced.
"""

from __future__ import annotations

import json
import re
from collections import Counter
from pathlib import Path
from typing import NamedTuple

import polars as pl

from aga import config
from aga.geneids import assert_known_gene_ids, resolve_symbols

CURATION_DIR = config.REPO_ROOT / "curation" / "regrowth"
EVIDENCE_DIR = config.DATA_DIR / "evidence"
MOUSE_TABLE = EVIDENCE_DIR / "regrowth_mouse.parquet"
OUT_EVIDENCE = EVIDENCE_DIR / "regrowth_evidence.parquet"
OUT_GENES = EVIDENCE_DIR / "gene_regrowth.parquet"
OUT_REPORT = EVIDENCE_DIR / "regrowth_report.json"

TIERS = ("R1", "R2", "R3", "R4")
TIER_MEANING = {
    "R1": "human clinical or human genetic",
    "R2": "human follicle or follicle cells in culture",
    "R3": "animal",
    "R4": "expression in human scalp or follicle only",
}

#: "More activity of this gene is good for hair."
DIRECTIONS_ACTIVITY_HELPS = frozenset(
    {
        "activation_promotes_growth",
        "loss_of_function_causes_hair_loss",
        "gain_of_function_causes_excess_hair",
    }
)
#: "More activity of this gene is bad for hair."
DIRECTIONS_ACTIVITY_HARMS = frozenset(
    {
        "inhibition_promotes_growth",
        "loss_of_function_causes_excess_hair",
        "gain_of_function_causes_hair_loss",
    }
)
DIRECTION_NO_EFFECT = "no_effect"
DIRECTIONS = (
    "inhibition_promotes_growth",
    "activation_promotes_growth",
    "loss_of_function_causes_hair_loss",
    "loss_of_function_causes_excess_hair",
    "gain_of_function_causes_hair_loss",
    "gain_of_function_causes_excess_hair",
    "expressed_in_follicle",
    DIRECTION_NO_EFFECT,
    "unclear",
)
CONTEXTS = ("androgenetic_alopecia", "other_alopecia", "normal_hair_biology", "other")
CONTEXT_AGA = "androgenetic_alopecia"

VERIFIED_STATUSES = ("confirmed", "corrected", "unsupported", "not_checkable")
UNVERIFIED = "unverified"
#: Mouse phenotype rows come from a database; no one verified them against papers.
NOT_APPLICABLE = "not_applicable"
COUNTED_STATUSES = frozenset({"confirmed", "corrected"})


class KindRule(NamedTuple):
    """How one ``evidence_kind`` is treated.

    ``carries_outcome``: the source reports something that happened to hair (or, for R4,
    where the gene is switched on). False means there is nothing to count.
    ``negative``: the kind itself says the result went against the gene as a target,
    whatever the ``direction`` label is.
    """

    carries_outcome: bool
    negative: bool


_COUNTS = KindRule(carries_outcome=True, negative=False)
_NEGATIVE = KindRule(carries_outcome=True, negative=True)
_NO_OUTCOME = KindRule(carries_outcome=False, negative=False)

#: Every evidence kind the build accepts. Anything else is an error: adding a kind means
#: deciding here whether it counts and whether it is a negative result.
EVIDENCE_KIND_RULES: dict[str, KindRule] = {
    # R1 clinical
    "approved_drug_aga": _COUNTS,
    "approved_drug_eyelash_hypotrichosis": _COUNTS,
    "clinical_trial_aga": _COUNTS,
    # A controlled trial where one hair endpoint was met and another missed.
    "clinical_trial_aga_mixed_endpoints": _NEGATIVE,
    # A registered trial with nothing reported: no outcome, never counted.
    "clinical_trial_aga_results_not_posted": _NO_OUTCOME,
    "clinical_trial_failed": _NEGATIVE,
    "drug_response_biomarker": _COUNTS,
    "drug_side_effect_hair_growth": _COUNTS,
    "drug_side_effect_hair_loss": _COUNTS,
    # The hair effect went away on another drug against the same target.
    "drug_switch_argues_against_target": _NEGATIVE,
    # R1 human genetics
    "human_monogenic_absent_baldness": _COUNTS,
    "human_monogenic_excess_hair": _COUNTS,
    "human_monogenic_hair_loss": _COUNTS,
    "human_rare_variant_association_aga": _COUNTS,
    # R2 human follicles and cells in culture
    "dermal_papilla_inductivity": _COUNTS,
    "human_follicle_xenograft_perturbation": _COUNTS,
    # A human-tissue test of a hypothesis from another system that did not hold up.
    "organ_culture_hypothesis_not_supported": _NEGATIVE,
    "organ_culture_knockdown": _COUNTS,
    "organ_culture_perturbation": _COUNTS,
    "primary_cell_perturbation": _COUNTS,
    # R3 animals
    "human_xenograft_pharmacology": _COUNTS,
    "mouse_genetic": _COUNTS,
    "mouse_pharmacology": _COUNTS,
    "primate_pharmacology": _COUNTS,
    # R4 expression
    "balding_vs_nonbalding_expression": _COUNTS,
    # The balding versus non-balding comparison did not support the gene.
    "balding_vs_nonbalding_expression_not_supported": _NEGATIVE,
    "follicle_compartment_localisation": _COUNTS,
    "scalp_single_cell_expression": _COUNTS,
}
NO_OUTCOME_REASON = (
    "source records no outcome (for example a registered trial with no results reported)"
)
#: A finding or note that opens like this must sit on a row labelled negative.
NEGATIVE_OPENING = re.compile(r"^\W*(effectively\s+)?negative\b", re.IGNORECASE)
#: Marker the curator notes use where two project layers assign a drug to different genes.
TARGET_DISAGREEMENT_MARKER = "TARGET DISAGREEMENT"

ORIGIN_LITERATURE = "curated_literature"
ORIGIN_MOUSE = "open_targets_mouse_phenotype"
MOUSE_SOURCE_KEY = "db:open_targets_mouse_phenotype"

BASE_FIELDS = (
    "gene_symbol",
    "tier",
    "evidence_kind",
    "direction",
    "context",
    "is_androgen_pathway",
    "model",
    "intervention",
    "finding",
    "source",
    "supporting_quote",
    "curator_note",
)
VERIFICATION_FIELDS = ("verification", "verification_note", "verified_source_accessed")
#: Optional, verified files only: what a later review changed on the row, and why.
REVIEW_FIELD = "review_correction"
SOURCE_FIELDS = ("pmid", "doi", "url", "title", "year")
REQUIRED_TEXT_FIELDS = ("model", "intervention", "finding", "curator_note")

SNAKE_CASE = re.compile(r"^[a-z][a-z0-9]*(_[a-z0-9]+)*$")
SYMBOL_PATTERN = re.compile(r"^[A-Za-z0-9][A-Za-z0-9.\-]*$")
MAX_QUOTE_CHARS = 300
YEAR_RANGE = (1900, 2100)
VERIFIED_SUFFIX = ".verified.jsonl"

EVIDENCE_SCHEMA = {
    "evidence_id": pl.String,
    "gene_id": pl.String,
    "symbol": pl.String,
    "tier": pl.String,
    "evidence_kind": pl.String,
    "direction": pl.String,
    "context": pl.String,
    "is_androgen_pathway": pl.Boolean,
    "model": pl.String,
    "intervention": pl.String,
    "finding": pl.String,
    "source_pmid": pl.String,
    "source_doi": pl.String,
    "source_url": pl.String,
    "source_title": pl.String,
    "source_year": pl.Int32,
    "supporting_quote": pl.String,
    "curator_note": pl.String,
    "verification": pl.String,
    "verification_note": pl.String,
    "origin": pl.String,
    "counted": pl.Boolean,
    "not_counted_reason": pl.String,
    "is_negative_result": pl.Boolean,
    "review_correction": pl.String,
    "source_key": pl.String,
    "source_file": pl.String,
    "source_line": pl.Int32,
}

GENE_SCHEMA = {
    "gene_id": pl.String,
    "symbol": pl.String,
    "n_r1": pl.Int32,
    "n_r2": pl.Int32,
    "n_r3": pl.Int32,
    "n_r4": pl.Int32,
    "n_r3_literature": pl.Int32,
    "n_r3_mouse_terms": pl.Int32,
    "n_counted": pl.Int32,
    "n_not_counted": pl.Int32,
    "n_no_outcome_items": pl.Int32,
    "best_tier": pl.String,
    "best_literature_tier": pl.String,
    "has_aga_context": pl.Boolean,
    "is_androgen_pathway_any": pl.Boolean,
    "n_androgen_pathway_items": pl.Int32,
    "directions": pl.List(pl.String),
    "n_activity_helps_hair": pl.Int32,
    "n_activity_harms_hair": pl.Int32,
    "has_conflicting_direction": pl.Boolean,
    "has_negative_result": pl.Boolean,
    "n_negative_results": pl.Int32,
    "n_sources": pl.Int32,
    "n_literature_sources": pl.Int32,
    "has_unsupported_item": pl.Boolean,
    "has_not_checkable_item": pl.Boolean,
    "has_unverified_item": pl.Boolean,
    "regrowth_summary": pl.String,
}

MOUSE_REQUIRED_COLUMNS = {
    "gene_id": pl.String,
    "symbol": pl.String,
    "mouse_gene": pl.String,
    "mp_id": pl.String,
    "mp_label": pl.String,
    "category": pl.String,
    "counted": pl.Boolean,
    "is_vibrissa": pl.Boolean,
    "n_models": pl.Int64,
    "n_models_designed_null": pl.Int64,
    "example_alleles": pl.String,
    "n_pmids": pl.Int64,
    "example_pmids": pl.String,
    "direction": pl.String,
    "direction_note": pl.String,
    "source": pl.String,
    "tier": pl.String,
    "evidence_kind": pl.String,
}


class RegrowthFormatError(ValueError):
    """A curation line, or the mouse table, breaks the agreed format."""


# --------------------------------------------------------------------------- loading


def _fail(path: Path, line_no: int, message: str) -> None:
    raise RegrowthFormatError(f"{path}:{line_no}: {message}")


def _require_text(path: Path, line_no: int, name: str, value: object) -> str:
    if not isinstance(value, str) or not value.strip():
        _fail(path, line_no, f"{name} must be a non-empty string, got {value!r}")
    return value


def _optional_text(path: Path, line_no: int, name: str, value: object) -> str | None:
    if value is None:
        return None
    if not isinstance(value, str) or not value.strip():
        _fail(path, line_no, f"{name} must be null or a non-empty string, got {value!r}")
    return value


def parse_row(obj: object, *, path: Path, line_no: int, verified: bool, variants: Counter) -> dict:
    """Validate one curation object and flatten it. Raises with file and line on any breach.

    Two harmless variants are normalised and counted in ``variants`` rather than
    rejected: a PubMed id written as a JSON number instead of a string, and a year
    written as a string of four digits instead of a number. Everything else that departs
    from the format is an error.
    """
    if not isinstance(obj, dict):
        _fail(path, line_no, "line is not a JSON object")
    expected = set(BASE_FIELDS) | (set(VERIFICATION_FIELDS) if verified else set())
    missing = sorted(expected - set(obj))
    if missing:
        _fail(path, line_no, f"missing field(s) {missing}")
    extra = sorted(set(obj) - set(BASE_FIELDS) - set(VERIFICATION_FIELDS) - {REVIEW_FIELD})
    if extra:
        _fail(path, line_no, f"unexpected field(s) {extra}")

    symbol = _require_text(path, line_no, "gene_symbol", obj["gene_symbol"])
    if not SYMBOL_PATTERN.match(symbol):
        _fail(path, line_no, f"gene_symbol {symbol!r} is not a plain gene symbol")
    if obj["tier"] not in TIERS:
        _fail(path, line_no, f"tier {obj['tier']!r} not in {TIERS}")
    kind = obj["evidence_kind"]
    if not isinstance(kind, str) or not SNAKE_CASE.match(kind):
        _fail(path, line_no, f"evidence_kind {kind!r} is not a snake_case label")
    if kind not in EVIDENCE_KIND_RULES:
        _fail(
            path,
            line_no,
            f"evidence_kind {kind!r} is not in EVIDENCE_KIND_RULES; add it there and say "
            "whether it carries an outcome and whether it is a negative result",
        )
    if not EVIDENCE_KIND_RULES[kind].carries_outcome and obj["direction"] != "unclear":
        _fail(
            path,
            line_no,
            f"evidence_kind {kind!r} records no outcome, so direction must be 'unclear', "
            f"got {obj['direction']!r}",
        )
    if obj["direction"] not in DIRECTIONS:
        _fail(path, line_no, f"direction {obj['direction']!r} not in the allowed vocabulary")
    if obj["context"] not in CONTEXTS:
        _fail(path, line_no, f"context {obj['context']!r} not in {CONTEXTS}")
    if not isinstance(obj["is_androgen_pathway"], bool):
        _fail(path, line_no, "is_androgen_pathway must be true or false")
    for name in REQUIRED_TEXT_FIELDS:
        _require_text(path, line_no, name, obj[name])
    quote = _optional_text(path, line_no, "supporting_quote", obj["supporting_quote"])
    if quote is not None and len(quote) > MAX_QUOTE_CHARS:
        _fail(path, line_no, f"supporting_quote is {len(quote)} characters, max {MAX_QUOTE_CHARS}")

    source = obj["source"]
    if not isinstance(source, dict):
        _fail(path, line_no, "source must be an object")
    if set(source) != set(SOURCE_FIELDS):
        _fail(path, line_no, f"source must have exactly the fields {SOURCE_FIELDS}")
    pmid = source["pmid"]
    if isinstance(pmid, int) and not isinstance(pmid, bool):
        variants["pmid_given_as_number"] += 1
        pmid = str(pmid)
    if pmid is not None and not (isinstance(pmid, str) and pmid.isascii() and pmid.isdigit()):
        _fail(path, line_no, f"source.pmid must be digits or null, got {pmid!r}")
    doi = _optional_text(path, line_no, "source.doi", source["doi"])
    if doi is not None and not doi.startswith("10."):
        _fail(path, line_no, f"source.doi {doi!r} does not look like a DOI")
    url = _require_text(path, line_no, "source.url", source["url"])
    if not url.startswith(("https://", "http://")):
        _fail(path, line_no, f"source.url {url!r} is not an http(s) URL")
    title = _require_text(path, line_no, "source.title", source["title"])
    year = source["year"]
    if isinstance(year, str) and re.fullmatch(r"\d{4}", year):
        variants["year_given_as_string"] += 1
        year = int(year)
    if not isinstance(year, int) or isinstance(year, bool):
        _fail(path, line_no, f"source.year must be a whole number, got {year!r}")
    if not YEAR_RANGE[0] <= year <= YEAR_RANGE[1]:
        _fail(path, line_no, f"source.year {year} is outside {YEAR_RANGE}")

    if verified:
        verification = obj["verification"]
        if verification not in VERIFIED_STATUSES:
            _fail(path, line_no, f"verification {verification!r} not in {VERIFIED_STATUSES}")
        note = _require_text(path, line_no, "verification_note", obj["verification_note"])
        _require_text(path, line_no, "verified_source_accessed", obj["verified_source_accessed"])
        review = None
        if REVIEW_FIELD in obj:
            review = _require_text(path, line_no, REVIEW_FIELD, obj[REVIEW_FIELD])
    else:
        stray = sorted(set(obj) & (set(VERIFICATION_FIELDS) | {REVIEW_FIELD}))
        if stray:
            _fail(path, line_no, f"unverified file carries verification field(s) {stray}")
        verification, note, review = UNVERIFIED, None, None

    return {
        "gene_symbol": symbol,
        "tier": obj["tier"],
        "evidence_kind": kind,
        "direction": obj["direction"],
        "context": obj["context"],
        "is_androgen_pathway": obj["is_androgen_pathway"],
        "model": obj["model"],
        "intervention": obj["intervention"],
        "finding": obj["finding"],
        "source_pmid": pmid,
        "source_doi": doi,
        "source_url": url,
        "source_title": title,
        "source_year": year,
        "supporting_quote": quote,
        "curator_note": obj["curator_note"],
        "verification": verification,
        "verification_note": note,
        "review_correction": review,
        "source_file": path.name,
        "source_line": line_no,
    }


def load_jsonl(path: Path, *, verified: bool, variants: Counter | None = None) -> list[dict]:
    """Load one curation file strictly. Any bad line raises ``RegrowthFormatError``.

    Also enforced per file: no blank lines, at least one row, and (when the file name
    starts with ``r1_`` .. ``r4_``) every row's tier matches the file name.
    """
    variants = Counter() if variants is None else variants
    rows = []
    name_tier = re.match(r"^r([1-4])_", path.name)
    for line_no, line in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1):
        if not line.strip():
            _fail(path, line_no, "blank line")
        try:
            obj = json.loads(line)
        except json.JSONDecodeError as exc:
            _fail(path, line_no, f"not valid JSON ({exc.msg})")
        row = parse_row(obj, path=path, line_no=line_no, verified=verified, variants=variants)
        if name_tier and row["tier"] != f"R{name_tier.group(1)}":
            _fail(path, line_no, f"tier {row['tier']} does not match the file name")
        rows.append(row)
    if not rows:
        raise RegrowthFormatError(f"{path}: file has no rows")
    return rows


def discover_curation_files(directory: Path) -> list[dict]:
    """Pair each tier's curated file with its verified version.

    ``<tier>.verified.jsonl`` is used when it exists. A ``<tier>.jsonl`` with no verified
    partner is loaded as unverified (and nothing in it is counted). Any other file in the
    directory is an error, so a stray or misnamed file cannot be silently skipped.
    """
    if not directory.is_dir():
        raise RegrowthFormatError(f"{directory} is not a directory")
    names = sorted(p.name for p in directory.iterdir() if not p.name.startswith("."))
    stray = [n for n in names if not n.endswith(".jsonl")]
    if stray:
        raise RegrowthFormatError(f"{directory}: unexpected file(s) {stray}")
    stems = sorted(
        {n[: -len(VERIFIED_SUFFIX)] if n.endswith(VERIFIED_SUFFIX) else n[:-6] for n in names}
    )
    if not stems:
        raise RegrowthFormatError(f"{directory}: no curation files")
    out = []
    for stem in stems:
        verified_path = directory / f"{stem}{VERIFIED_SUFFIX}"
        raw_path = directory / f"{stem}.jsonl"
        out.append(
            {
                "name": stem,
                "path": verified_path if verified_path.exists() else raw_path,
                "verified": verified_path.exists(),
                "unverified_path": raw_path if raw_path.exists() else None,
            }
        )
    return out


def load_curation(directory: Path) -> tuple[list[dict], dict]:
    """Load every tier file. Returns the flat rows and a per-file report.

    Where both versions of a file exist, the verified one must have the same number of
    rows and the same gene on every line as the curated one: verification may correct a
    row but must not add, drop or reorder rows.
    """
    variants: Counter = Counter()
    rows: list[dict] = []
    files = []
    for entry in discover_curation_files(directory):
        loaded = load_jsonl(entry["path"], verified=entry["verified"], variants=variants)
        if entry["verified"] and entry["unverified_path"] is not None:
            original = load_jsonl(entry["unverified_path"], verified=False, variants=Counter())
            if len(original) != len(loaded):
                raise RegrowthFormatError(
                    f"{entry['path']}: {len(loaded)} rows but the curated file "
                    f"{entry['unverified_path'].name} has {len(original)}"
                )
            for a, b in zip(original, loaded, strict=True):
                if a["gene_symbol"] != b["gene_symbol"]:
                    raise RegrowthFormatError(
                        f"{entry['path']}:{b['source_line']}: gene {b['gene_symbol']} differs "
                        f"from the curated file ({a['gene_symbol']}); rows were reordered"
                    )
        rows.extend(loaded)
        files.append(
            {
                "name": entry["name"],
                "file": entry["path"].name,
                "verified": entry["verified"],
                "rows": len(loaded),
                "by_verification": dict(sorted(Counter(r["verification"] for r in loaded).items())),
            }
        )
    seen: dict[tuple, tuple] = {}
    for r in rows:
        key = (r["gene_symbol"], r["source_pmid"] or r["source_url"], r["finding"])
        where = (r["source_file"], r["source_line"])
        if key in seen:
            raise RegrowthFormatError(
                f"{where[0]}:{where[1]}: duplicate of {seen[key][0]}:{seen[key][1]} "
                "(same gene, source and finding)"
            )
        seen[key] = where
    report = {
        "files": files,
        "unverified_files": [f["file"] for f in files if not f["verified"]],
        "harmless_variants_normalised": dict(sorted(variants.items())),
        "rows_rejected": 0,
    }
    return rows, report


# --------------------------------------------------------------------- evidence table


def literature_source_key(pmid: str | None, doi: str | None, url: str) -> str:
    """One key per distinct publication or record: PubMed id, else DOI, else URL."""
    if pmid:
        return f"pmid:{pmid}"
    if doi:
        return f"doi:{doi.lower()}"
    return f"url:{url}"


def not_counted_reason(verification: str, evidence_kind: str) -> str | None:
    """Why a literature row is not counted, or None if it is.

    Two independent tests, both must pass: the verifier confirmed (or corrected) the row,
    and the row's kind carries an outcome. A failed verification is reported first,
    because it is the more serious problem with the row.
    """
    if verification not in COUNTED_STATUSES:
        return {
            "unsupported": "verifier found the cited source does not support the claim",
            "not_checkable": "verifier could not access text that supports the claim",
            UNVERIFIED: "row has not been independently verified",
        }[verification]
    if not EVIDENCE_KIND_RULES[evidence_kind].carries_outcome:
        return NO_OUTCOME_REASON
    return None


def build_literature_evidence(rows: list[dict], genes: pl.DataFrame) -> tuple[pl.DataFrame, dict]:
    """Attach gene IDs to curated rows. Unresolvable symbols are excluded and listed."""
    symbols = sorted({r["gene_symbol"] for r in rows})
    resolved = resolve_symbols(symbols, genes)
    how = {s: (g, res) for s, g, res in resolved.iter_rows()}
    index_symbol = dict(genes.select("gene_id", "symbol").iter_rows())

    kept, excluded = [], []
    for r in rows:
        gene_id, resolution = how[r["gene_symbol"]]
        if gene_id is None:
            excluded.append(
                {
                    "gene_symbol": r["gene_symbol"],
                    "resolution": resolution,
                    "file": r["source_file"],
                    "line": r["source_line"],
                    "tier": r["tier"],
                    "verification": r["verification"],
                }
            )
            continue
        reason = not_counted_reason(r["verification"], r["evidence_kind"])
        kept.append(
            {
                "evidence_id": f"lit:{r['source_file'].split('.')[0]}:{r['source_line']}",
                "gene_id": gene_id,
                # Display symbol comes from the gene index, so a row curated under an
                # older or alternative symbol shows under the index's name.
                "symbol": index_symbol[gene_id],
                **{k: r[k] for k in EVIDENCE_SCHEMA if k in r},
                "origin": ORIGIN_LITERATURE,
                "counted": reason is None,
                "not_counted_reason": reason,
                "is_negative_result": is_negative_result(r["direction"], r["evidence_kind"]),
                "source_key": literature_source_key(
                    r["source_pmid"], r["source_doi"], r["source_url"]
                ),
            }
        )
    table = pl.DataFrame(kept, schema=EVIDENCE_SCHEMA, orient="row")
    report = {
        "n_symbols": len(symbols),
        "symbols_by_resolution": dict(sorted(Counter(res for _, res in how.values()).items())),
        "symbols_resolved_via_hgnc": sorted(
            s for s, (_, res) in how.items() if res == "hgnc_symbol"
        ),
        "symbols_ambiguous": sorted(s for s, (_, res) in how.items() if res == "ambiguous"),
        "symbols_unknown": sorted(s for s, (_, res) in how.items() if res == "unknown"),
        "rows_excluded_unresolved_symbol": len(excluded),
        "excluded_rows": excluded,
    }
    return table, report


def validate_mouse(mouse: pl.DataFrame, genes: pl.DataFrame) -> None:
    """The mouse table is another module's output; check what this module relies on."""
    for col, dtype in MOUSE_REQUIRED_COLUMNS.items():
        if col not in mouse.columns:
            raise RegrowthFormatError(f"mouse table: missing column {col}")
        if mouse.schema[col] != dtype:
            raise RegrowthFormatError(
                f"mouse table: column {col} is {mouse.schema[col]}, expected {dtype}"
            )
    if mouse.height == 0:
        raise RegrowthFormatError("mouse table is empty")
    required = [c for c in MOUSE_REQUIRED_COLUMNS if c not in ("example_alleles", "example_pmids")]
    nulls = {c: mouse[c].null_count() for c in required if mouse[c].null_count()}
    if nulls:
        raise RegrowthFormatError(f"mouse table: nulls in required columns {nulls}")
    assert_known_gene_ids(mouse["gene_id"], genes, context="mouse table")
    if mouse.select("gene_id", "mp_id").is_duplicated().any():
        raise RegrowthFormatError("mouse table: duplicate (gene_id, mp_id)")
    bad_tier = set(mouse["tier"].unique()) - {"R3"}
    if bad_tier:
        raise RegrowthFormatError(f"mouse table: tier(s) {sorted(bad_tier)}, expected only R3")
    bad_dir = set(mouse["direction"].unique()) - set(DIRECTIONS)
    if bad_dir:
        raise RegrowthFormatError(f"mouse table: unknown direction(s) {sorted(bad_dir)}")
    bad_kind = sorted(set(mouse["evidence_kind"].unique()) - set(EVIDENCE_KIND_RULES))
    if bad_kind:
        raise RegrowthFormatError(
            f"mouse table: evidence_kind(s) {bad_kind} not in EVIDENCE_KIND_RULES"
        )
    no_outcome = [
        k for k in mouse["evidence_kind"].unique() if not EVIDENCE_KIND_RULES[k].carries_outcome
    ]
    if no_outcome:
        raise RegrowthFormatError(
            f"mouse table: evidence_kind(s) {sorted(no_outcome)} record no outcome; the mouse "
            "table's own counted flag cannot be honoured for them"
        )


def _plural(n: int, word: str) -> str:
    return f"{n} {word}" if n == 1 else f"{n} {word}s"


def build_mouse_evidence(mouse: pl.DataFrame, genes: pl.DataFrame) -> pl.DataFrame:
    """Recast mouse phenotype rows into the common evidence schema.

    The text fields are assembled from the mouse table's own columns; nothing is added
    from outside it. ``source_pmid`` is null because one row can rest on many papers; the
    example PubMed ids the source lists (unchecked) are carried in ``curator_note``.
    """
    validate_mouse(mouse, genes)
    index_symbol = dict(genes.select("gene_id", "symbol").iter_rows())
    out = []
    for r in mouse.sort("gene_id", "mp_id").iter_rows(named=True):
        whisker = " (a whisker term)" if r["is_vibrissa"] else ""
        note = [
            f"Systematic database row, not read from a paper. Direction: {r['direction_note']}.",
            f"Phenotype category: {r['category']}.",
        ]
        if r["is_vibrissa"]:
            note.append("Whisker phenotype, further from scalp hair than coat hair.")
        if r["example_pmids"]:
            note.append(
                f"{_plural(r['n_pmids'], 'PubMed id')} listed by the source, not checked here; "
                f"examples: {r['example_pmids'].replace('|', ', ')}."
            )
        else:
            note.append("No PubMed id listed by the source.")
        reason = (
            None
            if r["counted"]
            else f"mouse phenotype category '{r['category']}' is not counted as growth evidence"
        )
        out.append(
            {
                "evidence_id": f"mouse:{r['gene_id']}:{r['mp_id']}",
                "gene_id": r["gene_id"],
                "symbol": index_symbol[r["gene_id"]],
                "tier": r["tier"],
                "evidence_kind": r["evidence_kind"],
                "direction": r["direction"],
                "context": "normal_hair_biology",
                "is_androgen_pathway": False,
                "model": (
                    f"mice mutant for {r['mouse_gene'].replace('|', ', ')}: "
                    f"{_plural(r['n_models'], 'model')}, {r['n_models_designed_null']} carrying "
                    "only consortium knockout alleles"
                ),
                "intervention": (
                    f"mutant alleles, e.g. {r['example_alleles']}"
                    if r["example_alleles"]
                    else "mutant alleles (none listed by the source)"
                ),
                "finding": (
                    f"Mice with a mutation in {r['mouse_gene'].replace('|', ', ')} are annotated "
                    f"with the phenotype '{r['mp_label']}' ({r['mp_id']}){whisker} in "
                    f"{_plural(r['n_models'], 'model')}."
                ),
                "source_pmid": None,
                "source_doi": None,
                "source_url": None,
                "source_title": r["source"],
                "source_year": None,
                "supporting_quote": None,
                "curator_note": " ".join(note),
                "verification": NOT_APPLICABLE,
                "verification_note": None,
                "origin": ORIGIN_MOUSE,
                "counted": r["counted"],
                "not_counted_reason": reason,
                "is_negative_result": is_negative_result(r["direction"], r["evidence_kind"]),
                "review_correction": None,
                "source_key": MOUSE_SOURCE_KEY,
                "source_file": MOUSE_TABLE.name,
                "source_line": None,
            }
        )
    return pl.DataFrame(out, schema=EVIDENCE_SCHEMA, orient="row")


def is_negative_result(direction: str, evidence_kind: str) -> bool:
    """A result that went against the gene, read from the row's two labels only.

    True when ``direction`` is ``no_effect`` or the kind is registered as negative in
    ``EVIDENCE_KIND_RULES``. Free text is never consulted here.
    """
    return direction == DIRECTION_NO_EFFECT or EVIDENCE_KIND_RULES[evidence_kind].negative


def opens_with_negative(text: str | None) -> bool:
    """Does a finding or note open by calling the result negative?"""
    return bool(text) and NEGATIVE_OPENING.match(text) is not None


def validate_evidence(evidence: pl.DataFrame, genes: pl.DataFrame) -> None:
    assert_known_gene_ids(evidence["gene_id"], genes, context="regrowth evidence")
    if evidence["evidence_id"].is_duplicated().any():
        raise RegrowthFormatError("regrowth evidence: duplicate evidence_id")
    unknown = sorted(set(evidence["evidence_kind"].unique()) - set(EVIDENCE_KIND_RULES))
    if unknown:
        raise RegrowthFormatError(f"regrowth evidence: unregistered evidence_kind(s) {unknown}")
    no_outcome_kinds = [k for k, rule in EVIDENCE_KIND_RULES.items() if not rule.carries_outcome]
    leaked = evidence.filter(pl.col("counted") & pl.col("evidence_kind").is_in(no_outcome_kinds))
    if leaked.height:
        raise RegrowthFormatError(
            "regrowth evidence: counted row(s) whose kind records no outcome: "
            f"{leaked['evidence_id'].to_list()[:5]}"
        )
    lit = evidence.filter(pl.col("origin") == ORIGIN_LITERATURE)
    wrong = lit.filter(
        pl.col("counted")
        != (
            pl.col("verification").is_in(list(COUNTED_STATUSES))
            & ~pl.col("evidence_kind").is_in(no_outcome_kinds)
        )
    )
    if wrong.height:
        raise RegrowthFormatError(
            "regrowth evidence: counted flag disagrees with verification and evidence kind"
        )
    if evidence.filter(pl.col("counted") != pl.col("not_counted_reason").is_null()).height:
        raise RegrowthFormatError("regrowth evidence: counted rows must have no reason, others one")
    for r in evidence.iter_rows(named=True):
        if r["is_negative_result"] != is_negative_result(r["direction"], r["evidence_kind"]):
            raise RegrowthFormatError(
                f"regrowth evidence: {r['evidence_id']} is_negative_result disagrees with its "
                "direction and evidence_kind"
            )
        if (
            r["counted"]
            and not r["is_negative_result"]
            and (opens_with_negative(r["finding"]) or opens_with_negative(r["curator_note"]))
        ):
            where = (
                f"{r['source_file']}:{r['source_line']}"
                if r["source_line"] is not None
                else r["evidence_id"]
            )
            raise RegrowthFormatError(
                f"{where}: finding or curator_note opens with NEGATIVE but the row is labelled "
                f"direction={r['direction']!r}, evidence_kind={r['evidence_kind']!r}; set "
                "direction to 'no_effect' or use an evidence kind registered as negative"
            )


# ------------------------------------------------------------------------ gene table


def summary_text(g: dict) -> str:
    """One or two sentences built only from the gene row's own fields."""
    symbol = g["symbol"]
    not_counted = g["n_not_counted"]
    if g["n_counted"] == 0:
        return (
            f"{symbol} has no counted regrowth evidence: {_plural(not_counted, 'item')} on file "
            "but none counted (unsupported, not checkable, unverified, a source that records "
            "no outcome such as a registered trial without results, or a mouse phenotype "
            "category that says nothing about hair growth)."
        )
    r3 = f"{g['n_r3']} R3"
    if g["n_r3"]:
        r3 += (
            f" ({g['n_r3_literature']} curated, "
            f"{_plural(g['n_r3_mouse_terms'], 'mouse phenotype term')})"
        )
    first = (
        f"Strongest counted evidence for {symbol} is {g['best_tier']} "
        f"({TIER_MEANING[g['best_tier']]}): {g['n_r1']} R1, {g['n_r2']} R2, {r3}, {g['n_r4']} R4 "
        f"{'item' if g['n_counted'] == 1 else 'items'} from "
        f"{_plural(g['n_sources'], 'source')}; "
        + (
            "at least one is in the androgenetic alopecia context."
            if g["has_aga_context"]
            else "none is in the androgenetic alopecia context."
        )
    )
    parts = ["Directions reported: " + ", ".join(d.replace("_", " ") for d in g["directions"])]
    if g["has_conflicting_direction"]:
        parts.append(
            f"these conflict (more gene activity helps hair in {g['n_activity_helps_hair']}, "
            f"harms hair in {g['n_activity_harms_hair']})"
        )
    if g["has_negative_result"]:
        parts.append("includes a negative or failed result")
    if not_counted:
        further = f"{_plural(not_counted, 'further item')} on file not counted"
        if g["n_no_outcome_items"]:
            further += (
                f" ({g['n_no_outcome_items']} of them a source that records no outcome, such "
                "as a registered trial without results)"
            )
        parts.append(further)
    return first + " " + "; ".join(parts) + "."


def build_gene_table(evidence: pl.DataFrame) -> pl.DataFrame:
    """One row per gene that has any evidence row. Only counted rows feed the summary.

    A gene whose rows are all uncounted still gets a row (``best_tier`` null), so that
    "on file but not counted" stays visible and distinct from "nothing on file".
    """
    rows = []
    for (gene_id,), grp in evidence.sort("evidence_id").group_by(["gene_id"], maintain_order=True):
        symbols = grp["symbol"].unique().to_list()
        if len(symbols) != 1:
            raise RegrowthFormatError(f"{gene_id}: more than one display symbol {symbols}")
        c = grp.filter(pl.col("counted"))
        lit = c.filter(pl.col("origin") == ORIGIN_LITERATURE)
        per_tier = {t: c.filter(pl.col("tier") == t).height for t in TIERS}
        directions = c["direction"].to_list()
        helps = sum(d in DIRECTIONS_ACTIVITY_HELPS for d in directions)
        harms = sum(d in DIRECTIONS_ACTIVITY_HARMS for d in directions)
        lit_tiers = set(lit["tier"].to_list())
        g = {
            "gene_id": gene_id,
            "symbol": symbols[0],
            "n_r1": per_tier["R1"],
            "n_r2": per_tier["R2"],
            "n_r3": per_tier["R3"],
            "n_r4": per_tier["R4"],
            "n_r3_literature": lit.filter(pl.col("tier") == "R3").height,
            "n_r3_mouse_terms": c.filter(pl.col("origin") == ORIGIN_MOUSE).height,
            "n_counted": c.height,
            "n_not_counted": grp.height - c.height,
            "n_no_outcome_items": grp.filter(
                pl.col("not_counted_reason") == NO_OUTCOME_REASON
            ).height,
            "best_tier": next((t for t in TIERS if per_tier[t]), None),
            "best_literature_tier": next((t for t in TIERS if t in lit_tiers), None),
            "has_aga_context": bool((c["context"] == CONTEXT_AGA).any()),
            "is_androgen_pathway_any": bool(c["is_androgen_pathway"].any()),
            "n_androgen_pathway_items": int(c["is_androgen_pathway"].sum()),
            "directions": [d for d in DIRECTIONS if d in set(directions)],
            "n_activity_helps_hair": helps,
            "n_activity_harms_hair": harms,
            "has_conflicting_direction": helps > 0 and harms > 0,
            "has_negative_result": bool(c["is_negative_result"].any()),
            "n_negative_results": int(c["is_negative_result"].sum()),
            "n_sources": c["source_key"].n_unique(),
            "n_literature_sources": lit["source_key"].n_unique(),
            "has_unsupported_item": bool((grp["verification"] == "unsupported").any()),
            "has_not_checkable_item": bool((grp["verification"] == "not_checkable").any()),
            "has_unverified_item": bool((grp["verification"] == UNVERIFIED).any()),
        }
        if g["n_r3"] != g["n_r3_literature"] + g["n_r3_mouse_terms"]:
            raise RegrowthFormatError(f"{gene_id}: R3 literature + mouse does not equal R3 total")
        g["regrowth_summary"] = summary_text(g)
        rows.append(g)
    table = pl.DataFrame(rows, schema=GENE_SCHEMA, orient="row").sort("gene_id")
    if table["gene_id"].is_duplicated().any():
        raise RegrowthFormatError("gene table: duplicate gene_id")
    if int(table["n_counted"].sum()) != evidence.filter(pl.col("counted")).height:
        raise RegrowthFormatError("gene table: counted items do not add up to the evidence table")
    return table


# ---------------------------------------------------------------------------- report


def _counts(df: pl.DataFrame, col: str) -> dict:
    return {
        str(k): v for k, v in sorted(Counter(df[col].to_list()).items(), key=lambda kv: str(kv[0]))
    }


def summarise(evidence: pl.DataFrame, gene_table: pl.DataFrame, l2g: pl.DataFrame | None) -> dict:
    lit = evidence.filter(pl.col("origin") == ORIGIN_LITERATURE)
    counted = evidence.filter(pl.col("counted"))
    with_counted = gene_table.filter(pl.col("n_counted") > 0)

    def tier_counts(df: pl.DataFrame, col: str) -> dict:
        return {t: df.filter(pl.col(col) == t).height for t in TIERS}

    # Genes whose counted literature rows disagree on the androgen-pathway flag: a sign
    # that curators used the flag differently, to be reconciled by a person.
    flags = (
        lit.filter(pl.col("counted"))
        .group_by("gene_id", "symbol")
        .agg(
            pl.col("is_androgen_pathway").sum().alias("n_true"),
            pl.len().alias("n"),
        )
        .filter((pl.col("n_true") > 0) & (pl.col("n_true") < pl.col("n")))
        .sort("symbol")
    )
    kind_rows = Counter(evidence["evidence_kind"].to_list())
    kind_counted = Counter(counted["evidence_kind"].to_list())
    # What each gene's best tier would be if rows with no outcome were counted like any
    # other verified row. Reported so the effect of the no-outcome rule is visible.
    no_outcome = evidence.filter(pl.col("not_counted_reason") == NO_OUTCOME_REASON)
    lowered = []
    for (gene_id,), grp in no_outcome.group_by(["gene_id"], maintain_order=True):
        g = gene_table.row(by_predicate=pl.col("gene_id") == gene_id, named=True)
        tiers = set(grp["tier"].to_list()) | ({g["best_tier"]} - {None})
        would_be = next(t for t in TIERS if t in tiers)
        if would_be != g["best_tier"]:
            lowered.append(
                {
                    "symbol": g["symbol"],
                    "best_tier": g["best_tier"],
                    "best_tier_if_no_outcome_rows_counted": would_be,
                }
            )
    # Genes whose best tier is held up only by negative rows.
    only_negative = []
    for g in with_counted.sort("symbol").iter_rows(named=True):
        top = counted.filter(
            (pl.col("gene_id") == g["gene_id"]) & (pl.col("tier") == g["best_tier"])
        )
        if top["is_negative_result"].all():
            only_negative.append({"symbol": g["symbol"], "best_tier": g["best_tier"]})
    summary = {
        "evidence_kinds": [
            {
                "evidence_kind": kind,
                "carries_outcome": rule.carries_outcome,
                "is_negative_kind": rule.negative,
                "rows": kind_rows.get(kind, 0),
                "counted_rows": kind_counted.get(kind, 0),
            }
            for kind, rule in sorted(EVIDENCE_KIND_RULES.items())
        ],
        "n_rows_no_outcome": no_outcome.height,
        "genes_with_no_outcome_item": gene_table.filter(pl.col("n_no_outcome_items") > 0)
        .sort("symbol")["symbol"]
        .to_list(),
        "genes_best_tier_lowered_by_no_outcome_rule": sorted(lowered, key=lambda x: x["symbol"]),
        "genes_best_tier_only_negative_rows": only_negative,
        "n_counted_rows_negative": int(counted["is_negative_result"].sum()),
        "rows_noting_target_disagreement": evidence.filter(
            pl.col("curator_note").str.contains(TARGET_DISAGREEMENT_MARKER, literal=True)
        )
        .sort("evidence_id")
        .select("evidence_id", "symbol")
        .rows(),
        "review_corrected_rows": evidence.filter(pl.col("review_correction").is_not_null())
        .sort("evidence_id")["evidence_id"]
        .to_list(),
        "n_evidence_rows": evidence.height,
        "rows_by_origin": _counts(evidence, "origin"),
        "rows_by_tier": tier_counts(evidence, "tier"),
        "counted_rows_by_tier": tier_counts(counted, "tier"),
        "literature_rows_by_tier": tier_counts(lit, "tier"),
        "literature_counted_rows_by_tier": tier_counts(lit.filter(pl.col("counted")), "tier"),
        "rows_by_verification": _counts(evidence, "verification"),
        "literature_rows_by_verification": _counts(lit, "verification"),
        "rows_counted": counted.height,
        "rows_not_counted": evidence.height - counted.height,
        "rows_not_counted_by_reason": _counts(
            evidence.filter(~pl.col("counted")), "not_counted_reason"
        ),
        "literature_counted_rows_by_direction": _counts(lit.filter(pl.col("counted")), "direction"),
        "literature_counted_rows_by_context": _counts(lit.filter(pl.col("counted")), "context"),
        "literature_rows_by_evidence_kind": _counts(lit, "evidence_kind"),
        "literature_rows_without_quote": lit["supporting_quote"].null_count(),
        "literature_distinct_sources": lit["source_key"].n_unique(),
        "n_genes": gene_table.height,
        "n_genes_with_counted_evidence": with_counted.height,
        "n_genes_only_uncounted": gene_table.height - with_counted.height,
        "genes_by_best_tier": tier_counts(with_counted, "best_tier"),
        "n_genes_with_counted_literature": with_counted.filter(
            pl.col("best_literature_tier").is_not_null()
        ).height,
        "genes_by_best_literature_tier": tier_counts(with_counted, "best_literature_tier"),
        "n_genes_only_mouse_database": with_counted.filter(
            pl.col("best_literature_tier").is_null()
        ).height,
        "n_genes_aga_context": int(with_counted["has_aga_context"].sum()),
        "n_genes_conflicting_direction": int(with_counted["has_conflicting_direction"].sum()),
        "genes_conflicting_direction": with_counted.filter(pl.col("has_conflicting_direction"))
        .sort("symbol")["symbol"]
        .to_list(),
        "n_genes_negative_result": int(with_counted["has_negative_result"].sum()),
        "genes_negative_result": with_counted.filter(pl.col("has_negative_result"))
        .sort("symbol")["symbol"]
        .to_list(),
        "n_genes_androgen_pathway_any": int(with_counted["is_androgen_pathway_any"].sum()),
        "genes_androgen_pathway_any": with_counted.filter(pl.col("is_androgen_pathway_any"))
        .sort("symbol")["symbol"]
        .to_list(),
        "androgen_flag_inconsistent_genes": [
            {"symbol": s, "rows_flagged": t, "rows": n} for _, s, t, n in flags.iter_rows()
        ],
        "genes_with_unsupported_item": gene_table.filter(pl.col("has_unsupported_item"))
        .sort("symbol")["symbol"]
        .to_list(),
        "genes_with_not_checkable_item": gene_table.filter(pl.col("has_not_checkable_item"))
        .sort("symbol")["symbol"]
        .to_list(),
    }
    if l2g is not None:
        l2g_genes = set(l2g["gene_id"].unique().to_list())
        in_l2g = with_counted.filter(pl.col("gene_id").is_in(list(l2g_genes)))
        summary["l2g_overlap"] = {
            "note": (
                "Count of genes present on both axes. A gene has an L2G score whenever it "
                "sits near any fine-mapped signal, so presence alone is weak. This is not a "
                "combined score."
            ),
            "n_genes_with_any_l2g_score": len(l2g_genes),
            "n_genes_with_counted_regrowth_evidence": with_counted.height,
            "n_in_both": in_l2g.height,
            "in_both_by_best_tier": tier_counts(in_l2g, "best_tier"),
            "n_in_both_with_counted_literature": in_l2g.filter(
                pl.col("best_literature_tier").is_not_null()
            ).height,
            "in_both_by_best_literature_tier": tier_counts(in_l2g, "best_literature_tier"),
            "in_both_with_counted_literature": in_l2g.filter(
                pl.col("best_literature_tier").is_not_null()
            )
            .sort("best_literature_tier", "symbol")
            .select("symbol", "best_literature_tier")
            .rows(),
            "n_genes_with_l2g_and_no_counted_regrowth_evidence": len(
                l2g_genes - set(with_counted["gene_id"].to_list())
            ),
        }
    return summary


def build(
    curation_dir: Path,
    mouse: pl.DataFrame,
    genes: pl.DataFrame,
    l2g: pl.DataFrame | None = None,
) -> dict:
    """Pure build: returns the evidence table, the gene table and the report."""
    rows, load_report = load_curation(curation_dir)
    literature, symbol_report = build_literature_evidence(rows, genes)
    mouse_evidence = build_mouse_evidence(mouse, genes)
    evidence = pl.concat([literature, mouse_evidence]).sort("gene_id", "tier", "evidence_id")
    if (
        evidence.height
        != len(rows) - symbol_report["rows_excluded_unresolved_symbol"] + mouse.height
    ):
        raise RegrowthFormatError("evidence row count does not reconcile with the inputs")
    validate_evidence(evidence, genes)
    gene_table = build_gene_table(evidence)
    report = {
        "curation": load_report,
        "n_literature_rows_loaded": len(rows),
        "symbol_mapping": symbol_report,
        "n_mouse_rows_loaded": mouse.height,
        "summary": summarise(evidence, gene_table, l2g),
    }
    return {"evidence": evidence, "genes": gene_table, "report": report}


def run(log=print) -> dict:
    """Rebuild the three outputs from the curation files and the mouse table."""
    genes = pl.read_parquet(config.NORMALIZED_DIR / "genes" / "genes.parquet")
    l2g = pl.read_parquet(config.NORMALIZED_DIR / "opentargets" / "l2g.parquet")
    if not MOUSE_TABLE.exists():
        raise FileNotFoundError(
            f"{MOUSE_TABLE} is missing; build it with aga.mouse_phenotypes.run()"
        )
    mouse = pl.read_parquet(MOUSE_TABLE)
    built = build(CURATION_DIR, mouse, genes, l2g)
    report = built["report"]
    EVIDENCE_DIR.mkdir(parents=True, exist_ok=True)
    built["evidence"].write_parquet(OUT_EVIDENCE, compression="zstd")
    built["genes"].write_parquet(OUT_GENES, compression="zstd")
    OUT_REPORT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")

    s, cur, sym = report["summary"], report["curation"], report["symbol_mapping"]
    for f in cur["files"]:
        log(f"{f['file']}: {f['rows']} rows {f['by_verification']}")
    if cur["unverified_files"]:
        log(
            f"WARNING: UNVERIFIED tier files, nothing in them is counted: {cur['unverified_files']}"
        )
    if cur["harmless_variants_normalised"]:
        log(f"harmless format variants normalised: {cur['harmless_variants_normalised']}")
    log(
        f"literature rows {report['n_literature_rows_loaded']}; excluded for unresolved symbol "
        f"{sym['rows_excluded_unresolved_symbol']} "
        f"(ambiguous {sym['symbols_ambiguous']}, unknown {sym['symbols_unknown']})"
    )
    log(f"mouse rows {report['n_mouse_rows_loaded']:,}")
    log(f"evidence rows {s['n_evidence_rows']:,}: by tier {s['rows_by_tier']}")
    log(f"counted {s['rows_counted']:,} by tier {s['counted_rows_by_tier']}")
    log(
        f"rows with no outcome, never counted: {s['n_rows_no_outcome']} "
        f"(genes {s['genes_with_no_outcome_item']}); best tier lowered by this rule: "
        f"{s['genes_best_tier_lowered_by_no_outcome_rule']}"
    )
    log(f"literature by verification {s['literature_rows_by_verification']}")
    log(f"genes {s['n_genes']:,}; with counted evidence {s['n_genes_with_counted_evidence']:,}")
    log(f"genes by best tier {s['genes_by_best_tier']}")
    log(f"genes by best literature tier {s['genes_by_best_literature_tier']}")
    log(
        f"genes with conflicting directions {s['n_genes_conflicting_direction']}; "
        f"with a negative result {s['n_genes_negative_result']}; "
        f"with androgenetic alopecia context {s['n_genes_aga_context']}"
    )
    o = s["l2g_overlap"]
    log(
        f"genes with counted regrowth evidence that also have an L2G score: {o['n_in_both']} "
        f"by best tier {o['in_both_by_best_tier']}; with curated literature "
        f"{o['n_in_both_with_counted_literature']}"
    )
    return report
