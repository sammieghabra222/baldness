"""Mouse hair phenotypes: regrowth-axis evidence, tier R3 (animal).

What this does
--------------
Open Targets publishes, per human gene, the abnormal phenotypes recorded in mice that
carry a mutation in the matching mouse gene (the "orthologue"). Each phenotype is a term
from the Mammalian Phenotype ontology (``MP:0000414`` = "alopecia"). This module

1. picks out every MP term in that table that is about hair, coat, hair follicles, the
   hair cycle or whiskers (vibrissae), using label rules written out below,
2. gives each term a category by a second set of explicit rules,
3. rolls the table up to one row per (human gene, MP term), and
4. reports how those genes overlap with the genes that the baldness GWAS points at.

Why
---
The genetic axis says "variation near this gene tracks with who goes bald". It says
nothing about whether changing the gene changes hair. A mouse with a broken copy of the
gene and an abnormal coat is direct, if distant, evidence that the gene does something
in hair. That is regrowth-axis tier R3 (decision D009). It is never added to or
multiplied with genetic evidence.

Where the data comes from
-------------------------
Source ``opentargets_mouse_phenotype`` (Open Targets Platform 26.12, CC0 1.0). The Open
Targets documentation names MGI (Mouse Genome Informatics, The Jackson Laboratory) as
the upstream source of this table; MGI data and the MP ontology are CC BY 4.0. Many
alleles in the table carry International Mouse Phenotyping Consortium names
(``em1(IMPC)J``, ``tm1b(EUCOMM)Hmgu``); the Open Targets documentation does not name
IMPC, so those are assumed to arrive through MGI. IMPC's own data are CC BY 4.0.

Assumptions
-----------
* The human gene in ``targetFromSourceId`` is Open Targets' orthologue mapping. It is
  taken as given. One human gene can map to several mouse genes and the reverse.
* The table has NO allele-type column. Whether a mouse allele is a knockout is inferred
  only from the allele's NAME, and only for one family of names: the large knockout
  consortia (KOMP, EUCOMM, NCOM, IMPC) build alleles that are designed to destroy the
  gene, and their names say so. Every other allele (a lab's own ``tm1Xyz``, a
  spontaneous mutant such as ``Hr<hr>``, a transgene) may be a knockout, a partial loss,
  a gain of function or a humanised gene, and the name does not say which. For those the
  ``direction`` is ``unclear``. This under-claims on purpose: many classic hair mutants
  are loss-of-function and are still labelled ``unclear`` here.
* A phenotype term is taken at face value. Nothing here reads the underlying papers.

How this can mislead
--------------------
* A knockout mouse that loses hair shows the gene is NEEDED for a normal coat. It does
  not show that a drug acting on the gene regrows human scalp hair. Often the opposite
  inference is the tempting one ("loss causes hair loss, so activating it grows hair")
  and it is not supported by this data.
* Mouse coat hair cycles in synchronised waves and is not androgen-dependent. Human
  scalp follicles cycle independently and androgenetic alopecia is androgen-driven
  miniaturisation. A mouse coat phenotype is about hair biology in general.
* Most models here are mutant from conception. Lacking a gene during development is
  different from inhibiting its protein in an adult.
* Absence of a row usually means "nobody looked", not "no hair phenotype". Coverage is
  biased toward well-studied genes and toward what a phenotyping pipeline scores.
* Sick mice groom badly. Terms such as "ruffled hair" or "disheveled coat" are often a
  sign of general ill health; they are categorised ``other`` and not counted.
* Whisker (vibrissa) terms are kept and flagged with ``is_vibrissa``. Whiskers are
  specialised sensory hairs, further again from scalp hair.
* Coat-colour terms (``pigment_only``) say nothing about growth and are not counted.
* Category rules read the term LABEL only. Generic parent terms ("abnormal hair
  growth") carry no direction and are ``other``; a gene whose only annotation is such a
  term is therefore not counted even though something is wrong with its hair.
"""

from __future__ import annotations

import json
import re
from collections import Counter

import polars as pl

from aga import config
from aga.geneids import assert_known_gene_ids

SOURCE_ID = "opentargets_mouse_phenotype"
SOURCE_LABEL = "Open Targets 26.12 mouse_phenotype (MGI/IMPC)"
TIER = "R3"
EVIDENCE_KIND = "mouse_genetic"

EVIDENCE_DIR = config.DATA_DIR / "evidence"
OUT_ROLLUP = EVIDENCE_DIR / "regrowth_mouse.parquet"
OUT_TERMS = EVIDENCE_DIR / "mouse_hair_terms.parquet"
OUT_REPORT = EVIDENCE_DIR / "mouse_report.json"

RAW_SCHEMA = {
    "targetInModel": pl.String,
    "targetInModelMgiId": pl.String,
    "targetInModelEnsemblId": pl.String,
    "targetFromSourceId": pl.String,
    "modelPhenotypeId": pl.String,
    "modelPhenotypeLabel": pl.String,
    "biologicalModels": pl.List(
        pl.Struct(
            {
                "allelicComposition": pl.String,
                "geneticBackground": pl.String,
                "id": pl.String,
                "literature": pl.List(pl.String),
            }
        )
    ),
    "modelPhenotypeClasses": pl.List(pl.Struct({"id": pl.String, "label": pl.String})),
}

CATEGORIES = (
    "hair_loss_or_absent",
    "excess_or_long_hair",
    "hair_cycle_abnormal",
    "follicle_morphology",
    "hair_shaft_or_texture",
    "pigment_only",
    "other",
)
COUNTED_CATEGORIES = frozenset(
    {
        "hair_loss_or_absent",
        "excess_or_long_hair",
        "hair_cycle_abnormal",
        "follicle_morphology",
        "hair_shaft_or_texture",
    }
)

DIRECTION_LOSS = "loss_of_function_causes_hair_loss"
DIRECTION_EXCESS = "loss_of_function_causes_excess_hair"
DIRECTION_UNCLEAR = "unclear"
DIRECTION_BY_CATEGORY = {
    "hair_loss_or_absent": DIRECTION_LOSS,
    "excess_or_long_hair": DIRECTION_EXCESS,
}

# --- Rule 1: which MP terms are about hair at all ---------------------------------------
# A term is selected when its label matches INCLUDE and does not match EXCLUDE. The
# table's "classes" are only the ~28 top-level MP branches ("integument phenotype"), so
# they are too coarse to select on; they are used as a safety check instead.
INCLUDE_PATTERN = (
    r"hair|coat|\bfur\b|alopecia|vibriss|whisker|follic|anagen|catagen|telogen"
    r"|piliary|pilosebaceous|pilomatric|trichoepithelioma|root sheath|eyelid cilia"
    r"|dermal papilla"
)
# "hair cell" is the sound-sensing cell of the inner ear; "follicle" also names
# structures in ovary, thyroid, spleen and lymph node; Hertwig's root sheath is part
# of a developing tooth. None of these are hair.
EXCLUDE_PATTERN = (
    r"cochlea|vestibul|hair cell|hair bundle|stereocili|kinocili|synaptic ribbon"
    r"|ovarian|thyroid|spleen|lymph|peyer|b cell|t follicular|follicular dendritic"
    r"|follicle stimulating|folliculo-stellate|dental follicle|hair-down|hairpin"
    r"|theca folliculi|follicle recruitment|parafollicular|hertwig"
)
# A selected term in one of these top-level classes means a rule let through something
# that is not hair. That fails loudly.
FORBIDDEN_CLASSES = frozenset(
    {
        "hearing/vestibular/ear phenotype",
        "reproductive system phenotype",
        "hematopoietic system phenotype",
    }
)
EXPECTED_CLASSES = frozenset({"integument phenotype", "pigmentation phenotype"})

# --- Rule 2: category. First matching rule wins; no match is "other" --------------------
CATEGORY_RULES: tuple[tuple[str, str, str], ...] = (
    (
        "not_a_growth_trait",
        "other",
        r"reflex|behavior|incidence|folliculitis|comedo",
    ),
    (
        "pigment",
        "pigment_only",
        r"pigment|melan|coat color|mottled coat|coat patterning|fur striping",
    ),
    (
        "cycle_or_timing",
        "hair_cycle_abnormal",
        r"hair cycle|anagen|catagen|telogen|follicle regression|hair shedding"
        r"|hair regrowth|retarded hair growth|delayed hair appearance"
        r"|delayed emergence of vibrissae",
    ),
    (
        "follicle",
        "follicle_morphology",
        r"follic|root sheath|piliary|pilosebaceous|dermal papilla",
    ),
    (
        "loss",
        "hair_loss_or_absent",
        r"alopecia|hair loss|hairless|sparse hair|sparse vibrissae|absent vibrissae"
        r"|loss of vibrissae|loss of eyelid cilia"
        r"|absent (auchene|awl|guard|zigzag|duvet) hairs?|decreased zigzag hair amount",
    ),
    (
        "excess",
        "excess_or_long_hair",
        r"long hair|increased .*(hair|vibrissae) length|excess|hypertrichosis|hirsut",
    ),
    (
        "shaft",
        "hair_shaft_or_texture",
        r"hair shaft|hair texture|hair cuticle|hair cortex|hair medulla|curvature"
        r"|curly|kinked|wavy|waved|whorled|brittle hair|coarse hair|dry hair"
        r"|short hair|short vibrissae|decreased guard hair length|splitting of",
    ),
)

VIBRISSA_PATTERN = r"vibriss|whisker"

# --- Rule 3: which allele names identify a designed knockout ----------------------------
# Consortium "tm" alleles: suffix a = knockout-first, b/d = deletion, e = targeted
# non-conditional, none = deletion (e.g. Velocigene). Suffix c is the "conditional
# ready" form, which leaves the gene working, so it is NOT accepted. Consortium "em"
# alleles are CRISPR deletions.
DESIGNED_NULL_PATTERN = re.compile(
    r"^(tm\d+[abde]?(\.\d+)?\((KOMP|EUCOMM|NCOM|IMPC)\)[A-Za-z]+|em\d+\(IMPC\)[A-Za-z]+)$"
)
ALLELE_PATTERN = re.compile(r"([^\s<>]+?)<([^<>]+)>")

ROLLUP_SCHEMA = {
    "gene_id": pl.String,
    "symbol": pl.String,
    "mouse_gene": pl.String,
    "mouse_gene_mgi_id": pl.String,
    "mp_id": pl.String,
    "mp_label": pl.String,
    "category": pl.String,
    "counted": pl.Boolean,
    "is_vibrissa": pl.Boolean,
    "n_models": pl.Int64,
    "n_alleles": pl.Int64,
    "n_models_designed_null": pl.Int64,
    "allele_classes": pl.String,
    "example_alleles": pl.String,
    "n_pmids": pl.Int64,
    "example_pmids": pl.String,
    "direction": pl.String,
    "direction_note": pl.String,
    "source": pl.String,
    "tier": pl.String,
    "evidence_kind": pl.String,
}

TERMS_SCHEMA = {
    "mp_id": pl.String,
    "mp_label": pl.String,
    "category": pl.String,
    "counted": pl.Boolean,
    "rule": pl.String,
    "is_vibrissa": pl.Boolean,
    "mp_classes": pl.String,
    "in_expected_class": pl.Boolean,
    "n_human_genes": pl.Int64,
}


class MousePhenotypeError(ValueError):
    pass


def is_hair_term(label: str) -> bool:
    """True when an MP term label is about hair, coat, follicles or whiskers."""
    low = label.lower()
    return bool(re.search(INCLUDE_PATTERN, low)) and not re.search(EXCLUDE_PATTERN, low)


def categorise(label: str) -> tuple[str, str]:
    """Return ``(category, rule_name)`` for a hair term label. First matching rule wins.

    A label no rule matches is ``("other", "no_rule")``. That is where generic or
    ambiguous terms land ("abnormal hair growth", "ruffled hair"): nothing is guessed.
    """
    low = label.lower()
    for rule, category, pattern in CATEGORY_RULES:
        if re.search(pattern, low):
            return category, rule
    return "other", "no_rule"


def classify_allele(allele: str) -> str:
    """Classify one allele symbol (the part inside ``<...>``) from its name alone."""
    if allele == "+":
        return "wild_type"
    if DESIGNED_NULL_PATTERN.match(allele):
        return "designed_null"
    if allele.startswith("Tg("):
        return "transgene_insertion"
    if allele.startswith("Gt("):
        return "gene_trap"
    if re.match(r"tm\d", allele):
        return "targeted_unknown_effect"
    if re.match(r"em\d", allele):
        return "endonuclease_unknown_effect"
    return "spontaneous_induced_or_other"


def parse_model(composition: str, mouse_gene: str) -> dict:
    """Parse an allelic composition string such as ``Hr<hr>/Hr<+>``.

    Returns the mutant allele symbols, their classes and ``designed_null``: True only
    when every mutant allele in the model is a consortium designed-null allele of
    ``mouse_gene`` itself. A model that also carries an allele named for another gene or
    a multi-gene allele (``Ltb/Tnf<tm1Dvk>``) is never ``designed_null``.
    """
    pairs = ALLELE_PATTERN.findall(composition)
    # A leading "/" belongs to the genotype separator ("A<x>/B<y>"), not to the gene.
    pairs = [(gene.lstrip("/"), allele) for gene, allele in pairs]
    # Distinct mutant alleles: a homozygote carries one allele twice and counts once.
    mutant = sorted({(gene, allele) for gene, allele in pairs if allele != "+"})
    classes = [classify_allele(allele) for _, allele in mutant]
    same_gene = all(gene == mouse_gene for gene, _ in pairs)
    if not pairs:
        # No "<allele>" at all, e.g. "Mpv17/Mpv17" or "Del(7Hmx3-Hmx2)2Tlu/...": the
        # allele shares the gene's name or is a deletion spanning genes. Kept, counted
        # by the caller, never treated as a designed null.
        tokens = sorted({t for t in composition.split("/") if t and t not in {"+", "Y"}})
        return {
            "alleles": tokens,
            "classes": ["no_allele_symbol"],
            "designed_null": False,
            "parsed": False,
        }
    return {
        "alleles": sorted({f"{gene}<{allele}>" for gene, allele in mutant}),
        "classes": classes if same_gene else ["other_or_multi_gene"] * max(len(mutant), 1),
        "designed_null": bool(mutant) and same_gene and all(c == "designed_null" for c in classes),
        "parsed": bool(pairs),
    }


def validate_raw(raw: pl.DataFrame) -> None:
    """Fail on any schema or key irregularity in the source table."""
    if dict(raw.schema) != RAW_SCHEMA:
        raise MousePhenotypeError(f"unexpected source schema: {dict(raw.schema)}")
    scalar = [c for c, t in RAW_SCHEMA.items() if t == pl.String]
    nulls = {c: n for c in scalar if (n := raw[c].null_count())}
    if nulls:
        raise MousePhenotypeError(f"nulls in key columns: {nulls}")
    key = ["targetFromSourceId", "targetInModelMgiId", "modelPhenotypeId"]
    if raw.select(key).n_unique() != raw.height:
        raise MousePhenotypeError("duplicate (human gene, mouse gene, MP term) rows")
    bad_mp = raw.filter(~pl.col("modelPhenotypeId").str.contains(r"^MP:\d{7}$")).height
    if bad_mp:
        raise MousePhenotypeError(f"{bad_mp} rows with a malformed MP term id")
    labels = raw.group_by("modelPhenotypeId").agg(pl.col("modelPhenotypeLabel").n_unique())
    if labels.filter(pl.col("modelPhenotypeLabel") > 1).height:
        raise MousePhenotypeError("an MP term id has more than one label")
    if raw.filter(pl.col("biologicalModels").list.len() == 0).height:
        raise MousePhenotypeError("rows with no biological model")


def build_terms(raw: pl.DataFrame) -> tuple[pl.DataFrame, dict]:
    """Select and categorise hair terms from the distinct MP terms in the table.

    Returns the term table and a report holding the terms that matched INCLUDE but were
    removed by EXCLUDE, so a human can audit both lists.
    """
    distinct = (
        raw.with_columns(
            pl.col("modelPhenotypeClasses")
            .list.eval(pl.element().struct.field("label"))
            .alias("classes")
        )
        .group_by("modelPhenotypeId", "modelPhenotypeLabel")
        .agg(
            pl.col("classes").explode().drop_nulls().unique().sort(),
            pl.col("targetFromSourceId").n_unique().alias("n_human_genes"),
        )
        .sort("modelPhenotypeId")
    )
    rows, excluded = [], []
    for mp_id, label, classes, n_genes in distinct.iter_rows():
        low = label.lower()
        if not re.search(INCLUDE_PATTERN, low):
            continue
        if re.search(EXCLUDE_PATTERN, low):
            excluded.append({"mp_id": mp_id, "mp_label": label})
            continue
        forbidden = FORBIDDEN_CLASSES & set(classes)
        if forbidden:
            raise MousePhenotypeError(
                f"{mp_id} '{label}' was selected as a hair term but is in {sorted(forbidden)}"
            )
        category, rule = categorise(label)
        rows.append(
            {
                "mp_id": mp_id,
                "mp_label": label,
                "category": category,
                "counted": category in COUNTED_CATEGORIES,
                "rule": rule,
                "is_vibrissa": bool(re.search(VIBRISSA_PATTERN, low)),
                "mp_classes": "|".join(classes),
                "in_expected_class": bool(EXPECTED_CLASSES & set(classes)),
                "n_human_genes": n_genes,
            }
        )
    terms = pl.DataFrame(rows, schema=TERMS_SCHEMA).sort("category", "mp_label")
    report = {
        "n_distinct_mp_terms_in_source": distinct.height,
        "n_hair_terms": terms.height,
        "n_terms_matching_include_but_excluded": len(excluded),
        "excluded_terms": excluded,
        "hair_terms_outside_integument_or_pigmentation_class": terms.filter(
            ~pl.col("in_expected_class")
        )["mp_label"].to_list(),
    }
    return terms, report


def _direction(category: str, n_designed_null: int) -> tuple[str, str]:
    if category not in DIRECTION_BY_CATEGORY:
        return DIRECTION_UNCLEAR, "phenotype category has no growth direction"
    if n_designed_null == 0:
        return (
            DIRECTION_UNCLEAR,
            "source has no allele-type field and no model is a consortium designed-null "
            "allele by name; the alleles may be loss, partial loss or gain of function",
        )
    return (
        DIRECTION_BY_CATEGORY[category],
        f"{n_designed_null} model(s) carry only consortium designed-null alleles "
        "(inferred from allele name, not from an allele-type field)",
    )


def build_rollup(
    raw: pl.DataFrame, terms: pl.DataFrame, genes: pl.DataFrame
) -> tuple[pl.DataFrame, dict]:
    """One row per (human gene, hair MP term), aggregating mouse genes and models.

    Returns the table and counts of models whose allele string had no ``<allele>`` part.
    """
    hair = raw.join(
        terms.select("mp_id", "category", "counted", "is_vibrissa"),
        left_on="modelPhenotypeId",
        right_on="mp_id",
        how="inner",
    )
    assert_known_gene_ids(hair["targetFromSourceId"], genes, context="mouse hair phenotypes")
    symbols = dict(genes.select("gene_id", "symbol").iter_rows())
    groups: dict[tuple[str, str], dict] = {}
    unparsed: set[str] = set()
    for row in hair.iter_rows(named=True):
        key = (row["targetFromSourceId"], row["modelPhenotypeId"])
        g = groups.setdefault(
            key,
            {
                "label": row["modelPhenotypeLabel"],
                "category": row["category"],
                "counted": row["counted"],
                "is_vibrissa": row["is_vibrissa"],
                "mouse": {},
                "models": {},
                "pmids": set(),
            },
        )
        g["mouse"][row["targetInModel"]] = row["targetInModelMgiId"]
        for model in row["biologicalModels"]:
            comp = model["allelicComposition"]
            if comp is None:
                raise MousePhenotypeError(f"model without allelic composition for {key}")
            parsed = parse_model(comp, row["targetInModel"])
            if not parsed["parsed"]:
                unparsed.add(comp)
            model_key = model["id"] or f"{comp}|{model['geneticBackground']}"
            g["models"][model_key] = (comp, parsed)
            g["pmids"].update(model["literature"] or [])
    out = []
    for (gene_id, mp_id), g in sorted(groups.items()):
        models = list(g["models"].values())
        n_null = sum(1 for _, p in models if p["designed_null"])
        class_counts = Counter(c for _, p in models for c in p["classes"])
        alleles = sorted({a for _, p in models for a in p["alleles"]})
        direction, note = _direction(g["category"], n_null)
        pmids = sorted(g["pmids"], key=lambda s: (len(s), s))
        mouse = sorted(g["mouse"].items())
        out.append(
            {
                "gene_id": gene_id,
                "symbol": symbols[gene_id],
                "mouse_gene": "|".join(m for m, _ in mouse),
                "mouse_gene_mgi_id": "|".join(i for _, i in mouse),
                "mp_id": mp_id,
                "mp_label": g["label"],
                "category": g["category"],
                "counted": g["counted"],
                "is_vibrissa": g["is_vibrissa"],
                "n_models": len(models),
                "n_alleles": len(alleles),
                "n_models_designed_null": n_null,
                "allele_classes": ";".join(f"{c}:{n}" for c, n in sorted(class_counts.items())),
                "example_alleles": "; ".join(sorted({c for c, _ in models})[:3]),
                "n_pmids": len(pmids),
                "example_pmids": "|".join(pmids[:5]),
                "direction": direction,
                "direction_note": note,
                "source": SOURCE_LABEL,
                "tier": TIER,
                "evidence_kind": EVIDENCE_KIND,
            }
        )
    rollup = pl.DataFrame(out, schema=ROLLUP_SCHEMA)
    if rollup.select("gene_id", "mp_id").n_unique() != rollup.height:
        raise MousePhenotypeError("roll-up is not unique on (gene_id, mp_id)")
    if rollup.height != hair.select("targetFromSourceId", "modelPhenotypeId").n_unique():
        raise MousePhenotypeError("roll-up lost or gained (gene, term) pairs")
    model_report = {
        "n_hair_source_rows": hair.height,
        "n_allelic_compositions_without_allele_symbol": len(unparsed),
        "allelic_compositions_without_allele_symbol": sorted(unparsed),
    }
    return rollup, model_report


def summarise(rollup: pl.DataFrame, l2g: pl.DataFrame | None, *, top_n: int = 30) -> dict:
    """Headline counts and the overlap with GWAS-prioritised (L2G-scored) genes."""
    counted = rollup.filter(pl.col("counted"))
    counted_genes = set(counted["gene_id"].to_list())
    per_category = {
        cat: rollup.filter(pl.col("category") == cat)["gene_id"].n_unique() for cat in CATEGORIES
    }
    summary = {
        "n_rows": rollup.height,
        "n_genes_any_hair_term": rollup["gene_id"].n_unique(),
        "n_genes_counted": len(counted_genes),
        "n_genes_only_uncounted_terms": rollup["gene_id"].n_unique() - len(counted_genes),
        "n_genes_counted_excluding_vibrissa_terms": counted.filter(~pl.col("is_vibrissa"))[
            "gene_id"
        ].n_unique(),
        "genes_per_category": per_category,
        "rows_per_direction": dict(
            sorted(Counter(rollup["direction"].to_list()).items(), key=lambda kv: kv[0])
        ),
        "genes_per_direction": {
            d: rollup.filter(pl.col("direction") == d)["gene_id"].n_unique()
            for d in (DIRECTION_LOSS, DIRECTION_EXCESS)
        },
    }
    if l2g is None:
        return summary
    best = (
        l2g.sort("l2g_score", descending=True)
        .group_by("gene_id", maintain_order=True)
        .agg(
            pl.col("l2g_score").first().alias("max_l2g"),
            pl.col("credible_set_id").first().alias("best_credible_set_id"),
            pl.col("credible_set_id").n_unique().alias("n_credible_sets"),
        )
    )
    l2g_genes = set(best["gene_id"].to_list())
    pheno = (
        counted.sort("category", "mp_label")
        .group_by("gene_id", maintain_order=True)
        .agg(
            pl.col("symbol").first(),
            pl.col("mouse_gene").unique().sort().str.join("|"),
            pl.col("category").unique().sort().str.join("|").alias("categories"),
            pl.col("mp_label").str.join("; ").alias("phenotypes"),
            pl.col("direction").unique().sort().str.join("|").alias("directions"),
        )
    )
    overlap = pheno.join(best, on="gene_id", how="inner").sort(
        ["max_l2g", "gene_id"], descending=[True, False]
    )
    summary["l2g_overlap"] = {
        "n_genes_with_l2g": len(l2g_genes),
        "n_counted_genes_with_l2g": overlap.height,
        "n_counted_genes_with_l2g_ge_0.5": overlap.filter(pl.col("max_l2g") >= 0.5).height,
        "n_any_hair_term_genes_with_l2g": len(set(rollup["gene_id"].to_list()) & l2g_genes),
        "top": overlap.head(top_n).to_dicts(),
    }
    return summary


def build(raw: pl.DataFrame, genes: pl.DataFrame, l2g: pl.DataFrame | None = None) -> dict:
    """Pure core: raw source table in, ``{"terms", "rollup", "report"}`` out."""
    validate_raw(raw)
    known = set(genes["gene_id"].to_list())
    source_ids = set(raw["targetFromSourceId"].unique().to_list())
    terms, term_report = build_terms(raw)
    rollup, model_report = build_rollup(raw, terms, genes)
    report = {
        "source_id": SOURCE_ID,
        "source": SOURCE_LABEL,
        "tier": TIER,
        "evidence_kind": EVIDENCE_KIND,
        "licences": {
            "open_targets_platform": "CC0 1.0",
            "mgi_upstream": "CC BY 4.0 (named by Open Targets as the source)",
            "impc": "CC BY 4.0 (not named by Open Targets; alleles assumed to come via MGI)",
        },
        "n_source_rows": raw.height,
        "n_source_human_genes": len(source_ids),
        "n_source_human_genes_not_in_gene_index": len(source_ids - known),
        "terms": term_report,
        "models": model_report,
        "hair_terms_by_category": {
            cat: terms.filter(pl.col("category") == cat)
            .select("mp_id", "mp_label", "n_human_genes")
            .to_dicts()
            for cat in CATEGORIES
        },
        "summary": summarise(rollup, l2g),
    }
    return {"terms": terms, "rollup": rollup, "report": report}


def run(log=print) -> dict:
    """Rebuild the three outputs from the checksum-verified source in S3."""
    from aga.manifest import load_lock
    from aga.normalize import read_parquet_source

    raw = read_parquet_source(SOURCE_ID, load_lock())
    genes = pl.read_parquet(config.NORMALIZED_DIR / "genes" / "genes.parquet")
    l2g = pl.read_parquet(config.NORMALIZED_DIR / "opentargets" / "l2g.parquet")
    built = build(raw, genes, l2g)
    report = built["report"]
    EVIDENCE_DIR.mkdir(parents=True, exist_ok=True)
    built["terms"].write_parquet(OUT_TERMS, compression="zstd")
    built["rollup"].write_parquet(OUT_ROLLUP, compression="zstd")
    OUT_REPORT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    s = report["summary"]
    log(f"source rows {report['n_source_rows']:,}; human genes {report['n_source_human_genes']:,}")
    log(
        f"human genes not in gene index (whole source): "
        f"{report['n_source_human_genes_not_in_gene_index']}"
    )
    log(
        f"hair terms {report['terms']['n_hair_terms']} "
        f"(excluded look-alikes {report['terms']['n_terms_matching_include_but_excluded']})"
    )
    log(f"roll-up rows {s['n_rows']:,}; genes with any hair term {s['n_genes_any_hair_term']:,}")
    log(f"genes with a counted hair phenotype {s['n_genes_counted']:,}")
    log(f"genes per category {s['genes_per_category']}")
    log(f"rows per direction {s['rows_per_direction']}")
    o = s["l2g_overlap"]
    log(f"counted genes that also have an L2G score: {o['n_counted_genes_with_l2g']}")
    return report
