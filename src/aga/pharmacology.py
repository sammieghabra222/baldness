"""Known pharmacology per gene: which drugs and chemical probes already act on it.

SEPARABLE SHARE-ALIKE LAYER. Everything this module writes goes to
``data/evidence_chembl/`` and nowhere else. The inputs are Open Targets 26.12 drug
tables whose core (drug identifiers, names, drug types, curated mechanisms of action,
curated indications) comes from ChEMBL, which is CC BY-SA 3.0 (share-alike). The rest of
the project is built from CC0 / permissive data and may be used commercially, so these
tables are never merged into ``data/evidence/``, and no other table may copy columns
from them. Downstream code joins on ``gene_id`` at display time only. See
``LICENSE_NOTE.txt`` next to the outputs and decisions D003 and D010.

What it does, in plain language
-------------------------------
For every human gene it answers: "has anyone already made a molecule that acts on the
protein this gene encodes, how far did that molecule get in clinical development, and
was it ever tested or approved for hair loss?"

* ``gene_drug.parquet``: one row per (gene, drug).
* ``gene_pharmacology.parquet``: one row per gene, summarising its drugs and probes.

Why
---
A gene that already has an approved or clinical-stage drug is cheaper and faster to
test than one nobody has drugged, and an existing drug tells you which modality (small
molecule, antibody, ...) is known to work on that protein.

How the link from drug to gene is made
--------------------------------------
Through the "mechanism of action" table: a curated (ChEMBL, ``manual``) or
machine-inferred (Open Targets, ``electronic``) statement such as "finasteride is an
inhibitor of steroid 5-alpha-reductase 2". Each statement names one target, which can be
a single protein or a whole protein family or multi-protein complex. A family or complex
is expanded to every member gene.

How this can mislead
--------------------
* **"A drug exists" is not "the drug regrows hair".** A row here says a molecule acts
  on the protein. It says nothing about whether acting on it helps hair, and nothing
  about DIRECTION: the genetics may call for more of the protein's activity while every
  existing drug is an inhibitor, or the reverse. Direction is not assessed here at all.
* **An alopecia indication is not proof of efficacy.** "Has an androgenetic alopecia
  indication" includes failed and abandoned trials. Only the stage ``APPROVAL`` means a
  regulator authorised the drug for that condition. This is also NOT the project's
  regrowth-evidence axis and must not be folded into it or into genetic evidence.
* **Family and complex expansion over-attributes.** Dutasteride is recorded against the
  "steroid 5-alpha-reductase" family, so it appears on SRD5A1, SRD5A2 and SRD5A3 alike,
  although the table does not say it inhibits each one equally. ``target_types`` and
  ``is_single_protein_target`` let a reader separate direct single-protein statements
  from membership of a family or complex.
* **The recorded mechanism is the textbook one, not necessarily the one that matters
  for hair.** Minoxidil is recorded as an opener of a potassium channel (the blood
  pressure mechanism); why it grows hair is not established by this table.
  Spironolactone is recorded against the mineralocorticoid receptor only, although it is
  used in hair loss for its anti-androgen effect. Missing targets are common.
* **Well-studied genes look better.** Drug counts measure how much industry attention a
  protein has had, not how good a target it is.
* **Stages are harmonised by Open Targets from seven source families, partly with
  machine-learning extraction** of trial registrations. Drug-indication links from
  trials are model output above a confidence threshold, not hand-checked facts.
* **"Approved" means the molecule (or a salt form of it) reached approval for ANY
  disease, anywhere, at any time**, including medicines later withdrawn.
* **Salt forms are separate drug rows.** ChEMBL distinguishes a parent molecule from
  child forms (salts and similar). ``n_drugs`` counts every form;
  ``n_parent_drugs`` counts each parent once.
* A drug with a hair-loss indication but no recorded mechanism of action is invisible in
  the per-gene tables. Those are listed in the report under
  ``hair_indication_drugs_without_target``.
"""

from __future__ import annotations

import json
from pathlib import Path

import polars as pl

from aga import config, geneids

#: The only directory this module writes to. Deliberately not under data/evidence.
OUT_DIR = config.DATA_DIR / "evidence_chembl"

SOURCE_IDS = {
    "molecule": "opentargets_drug_molecule",
    "mechanism": "opentargets_drug_mechanism_of_action",
    "clinical_target": "opentargets_clinical_target",
    "indication": "opentargets_clinical_indication",
    "probe": "opentargets_chemical_probe",
    "disease": "opentargets_disease",
}


class PharmacologyError(ValueError):
    pass


# --------------------------------------------------------------------------------------
# Clinical stages
# --------------------------------------------------------------------------------------

#: Open Targets' harmonised clinical stages, least to most advanced, in the order given
#: on https://platform-docs.opentargets.org/drug/clinical-report (accessed 2026-12-18).
#: PHASE_4 and WITHDRAWAL occur only in the drug-target table; the drug-level and
#: indication-level stages fold both into APPROVAL ("Phase IV and Withdrawal count as
#: Approval"). The rank is an ordering only: the gaps between ranks mean nothing.
STAGE_RANK: dict[str, int] = {
    "UNKNOWN": 0,
    "PRECLINICAL": 1,
    "IND": 2,
    "EARLY_PHASE_1": 3,
    "PHASE_1": 4,
    "PHASE_1_2": 5,
    "PHASE_2": 6,
    "PHASE_2_3": 7,
    "PHASE_3": 8,
    "PREAPPROVAL": 9,
    "PHASE_4": 10,
    "APPROVAL": 11,
    "WITHDRAWAL": 12,
}
RANK_STAGE = {v: k for k, v in STAGE_RANK.items()}
#: Stages allowed at drug level and indication level (no PHASE_4 / WITHDRAWAL).
DRUG_LEVEL_STAGES = frozenset(STAGE_RANK) - {"PHASE_4", "WITHDRAWAL"}

SINGLE_PROTEIN = "single protein"

# --------------------------------------------------------------------------------------
# Hair indications: an explicit, reviewed list. Nothing is matched by name at run time.
# --------------------------------------------------------------------------------------

#: disease id -> (name in the Open Targets 26.12 disease index, category).
#: Categories:
#:   aga                  androgenetic alopecia itself, the trait this project studies
#:   alopecia_unspecified "alopecia" with no subtype. The source labels filed under it
#:                        include "male pattern hair loss" and "hair loss", so some of
#:                        these ARE androgenetic alopecia, but the table cannot say which
#:   alopecia_other       a different disease that also loses hair (autoimmune, scarring,
#:                        chemotherapy). Different biology from androgenetic alopecia
#:   hypotrichosis        sparse hair, mostly eyelash/eyebrow. Kept visible but NOT
#:                        counted as an alopecia indication
HAIR_INDICATIONS: dict[str, tuple[str, str]] = {
    "MONDO_0005339": ("androgenetic alopecia", "aga"),
    "MONDO_0004907": ("alopecia", "alopecia_unspecified"),
    "HP_0002293": ("Alopecia of scalp", "alopecia_unspecified"),
    "MONDO_0005340": ("alopecia areata", "alopecia_other"),
    "MONDO_0019080": ("alopecia totalis", "alopecia_other"),
    "MONDO_0008757": ("alopecia universalis congenita", "alopecia_other"),
    "MONDO_0005483": ("chemotherapy-induced alopecia", "alopecia_other"),
    "EFO_1002028": ("cicatricial alopecia", "alopecia_other"),
    "EFO_0009855": ("frontal fibrosing alopecia", "alopecia_other"),
    # Scarring alopecia. Its only ontology parent is "lichen planus", not "alopecia", so
    # the ontology check alone never sees it; the disease index itself describes frontal
    # fibrosing alopecia (the row above) as one of its three forms.
    "EFO_0009856": ("lichen planopilaris", "alopecia_other"),
    "MONDO_0022113": ("central centrifugal cicatricial alopecia", "alopecia_other"),
    "MONDO_0003037": ("hypotrichosis", "hypotrichosis"),
    "MONDO_0018914": ("hypotrichosis simplex", "hypotrichosis"),
    "HP_0045075": ("Sparse eyebrow", "hypotrichosis"),
}
ALOPECIA_CATEGORIES = ("aga", "alopecia_unspecified", "alopecia_other")
#: Root term whose ontology descendants must all be classified above if a drug uses them.
ALOPECIA_ROOT = "MONDO_0004907"

#: Diseases whose names look hair-related but are deliberately NOT hair-loss
#: indications. id -> (name, reason). A hair-looking name that is in neither dictionary
#: stops the build, so a new release cannot slip an unreviewed term past this list.
HAIR_NEAR_MISSES: dict[str, tuple[str, str]] = {
    "HP_0001007": ("Hirsutism", "excess hair, the opposite problem"),
    "MONDO_0019280": ("hypertrichosis", "excess hair, the opposite problem"),
    "MONDO_0013189": ("trichotillomania", "compulsive hair pulling, a psychiatric disorder"),
    "MONDO_0006552": ("folliculitis", "infection or inflammation of follicles, not hair loss"),
    "HP_0030436": ("Fibrofolliculoma", "benign follicle tumour"),
    "MONDO_0018906": ("follicular lymphoma", "lymph-node follicles, a blood cancer"),
    "MONDO_0018935": ("hairy cell leukemia", "blood cancer named for cell shape"),
    "MONDO_0005034": ("thyroid gland follicular carcinoma", "thyroid follicles, a cancer"),
    "EFO_1001360": ("Leukoplakia, Hairy", "mouth lesion named for its appearance"),
    "MONDO_0005996": ("trichuriasis", "whipworm infection"),
    "MONDO_0002154": ("trichomoniasis", "parasitic infection"),
    "EFO_0007520": ("trichinosis", "roundworm infection"),
    "MONDO_0005968": ("sporotrichosis", "fungal infection"),
    "MONDO_0100017": (
        "pityriasis rubra pilaris",
        "scaling, inflammatory skin disease named for its follicular bumps; hair thinning "
        "is an occasional feature, not what the drugs are tested against",
    ),
    "MONDO_0010585": (
        "X-linked hypohidrotic ectodermal dysplasia",
        "congenital developmental disorder of sweat glands, teeth and hair caused by EDA "
        "mutations; sparse hair from birth is one feature, it is not a hair-loss "
        "indication. Listed here so it stays visible: it is the ectodysplasin pathway",
    ),
}
#: Case-insensitive screen used only to catch unreviewed hair-looking disease names.
#: It is a net, not a classifier: a hit only forces a human decision (add the id to one
#: of the two dictionaries above). It cannot catch a hair-loss disease whose name has
#: none of these fragments AND which sits outside the "alopecia" branch of the
#: ontology, so widen it whenever such a term is found. "pilar" / "pili" cover lichen
#: planopilaris, pili torti and similar; "atrich" atrichia (already caught by "trich",
#: kept so the intent is explicit); "madaros" madarosis (loss
#: of eyelashes or eyebrows); "ectodermal dysplas" the syndromes with sparse hair.
HAIR_NAME_PATTERN = (
    r"(?i)alopec|hair|bald|hirsut|trich|scalp|follic|effluvium"
    r"|pilar|pili|atrich|madaros|eyelash|eyebrow|ectodermal dysplas"
)

# --------------------------------------------------------------------------------------
# Schemas
# --------------------------------------------------------------------------------------

_STR_LIST = pl.List(pl.String)
#: Columns each input must have. ``None`` means "present, any type" (nested structs).
INPUT_SCHEMAS: dict[str, dict[str, pl.DataType | None]] = {
    "molecule": {
        "id": pl.String(),
        "name": pl.String(),
        "drugType": pl.String(),
        "parentId": pl.String(),
        "maximumClinicalStage": pl.String(),
    },
    "mechanism": {
        "mechanismOfAction": pl.String(),
        "actionType": pl.String(),
        "chemblIds": _STR_LIST,
        "targetName": pl.String(),
        "targetType": pl.String(),
        "targets": _STR_LIST,
        "curation": pl.String(),
    },
    "clinical_target": {
        "drugId": pl.String(),
        "targetId": pl.String(),
        "maxClinicalStage": pl.String(),
    },
    "indication": {
        "drugId": pl.String(),
        "diseaseId": pl.String(),
        "maxClinicalStage": pl.String(),
    },
    "probe": {
        "targetId": pl.String(),
        "drugFromSource": pl.String(),
        "drugFromSourceId": pl.String(),
        "isHighQuality": pl.Boolean(),
    },
    "disease": {"id": pl.String(), "name": pl.String(), "descendants": _STR_LIST},
}

_HAIR_STRUCT = pl.Struct(
    {
        "disease_id": pl.String,
        "disease_name": pl.String,
        "category": pl.String,
        "stage": pl.String,
    }
)

GENE_DRUG_SCHEMA = {
    "gene_id": pl.String,
    "symbol": pl.String,
    "drug_id": pl.String,
    "drug_name": pl.String,
    "parent_drug_id": pl.String,
    "drug_type": pl.String,
    "mechanisms_of_action": _STR_LIST,
    "action_types": _STR_LIST,
    "target_names": _STR_LIST,
    "target_types": _STR_LIST,
    "is_single_protein_target": pl.Boolean,
    "curation": _STR_LIST,
    "has_clinical_record": pl.Boolean,
    "target_clinical_stage": pl.String,
    "withdrawal_evidence": pl.Boolean,
    "max_stage": pl.String,
    "max_stage_rank": pl.Int8,
    "is_approved": pl.Boolean,
    "n_indications": pl.UInt32,
    "max_indication_stage": pl.String,
    "n_approved_indications": pl.UInt32,
    "has_aga_indication": pl.Boolean,
    "aga_stage": pl.String,
    "has_alopecia_indication": pl.Boolean,
    "alopecia_best_stage": pl.String,
    "has_hypotrichosis_indication": pl.Boolean,
    "hair_indications": pl.List(_HAIR_STRUCT),
    "release": pl.String,
}

_ALOPECIA_DRUG_STRUCT = pl.Struct(
    {
        "drug_id": pl.String,
        "drug_name": pl.String,
        "has_aga_indication": pl.Boolean,
        "aga_stage": pl.String,
        "alopecia_best_stage": pl.String,
    }
)

GENE_PHARMACOLOGY_SCHEMA = {
    "gene_id": pl.String,
    "symbol": pl.String,
    "n_drugs": pl.UInt32,
    "n_parent_drugs": pl.UInt32,
    "n_drugs_single_protein": pl.UInt32,
    "n_drugs_with_clinical_record": pl.UInt32,
    "max_stage": pl.String,
    "max_stage_rank": pl.Int8,
    "n_approved": pl.UInt32,
    "modalities": _STR_LIST,
    "action_types": _STR_LIST,
    "n_alopecia_drugs": pl.UInt32,
    "n_aga_drugs": pl.UInt32,
    "aga_drug_names": _STR_LIST,
    "alopecia_drugs": pl.List(_ALOPECIA_DRUG_STRUCT),
    "top_drugs": _STR_LIST,
    "has_chemical_probe": pl.Boolean,
    "n_probes": pl.UInt32,
    "n_high_quality_probes": pl.UInt32,
    "probe_names": _STR_LIST,
    "release": pl.String,
}

TOP_DRUGS = 5


def validate_input(df: pl.DataFrame, name: str) -> None:
    """Fail if an input lacks a column this module reads, or its type has changed."""
    for col, dtype in INPUT_SCHEMAS[name].items():
        if col not in df.columns:
            raise PharmacologyError(f"{name}: missing column {col!r}; has {df.columns}")
        if dtype is not None and df.schema[col] != dtype:
            raise PharmacologyError(f"{name}.{col}: expected {dtype}, got {df.schema[col]}")
    if df.height == 0:
        raise PharmacologyError(f"{name}: table is empty")


def _check_stages(values: pl.Series, allowed, context: str) -> None:
    if values.null_count():
        raise PharmacologyError(f"{context}: {values.null_count()} null clinical stages")
    unknown = sorted(set(values.unique().to_list()) - set(allowed))
    if unknown:
        raise PharmacologyError(f"{context}: unknown clinical stage values {unknown}")


def _rank(col: str) -> pl.Expr:
    return pl.col(col).replace_strict(STAGE_RANK, return_dtype=pl.Int8)


def _stage(col: str) -> pl.Expr:
    return pl.col(col).replace_strict(RANK_STAGE, return_dtype=pl.String)


# --------------------------------------------------------------------------------------
# Drugs
# --------------------------------------------------------------------------------------


def build_drugs(molecule: pl.DataFrame, indication: pl.DataFrame) -> pl.DataFrame:
    """One row per drug molecule with its most advanced clinical stage.

    ``max_stage`` is Open Targets' own drug-level stage: the most advanced stage across
    every clinical report naming the molecule (a parent molecule also inherits the stage
    of its salt forms). ``max_indication_stage`` is recomputed here from the
    drug-indication table and can be lower, because US approvals from Drugs@FDA set a
    drug's approval status without naming a disease, and because parents inherit stage
    but not indications from their salt forms.
    """
    validate_input(molecule, "molecule")
    validate_input(indication, "indication")
    if molecule["id"].n_unique() != molecule.height or molecule["id"].null_count():
        raise PharmacologyError("molecule: drug ids are not unique and non-null")
    if molecule["name"].null_count():
        raise PharmacologyError(f"molecule: {molecule['name'].null_count()} drugs without a name")
    _check_stages(molecule["maximumClinicalStage"], DRUG_LEVEL_STAGES, "molecule")
    _check_stages(indication["maxClinicalStage"], DRUG_LEVEL_STAGES, "indication")
    if indication.select("drugId", "diseaseId").null_count().row(0) != (0, 0):
        raise PharmacologyError("indication: null drug or disease ids")
    if indication.select("drugId", "diseaseId").n_unique() != indication.height:
        raise PharmacologyError("indication: duplicate (drug, disease) rows")
    orphan = set(indication["drugId"].unique().to_list()) - set(molecule["id"].to_list())
    if orphan:
        raise PharmacologyError(
            f"indication: {len(orphan)} drug ids not in molecule, e.g. {sorted(orphan)[:3]}"
        )

    per_drug = indication.group_by("drugId").agg(
        pl.len().cast(pl.UInt32).alias("n_indications"),
        _rank("maxClinicalStage").max().alias("_ind_rank"),
        (pl.col("maxClinicalStage") == "APPROVAL")
        .sum()
        .cast(pl.UInt32)
        .alias("n_approved_indications"),
    )
    return (
        molecule.select(
            pl.col("id").alias("drug_id"),
            pl.col("name").alias("drug_name"),
            pl.col("parentId").alias("parent_drug_id"),
            pl.col("drugType").fill_null("Unknown").alias("drug_type"),
            pl.col("maximumClinicalStage").alias("max_stage"),
            _rank("maximumClinicalStage").alias("max_stage_rank"),
            (pl.col("maximumClinicalStage") == "APPROVAL").alias("is_approved"),
        )
        .join(per_drug, left_on="drug_id", right_on="drugId", how="left")
        .with_columns(
            pl.col("n_indications").fill_null(0),
            pl.col("n_approved_indications").fill_null(0),
            _stage("_ind_rank").alias("max_indication_stage"),
        )
        .drop("_ind_rank")
    )


# --------------------------------------------------------------------------------------
# Hair indications
# --------------------------------------------------------------------------------------


def classify_hair_indications(
    indication: pl.DataFrame, disease: pl.DataFrame
) -> tuple[pl.DataFrame, dict]:
    """Pick out drug-indication rows for hair loss, using the reviewed id list only.

    Returns the hair rows (``drugId, disease_id, disease_name, category, stage``) and a
    report of exactly what was matched and what was excluded. Fails when:

    * an indication uses a disease id missing from the disease index;
    * a listed id carries a different name in the index than the one reviewed;
    * a disease in use has a hair-looking name, or sits under "alopecia" in the
      ontology, but is in neither the matched list nor the near-miss list.
    """
    validate_input(indication, "indication")
    validate_input(disease, "disease")
    if disease["id"].n_unique() != disease.height:
        raise PharmacologyError("disease: duplicate ids")
    names = dict(zip(disease["id"].to_list(), disease["name"].to_list(), strict=True))

    used = indication.group_by("diseaseId").agg(pl.len().alias("n_drugs"))
    n_drugs = dict(zip(used["diseaseId"].to_list(), used["n_drugs"].to_list(), strict=True))
    missing = sorted(set(n_drugs) - set(names))
    if missing:
        raise PharmacologyError(
            f"indication: {len(missing)} disease ids not in the disease index, e.g. {missing[:3]}"
        )

    reviewed_lists = {"HAIR_INDICATIONS": HAIR_INDICATIONS, "HAIR_NEAR_MISSES": HAIR_NEAR_MISSES}
    for label, table in reviewed_lists.items():
        for did, (expected, _) in table.items():
            if did in names and names[did] != expected:
                raise PharmacologyError(
                    f"{label}: {did} was reviewed as {expected!r} but the disease index "
                    f"now calls it {names[did]!r}; review the list"
                )
            if did in n_drugs and did not in names:
                raise PharmacologyError(f"{label}: {did} is not in the disease index")
    overlap = set(HAIR_INDICATIONS) & set(HAIR_NEAR_MISSES)
    if overlap:
        raise PharmacologyError(f"ids both matched and excluded: {sorted(overlap)}")

    reviewed = set(HAIR_INDICATIONS) | set(HAIR_NEAR_MISSES)
    looks_hairy = set(
        disease.filter(
            pl.col("id").is_in(list(n_drugs)) & pl.col("name").str.contains(HAIR_NAME_PATTERN)
        )["id"].to_list()
    )
    root = disease.filter(pl.col("id") == ALOPECIA_ROOT)
    under_root = set(root["descendants"][0].to_list()) if root.height else set()
    unreviewed = sorted((looks_hairy | (under_root & set(n_drugs))) - reviewed)
    if unreviewed:
        raise PharmacologyError(
            "hair-looking diseases in the indication table are in neither HAIR_INDICATIONS "
            f"nor HAIR_NEAR_MISSES: {[(d, names[d]) for d in unreviewed]}"
        )

    category = {k: v[1] for k, v in HAIR_INDICATIONS.items()}
    hair = indication.filter(pl.col("diseaseId").is_in(list(HAIR_INDICATIONS))).select(
        "drugId",
        pl.col("diseaseId").alias("disease_id"),
        pl.col("diseaseId").replace_strict(names, return_dtype=pl.String).alias("disease_name"),
        pl.col("diseaseId").replace_strict(category, return_dtype=pl.String).alias("category"),
        pl.col("maxClinicalStage").alias("stage"),
    )
    report = {
        "matched": [
            {"disease_id": d, "name": n, "category": c, "n_drugs": n_drugs.get(d, 0)}
            for d, (n, c) in HAIR_INDICATIONS.items()
        ],
        "near_misses_excluded": [
            {"disease_id": d, "name": n, "reason": r, "n_drugs": n_drugs.get(d, 0)}
            for d, (n, r) in HAIR_NEAR_MISSES.items()
        ],
        "name_screen_pattern": HAIR_NAME_PATTERN,
        "n_hair_indication_rows": hair.height,
        "n_drugs_with_hair_indication": hair["drugId"].n_unique(),
    }
    return hair, report


def _hair_per_drug(hair: pl.DataFrame) -> pl.DataFrame:
    """Collapse hair indication rows to one row per drug."""
    is_aga = pl.col("category") == "aga"
    is_alo = pl.col("category").is_in(list(ALOPECIA_CATEGORIES))
    rank = pl.col("stage").replace_strict(STAGE_RANK, return_dtype=pl.Int8)
    return (
        hair.sort("drugId", "disease_id")
        .group_by("drugId", maintain_order=True)
        .agg(
            is_aga.any().alias("has_aga_indication"),
            rank.filter(is_aga).max().alias("_aga_rank"),
            is_alo.any().alias("has_alopecia_indication"),
            rank.filter(is_alo).max().alias("_alo_rank"),
            (pl.col("category") == "hypotrichosis").any().alias("has_hypotrichosis_indication"),
            pl.struct("disease_id", "disease_name", "category", "stage").alias("hair_indications"),
        )
        .with_columns(
            _stage("_aga_rank").alias("aga_stage"),
            _stage("_alo_rank").alias("alopecia_best_stage"),
        )
        .drop("_aga_rank", "_alo_rank")
    )


# --------------------------------------------------------------------------------------
# gene x drug
# --------------------------------------------------------------------------------------


def build_gene_drug(
    drugs: pl.DataFrame,
    mechanism: pl.DataFrame,
    clinical_target: pl.DataFrame,
    hair: pl.DataFrame,
    genes: pl.DataFrame,
) -> tuple[pl.DataFrame, dict]:
    """One row per (gene, drug) from the mechanism-of-action table.

    The mechanism table is the backbone because it is the only one that says HOW a drug
    acts on a target. The clinical drug-target table (which only covers drugs with at
    least one clinical report) must be a subset of it; if it is not, the build stops
    instead of dropping pairs.

    A drug can have several mechanism statements for the same gene (for example as a
    member of two overlapping families); they are collected into lists.
    """
    validate_input(mechanism, "mechanism")
    validate_input(clinical_target, "clinical_target")
    report: dict = {"n_mechanism_rows": mechanism.height}

    no_drug = mechanism.filter(pl.col("chemblIds").list.len().fill_null(0) == 0)
    no_target = mechanism.filter(pl.col("targets").list.len().fill_null(0) == 0)
    report["n_mechanism_rows_without_drug"] = no_drug.height
    report["n_mechanism_rows_without_gene_target"] = no_target.height
    report["mechanism_rows_without_gene_target_by_target_type"] = {
        r["targetType"] or "null": r["len"]
        for r in no_target.group_by("targetType").len().sort("len", descending=True).to_dicts()
    }

    long = (
        mechanism.select(
            pl.col("chemblIds").alias("drug_id"),
            pl.col("targets").alias("gene_id"),
            "mechanismOfAction",
            "actionType",
            "targetName",
            "targetType",
            "curation",
        )
        # Rows with no drug or no human gene are removed explicitly (and counted above
        # and below) instead of relying on how explode treats an empty list.
        .filter((pl.col("drug_id").list.len() > 0) & (pl.col("gene_id").list.len() > 0))
        .explode("drug_id")
        .explode("gene_id")
    )
    drugs_any = set(mechanism["chemblIds"].explode().drop_nulls().unique().to_list())
    if long.select(pl.col("drug_id", "gene_id").null_count()).row(0) != (0, 0):
        raise PharmacologyError("mechanism: null entries inside drug or target lists")
    drugs_with_gene = set(long["drug_id"].unique().to_list())
    report["n_drugs_with_mechanism"] = len(drugs_any)
    report["n_drugs_with_mechanism_but_no_gene_target"] = len(drugs_any - drugs_with_gene)

    unknown_drugs = drugs_with_gene - set(drugs["drug_id"].to_list())
    if unknown_drugs:
        raise PharmacologyError(
            f"mechanism: {len(unknown_drugs)} drug ids not in molecule, "
            f"e.g. {sorted(unknown_drugs)[:3]}"
        )

    known = set(genes["gene_id"].to_list())
    target_ids = set(long["gene_id"].unique().to_list()) | set(
        clinical_target["targetId"].drop_nulls().unique().to_list()
    )
    unknown_genes = sorted(target_ids - known)
    report["n_distinct_target_gene_ids"] = len(target_ids)
    report["n_target_gene_ids_not_in_gene_index"] = len(unknown_genes)
    report["target_gene_ids_not_in_gene_index"] = unknown_genes[:50]
    geneids.assert_known_gene_ids(long["gene_id"], genes, context="mechanism of action targets")
    geneids.assert_known_gene_ids(
        clinical_target["targetId"], genes, context="clinical_target targets"
    )

    def uniq(col: str) -> pl.Expr:
        return pl.col(col).drop_nulls().unique().sort()

    pairs = long.group_by("gene_id", "drug_id").agg(
        uniq("mechanismOfAction").alias("mechanisms_of_action"),
        uniq("actionType").alias("action_types"),
        uniq("targetName").alias("target_names"),
        uniq("targetType").alias("target_types"),
        (pl.col("targetType") == SINGLE_PROTEIN)
        .fill_null(False)
        .any()
        .alias("is_single_protein_target"),  # fmt: skip
        uniq("curation").alias("curation"),
    )
    report["n_pairs_with_several_action_types"] = pairs.filter(
        pl.col("action_types").list.len() > 1
    ).height

    _check_stages(clinical_target["maxClinicalStage"], STAGE_RANK, "clinical_target")
    if clinical_target["drugId"].null_count():
        raise PharmacologyError("clinical_target: null drug ids")
    ct = clinical_target.select(
        pl.col("targetId").alias("gene_id"),
        pl.col("drugId").alias("drug_id"),
        pl.col("maxClinicalStage").alias("target_clinical_stage"),
    )
    if ct.select("gene_id", "drug_id").n_unique() != ct.height:
        raise PharmacologyError("clinical_target: duplicate (drug, target) rows")
    ct_only = ct.join(pairs, on=["gene_id", "drug_id"], how="anti")
    report["n_clinical_target_pairs"] = ct.height
    report["n_clinical_target_pairs_without_mechanism"] = ct_only.height
    if ct_only.height:
        raise PharmacologyError(
            f"{ct_only.height} clinical_target pairs have no mechanism-of-action row, "
            f"e.g. {ct_only.head(3).rows()}; refusing to drop them"
        )

    out = (
        pairs.join(ct, on=["gene_id", "drug_id"], how="left")
        .join(drugs, on="drug_id", how="left")
        .join(_hair_per_drug(hair), left_on="drug_id", right_on="drugId", how="left")
        .join(genes.select("gene_id", "symbol"), on="gene_id", how="left")
        .with_columns(
            pl.col("target_clinical_stage").is_not_null().alias("has_clinical_record"),
            (pl.col("target_clinical_stage") == "WITHDRAWAL")
            .fill_null(False)
            .alias("withdrawal_evidence"),
            pl.col("has_aga_indication").fill_null(False),
            pl.col("has_alopecia_indication").fill_null(False),
            pl.col("has_hypotrichosis_indication").fill_null(False),
            pl.col("hair_indications").fill_null([]),
            pl.lit(config.OPEN_TARGETS_RELEASE).alias("release"),
        )
        .select(list(GENE_DRUG_SCHEMA))
        .cast(GENE_DRUG_SCHEMA)
        .sort("gene_id", "drug_id")
    )
    if out.height != pairs.height:
        raise PharmacologyError(f"join changed row count: {pairs.height} -> {out.height}")
    if out.select("gene_id", "drug_id").n_unique() != out.height:
        raise PharmacologyError("gene_drug: duplicate (gene, drug) rows")
    nulls = out.select(pl.col("drug_name", "max_stage", "symbol").null_count()).row(0)
    if any(nulls):
        raise PharmacologyError(f"gene_drug: nulls in drug_name/max_stage/symbol: {nulls}")

    report["n_gene_drug_rows"] = out.height
    report["n_genes_with_drug"] = out["gene_id"].n_unique()
    report["n_drugs_with_gene_target"] = out["drug_id"].n_unique()
    report["n_pairs_without_clinical_record"] = out.filter(~pl.col("has_clinical_record")).height
    report["n_pairs_via_family_or_complex_only"] = out.filter(
        ~pl.col("is_single_protein_target")
    ).height
    return out, report


# --------------------------------------------------------------------------------------
# Chemical probes
# --------------------------------------------------------------------------------------


def build_gene_probes(probe: pl.DataFrame, genes: pl.DataFrame) -> tuple[pl.DataFrame, dict]:
    """One row per gene with a chemical probe.

    A chemical probe is a research-grade small molecule that hits the protein potently
    and selectively enough to use in experiments. It is not a drug: it need not be safe,
    absorbed or stable in a person. A probe means "this protein can be hit by a small
    molecule and there is a tool to test the biology", nothing more. The data come from
    the Probes & Drugs portal; ``isHighQuality`` is that portal's own flag.
    """
    validate_input(probe, "probe")
    report = {"n_probe_rows": probe.height}
    n_null = probe["targetId"].null_count()
    report["n_probe_rows_without_gene_target"] = n_null
    probe = probe.drop_nulls("targetId")
    unknown = sorted(set(probe["targetId"].unique().to_list()) - set(genes["gene_id"].to_list()))
    report["n_probe_gene_ids_not_in_gene_index"] = len(unknown)
    geneids.assert_known_gene_ids(probe["targetId"], genes, context="chemical probe targets")
    if probe.select("targetId", "drugFromSourceId").n_unique() != probe.height:
        raise PharmacologyError("probe: duplicate (target, probe) rows")
    if probe.select(pl.col("drugFromSource", "isHighQuality").null_count()).row(0) != (0, 0):
        raise PharmacologyError("probe: null probe names or quality flags")
    out = probe.group_by("targetId").agg(
        pl.col("drugFromSourceId").n_unique().cast(pl.UInt32).alias("n_probes"),
        pl.col("drugFromSourceId")
        .filter(pl.col("isHighQuality"))
        .n_unique()
        .cast(pl.UInt32)
        .alias("n_high_quality_probes"),
        pl.col("drugFromSource").unique().sort().alias("probe_names"),
    )
    report["n_genes_with_probe"] = out.height
    report["n_genes_with_high_quality_probe"] = out.filter(
        pl.col("n_high_quality_probes") > 0
    ).height
    return out.rename({"targetId": "gene_id"}), report


# --------------------------------------------------------------------------------------
# gene summary
# --------------------------------------------------------------------------------------


def build_gene_pharmacology(
    gene_drug: pl.DataFrame, gene_probes: pl.DataFrame, genes: pl.DataFrame
) -> pl.DataFrame:
    """One row per gene that has at least one drug or one chemical probe.

    Genes with neither are absent: absence means "nothing recorded in Open Targets
    26.12", which is not the same as "undruggable".

    ``top_drugs`` lists up to five drug names, most advanced first; ties are broken in
    favour of drugs recorded directly against this single protein, then by number of
    indications, then alphabetically. It is a display convenience, not a ranking of
    quality.
    """
    ordered = gene_drug.sort(
        ["gene_id", "max_stage_rank", "is_single_protein_target", "n_indications", "drug_name"],
        descending=[False, True, True, True, False],
    )
    alo = pl.col("has_alopecia_indication")
    summary = ordered.group_by("gene_id", maintain_order=True).agg(
        pl.col("drug_id").n_unique().cast(pl.UInt32).alias("n_drugs"),
        pl.coalesce("parent_drug_id", "drug_id").n_unique().cast(pl.UInt32).alias("n_parent_drugs"),
        pl.col("is_single_protein_target").sum().cast(pl.UInt32).alias("n_drugs_single_protein"),
        pl.col("has_clinical_record").sum().cast(pl.UInt32).alias("n_drugs_with_clinical_record"),
        pl.col("max_stage_rank").max().alias("max_stage_rank"),
        pl.col("is_approved").sum().cast(pl.UInt32).alias("n_approved"),
        pl.col("drug_type").unique().sort().alias("modalities"),
        pl.col("action_types").explode().drop_nulls().unique().sort().alias("action_types"),
        alo.sum().cast(pl.UInt32).alias("n_alopecia_drugs"),
        pl.col("has_aga_indication").sum().cast(pl.UInt32).alias("n_aga_drugs"),
        pl.col("drug_name").filter(pl.col("has_aga_indication")).sort().alias("aga_drug_names"),
        pl.struct("drug_id", "drug_name", "has_aga_indication", "aga_stage", "alopecia_best_stage")
        .filter(alo)
        .alias("alopecia_drugs"),
        pl.col("drug_name").head(TOP_DRUGS).alias("top_drugs"),
    )
    out = (
        summary.join(gene_probes, on="gene_id", how="full", coalesce=True)
        .join(genes.select("gene_id", "symbol"), on="gene_id", how="left")
        .with_columns(
            pl.col(
                "n_drugs",
                "n_parent_drugs",
                "n_drugs_single_protein",
                "n_drugs_with_clinical_record",
                "n_approved",
                "n_alopecia_drugs",
                "n_aga_drugs",
                "n_probes",
                "n_high_quality_probes",
            ).fill_null(0),
            pl.col(
                "modalities", "action_types", "aga_drug_names", "top_drugs", "probe_names"
            ).fill_null([]),  # fmt: skip
            pl.col("alopecia_drugs").fill_null([]),
            _stage("max_stage_rank").alias("max_stage"),
            pl.lit(config.OPEN_TARGETS_RELEASE).alias("release"),
        )
        .with_columns((pl.col("n_probes") > 0).alias("has_chemical_probe"))
        .select(list(GENE_PHARMACOLOGY_SCHEMA))
        .cast(GENE_PHARMACOLOGY_SCHEMA)
        .sort("gene_id")
    )
    if out["gene_id"].n_unique() != out.height:
        raise PharmacologyError("gene_pharmacology: duplicate gene ids")
    if out["symbol"].null_count():
        raise PharmacologyError("gene_pharmacology: gene ids missing from the gene index")
    if out.filter((pl.col("n_drugs") == 0) & ~pl.col("has_chemical_probe")).height:
        raise PharmacologyError("gene_pharmacology: a gene has neither drug nor probe")
    return out


# --------------------------------------------------------------------------------------
# Sanity checks on drugs whose pharmacology is common knowledge
# --------------------------------------------------------------------------------------

#: drug name -> gene symbols the table must contain for it. These are parsing checks:
#: if finasteride stops mapping to SRD5A2, the join logic is broken. They check that the
#: table is read correctly, not that the table is right. Symbols are used for display of
#: the check only; the join itself is on gene ids.
EXPECTED_TARGETS: dict[str, set[str]] = {
    "FINASTERIDE": {"SRD5A2"},
    "DUTASTERIDE": {"SRD5A1", "SRD5A2"},
    "CLASCOTERONE": {"AR"},
    "BICALUTAMIDE": {"AR"},
    "BARICITINIB": {"JAK1", "JAK2"},
    "RITLECITINIB": {"JAK3"},
}
#: Reported verbatim with no expectation (the brief: "report exactly what the table says").
REPORTED_ONLY = ("MINOXIDIL", "SPIRONOLACTONE", "ENZALUTAMIDE", "FLUTAMIDE", "DEURUXOLITINIB")


def sanity_checks(gene_drug: pl.DataFrame, drugs: pl.DataFrame) -> dict:
    """What the table records for well-known hair and androgen drugs.

    Returns ``{"drugs": {name: {...}}, "failed": [...]}``. A drug absent from the
    molecule table, or present with no gene target, is reported as such.
    """
    out: dict = {"drugs": {}, "failed": []}
    for name in [*EXPECTED_TARGETS, *REPORTED_ONLY]:
        mol = drugs.filter(pl.col("drug_name") == name)
        rows = gene_drug.filter(pl.col("drug_name") == name).sort("symbol")
        entry: dict = {
            "in_molecule_table": mol.height > 0,
            "drug_ids": mol["drug_id"].to_list(),
            "max_stage": mol["max_stage"].to_list(),
            "targets": [
                {
                    "symbol": r["symbol"],
                    "gene_id": r["gene_id"],
                    "mechanisms_of_action": r["mechanisms_of_action"],
                    "action_types": r["action_types"],
                    "target_types": r["target_types"],
                    "curation": r["curation"],
                    "target_clinical_stage": r["target_clinical_stage"],
                }
                for r in rows.to_dicts()
            ],
            "hair_indications": (rows["hair_indications"][0].to_list() if rows.height else None),
        }
        out["drugs"][name] = entry
        expected = EXPECTED_TARGETS.get(name)
        if expected is not None:
            got = set(rows["symbol"].to_list())
            entry["expected_symbols"] = sorted(expected)
            entry["unexpected_extra_symbols"] = sorted(got - expected)
            entry["passed"] = expected <= got
            if not entry["passed"]:
                out["failed"].append(
                    f"{name}: expected {sorted(expected)}, table has {sorted(got)}"
                )
    return out


# --------------------------------------------------------------------------------------
# Licence note
# --------------------------------------------------------------------------------------

LICENSE_NOTE = """\
LICENCE NOTE FOR data/evidence_chembl/
======================================

Every file in this directory is derived from Open Targets Platform release {release}
drug tables (drug_molecule, drug_mechanism_of_action, clinical_target,
clinical_indication, chemical_probe). Drug identifiers (CHEMBL...), drug names, drug
types, curated ("manual") mechanisms of action and curated indications in those tables
originate from ChEMBL.

THIS DIRECTORY IS TREATED AS CC BY-SA 3.0 (ATTRIBUTION, SHARE-ALIKE). Keep it separate:
do not copy its columns into the CC0 tables under data/evidence/ or into any ranking
file that is meant to be distributed without share-alike terms. Join on gene_id at
display time only. If these files, or anything adapted from them, are redistributed,
the redistribution must credit ChEMBL and carry the same licence. Internal use is not
affected. (Project decisions D003 and D010.)

What the publishers say (all pages accessed 2026-12-18)
-------------------------------------------------------

1. ChEMBL, https://chembl.gitbook.io/chembl-interface-documentation/about
   section "Data Licensing":

   "The ChEMBL data is made available on a Creative Commons Attribution-Share Alike 3.0
   Unported License."

   Licence text: http://creativecommons.org/licenses/by-sa/3.0/

2. Open Targets Platform, https://platform-docs.opentargets.org/licence

   "Open Targets Platform is marked with CC0 1.0. This dedicates the data to the public
   domain, allowing downstream users to consume the data without restriction."

   "Please note that all data sources listed in the table, including the ones labeled
   with 'commercial use for Open Targets', have agreed for their data to be used
   without restriction by all Open Targets users."

   In the table "Data sources licensing" on the same page, the row for ChEMBL reads
   "CC BY-SA 3.0" and the row for Probes and Drugs reads "CC-BY 4.0".

3. Open Targets Platform, https://platform-docs.opentargets.org/drug
   table "Drug annotation data sources":

   Molecule information and drug warnings: ChEMBL.
   Mechanisms of action: "ChEMBL (`manual`) and electronic mechanisms of action
   inferred from trial registrations and the literature (`electronic`)".

4. Open Targets Platform, https://platform-docs.opentargets.org/drug/clinical-report

   "We currently integrate seven source families." The seven listed are
   ClinicalTrials.gov via AACT, ChEMBL curated indications, ChEMBL drug warnings,
   Therapeutic Target Database (TTD), EMA Human Medicines, PMDA approvals, Drugs@FDA.

How to read this (an engineer's reading of licence text, NOT legal advice)
--------------------------------------------------------------------------

* The two publishers do not say the same thing. Open Targets marks its whole release
  CC0 and says its sources agreed to unrestricted use by Open Targets users; the same
  page lists ChEMBL as CC BY-SA 3.0, and ChEMBL itself states CC BY-SA 3.0. This
  project takes the stricter statement and treats everything here as share-alike.
* The layer is not purely ChEMBL. The clinical stage and indication tables are built by
  Open Targets from seven source families of which ChEMBL is one; "electronic"
  mechanisms of action are inferred by Open Targets, not curated by ChEMBL; chemical
  probes come from the Probes & Drugs portal (listed by Open Targets as CC-BY 4.0,
  attribution without share-alike; not verified on the portal's own site). Rows cannot
  be cleanly separated by origin because every row is keyed by a ChEMBL drug id and
  name, so the whole directory carries the strictest licence found.
* The Therapeutic Target Database is named as a source of clinical reports but has no
  row in Open Targets' licence table as accessed on the date above. Its terms were not
  verified for this project.
* ClinicalTrials.gov, EMA and PMDA terms are listed by Open Targets as permitting reuse
  (with acknowledgement for EMA; "Public Data License 1.0" for PMDA).

Attribution
-----------
ChEMBL (EMBL-EBI), https://www.ebi.ac.uk/chembl/, CC BY-SA 3.0, via Open Targets
Platform release {release}, https://platform.opentargets.org/.
Chemical probes: Probes & Drugs portal, https://www.probes-drugs.org/home/, via Open
Targets Platform release {release}.

Files
-----
gene_drug.parquet           one row per (gene, drug)
gene_pharmacology.parquet   one row per gene with a drug or a chemical probe
pharmacology_report.json    counts, matched hair-loss indications, sanity checks
LICENSE_NOTE.txt            this file
(The tractability stage writes its own share-alike tables here, described in
LICENSE_NOTE_tractability.txt.)
"""


# --------------------------------------------------------------------------------------
# Entry point
# --------------------------------------------------------------------------------------


def _assert_out_dir(path: Path) -> None:
    """Refuse to write the share-alike layer anywhere near the CC0 evidence tables."""
    resolved = path.resolve()
    forbidden = (config.DATA_DIR / "evidence").resolve()
    if resolved == forbidden or forbidden in resolved.parents:
        raise PharmacologyError(f"refusing to write ChEMBL-derived tables under {forbidden}")
    for other in (config.NORMALIZED_DIR, config.LOCI_DIR):
        if other.resolve() == resolved or other.resolve() in resolved.parents:
            raise PharmacologyError(f"refusing to write ChEMBL-derived tables under {other}")


def build(inputs: dict[str, pl.DataFrame], genes: pl.DataFrame) -> tuple[dict, dict]:
    """Pure function from input frames to ``({table name: frame}, report)``."""
    drugs = build_drugs(inputs["molecule"], inputs["indication"])
    hair, hair_report = classify_hair_indications(inputs["indication"], inputs["disease"])
    gene_drug, gd_report = build_gene_drug(
        drugs, inputs["mechanism"], inputs["clinical_target"], hair, genes
    )
    gene_probes, probe_report = build_gene_probes(inputs["probe"], genes)
    gene_pharm = build_gene_pharmacology(gene_drug, gene_probes, genes)

    targeted = set(gene_drug["drug_id"].to_list())
    untargeted = (
        hair.filter(~pl.col("drugId").is_in(list(targeted)))
        .join(drugs.select("drug_id", "drug_name"), left_on="drugId", right_on="drug_id")
        .sort("drug_name", "disease_id")
    )
    hair_report["n_hair_indication_drugs_with_gene_target"] = hair.filter(
        pl.col("drugId").is_in(list(targeted))
    )["drugId"].n_unique()
    hair_report["hair_indication_drugs_without_target"] = [
        {"drug_id": r["drugId"], "drug_name": r["drug_name"], "disease_name": r["disease_name"],
         "category": r["category"], "stage": r["stage"]}
        for r in untargeted.to_dicts()
    ]  # fmt: skip
    aga_rows = (
        hair.filter(pl.col("category") == "aga")
        .join(drugs.select("drug_id", "drug_name"), left_on="drugId", right_on="drug_id")
        .join(
            gene_drug.group_by("drug_id").agg(pl.col("symbol").sort().alias("symbols")),
            left_on="drugId",
            right_on="drug_id",
            how="left",
        )
        .sort("drug_name")
    )
    hair_report["androgenetic_alopecia_drugs"] = [
        {"drug_id": r["drugId"], "drug_name": r["drug_name"], "stage": r["stage"],
         "target_symbols": r["symbols"] or []}
        for r in aga_rows.to_dicts()
    ]  # fmt: skip

    checks = sanity_checks(gene_drug, drugs)
    stage_mismatch = drugs.filter(
        pl.col("max_indication_stage").is_not_null()
        & (pl.col("max_indication_stage") != pl.col("max_stage"))
    )
    report = {
        "release": config.OPEN_TARGETS_RELEASE,
        "licence": "CC BY-SA 3.0 (ChEMBL-derived, share-alike); see LICENSE_NOTE.txt",
        "n_drugs_in_molecule_table": drugs.height,
        "n_drugs_approved": drugs.filter(pl.col("is_approved")).height,
        "n_child_drugs": drugs.filter(pl.col("parent_drug_id").is_not_null()).height,
        # A salt form whose parent molecule is not itself in the table. Kept as is: the
        # parent id is still a valid grouping key for n_parent_drugs.
        "n_child_drugs_whose_parent_is_not_in_molecule_table": drugs.filter(
            pl.col("parent_drug_id").is_not_null()
            & ~pl.col("parent_drug_id").is_in(drugs["drug_id"].implode())
        ).height,
        "n_drugs_with_any_indication": drugs.filter(pl.col("n_indications") > 0).height,
        "n_drugs_where_indication_max_stage_differs_from_drug_max_stage": stage_mismatch.height,
        "gene_drug": gd_report,
        "probes": probe_report,
        "gene_pharmacology": {
            "n_genes": gene_pharm.height,
            "n_genes_with_drug": gene_pharm.filter(pl.col("n_drugs") > 0).height,
            "n_genes_with_approved_drug": gene_pharm.filter(pl.col("n_approved") > 0).height,
            "n_genes_with_probe_but_no_drug": gene_pharm.filter(
                (pl.col("n_drugs") == 0) & pl.col("has_chemical_probe")
            ).height,
            "n_genes_with_alopecia_drug": gene_pharm.filter(pl.col("n_alopecia_drugs") > 0).height,
            "n_genes_with_aga_drug": gene_pharm.filter(pl.col("n_aga_drugs") > 0).height,
            "genes_by_max_stage": {
                r["max_stage"] or "none (probe only)": r["len"]
                for r in gene_pharm.group_by("max_stage", "max_stage_rank")
                .len()
                .sort("max_stage_rank", descending=True, nulls_last=True)
                .to_dicts()
            },
        },
        "hair_indications": hair_report,
        "sanity_checks": checks,
    }
    return {"gene_drug": gene_drug, "gene_pharmacology": gene_pharm}, report


def run(log=print) -> dict:
    """Rebuild every file in ``data/evidence_chembl/`` from the checksummed S3 sources.

    Reads the five drug tables and the disease index through the manifest (checksums
    verified), builds both tables, runs the sanity checks, and writes the Parquet files,
    the JSON report and the licence note. Raises instead of writing if any check fails.
    """
    # Imported here so the pure builders and their tests need neither S3 nor the manifest.
    from aga.manifest import load_lock
    from aga.normalize import entries_for, read_parquet_source

    _assert_out_dir(OUT_DIR)
    lock = load_lock()
    columns = {name: list(schema) for name, schema in INPUT_SCHEMAS.items()}
    inputs: dict[str, pl.DataFrame] = {}
    sources = {}
    for name, source_id in SOURCE_IDS.items():
        entries = entries_for(source_id, lock)
        releases = {e.version for e in entries}
        if not all(config.OPEN_TARGETS_RELEASE in v for v in releases):
            raise PharmacologyError(
                f"{source_id}: not release {config.OPEN_TARGETS_RELEASE}: {releases}"
            )
        inputs[name] = read_parquet_source(source_id, lock, columns=columns[name])
        sources[source_id] = {
            "n_files": len(entries),
            "rows": inputs[name].height,
            "version": sorted(releases),
            "license": sorted({e.license for e in entries}),
            "access_date": sorted({e.access_date for e in entries}),
            "sha256": sorted(e.sha256 for e in entries),
        }
        log(f"read {source_id}: {inputs[name].height:,} rows from {len(entries)} file(s)")

    genes = pl.read_parquet(config.NORMALIZED_DIR / "genes" / "genes.parquet")
    tables, report = build(inputs, genes)
    report["sources"] = sources

    failed = report["sanity_checks"]["failed"]
    if failed:
        raise PharmacologyError(f"sanity checks failed, nothing written: {failed}")

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    outputs = {}
    for name, df in tables.items():
        path = OUT_DIR / f"{name}.parquet"
        df.write_parquet(path, compression="zstd")
        outputs[path.name] = {"rows": df.height, "columns": df.columns}
        log(f"wrote {path.relative_to(config.REPO_ROOT)}: {df.height:,} rows")
    report["outputs"] = outputs
    (OUT_DIR / "LICENSE_NOTE.txt").write_text(
        LICENSE_NOTE.format(release=config.OPEN_TARGETS_RELEASE)
    )
    (OUT_DIR / "pharmacology_report.json").write_text(json.dumps(report, indent=2) + "\n")

    gd, gp = report["gene_drug"], report["gene_pharmacology"]
    log(
        f"{gd['n_gene_drug_rows']:,} gene-drug pairs; {gp['n_genes_with_drug']:,} genes with a "
        f"drug ({gp['n_genes_with_approved_drug']:,} with an approved one); "
        f"{gp['n_genes_with_probe_but_no_drug']:,} genes with a probe only"
    )
    log(
        f"dropped: {gd['n_mechanism_rows_without_gene_target']:,} mechanism rows with no "
        f"human gene target ({gd['n_drugs_with_mechanism_but_no_gene_target']:,} drugs left "
        f"with no gene); unknown gene ids: {gd['n_target_gene_ids_not_in_gene_index']}"
    )
    log("reminder: a drug existing is not evidence that it regrows hair,")
    log("          and says nothing about which direction of effect would help")
    return report
