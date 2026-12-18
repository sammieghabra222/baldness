"""Per-gene tractability, one answer per kind of drug (modality).

What it does: for every gene, reports how much precedent or supporting evidence exists
that a drug of a given kind could be made against the gene's protein. Four kinds are
reported, each on its own and never merged into one number:

* small molecule (a pill-sized chemical that fits into a pocket of the protein)
* antibody / biologic (a large protein drug; it cannot enter cells, so the target must
  be on the cell surface or secreted)
* targeted protein degrader, PROTAC (a small molecule that tags the protein for
  destruction by the cell's own disposal machinery)
* RNA therapeutics (siRNA / antisense, which stop the protein being made)

The first three come from Open Targets' tractability table, which gives a list of yes/no
"buckets" per gene and modality (for example "Approved Drug", "High-Quality Pocket").
Open Targets also has a fourth modality, "other clinical": a drug that is neither a
small molecule nor an antibody has reached trials. It is kept as its own column.

For RNA therapeutics Open Targets has NO assessment, so none is invented here. Every
gene gets ``rna_category = "not_assessed_by_open_targets"``. What can be said is general
and is not a per-gene score: siRNA and antisense act on the messenger RNA, so they do
not depend on the protein's shape, pockets or location, and in principle any transcribed
gene can be addressed. The limit is delivery: getting the oligonucleotide into the right
cells. Liver delivery is solved; delivery to hair follicle cells is not established, and
nothing in these tables measures it.

Why: a gene with strong genetic evidence is only useful as a target if some kind of drug
can plausibly reach and modulate its product.

What "tractable" does and does not mean:

* It is a statement about chemistry and precedent. It says nothing about whether
  modulating the target would regrow hair (that is the genetic and regrowth axes).
* It says nothing about direction. A target with an approved inhibitor may need an
  activator for hair, and activators are usually much harder to make. Genetics often
  cannot tell which direction is wanted.
* "Approved drug" means approved for something, for any disease, by any route. It does
  not mean a drug that reaches the scalp or is safe for a cosmetic indication.

How the per-gene category is chosen: each modality's buckets are kept in the order Open
Targets lists them (strongest precedent first). A gene's category is the first bucket in
that order that is true. ``no_evidence`` means the gene was assessed and every bucket was
false; ``not_assessed`` means the gene is not in the tractability table at all (almost
every non-protein-coding gene).

TWO VIEWS, TWO DIRECTORIES (decisions D003, D010). Open Targets computes many of these
buckets FROM share-alike sources (ChEMBL, DrugEBIlity and the Human Protein Atlas, all
CC BY-SA 3.0) or from sources whose terms this project could not confirm. So the module
writes the answer twice:

* ``data/evidence/gene_tractability.parquet`` (+ ``_long``, + ``tractability_report.json``)
  is the "CC0 view". It is built ONLY from buckets, columns and safety sources whose
  origin is permissive. It contains no clinical precedent at all, because every clinical
  bucket comes from ChEMBL. Its "nothing found" category is spelled
  ``no_evidence_in_cc0_view`` on purpose: it does NOT mean nothing is known, only that
  nothing permissively licensed is true. A gene with an approved drug can carry it.
* ``data/evidence_chembl/gene_tractability_chembl.parquet`` (+ ``_long``, + report, +
  ``LICENSE_NOTE_tractability.txt``) is the "with share-alike" view: every bucket and
  every column, with the same ``gene_id`` key and the same modality column names, so a
  display layer can show the two side by side. It is the complete picture and the one a
  scientist should read; it must not be copied into ``data/evidence/`` or a distributed
  ranking.

``assert_cc0_clean`` runs before anything is written and fails the build if a
share-alike column, bucket, category, tier or safety source reaches the CC0 view.

How it can mislead:

* The category is the single best bucket. A gene whose only true bucket is weak (for
  example "ubiquitination site in a database", true for more than half of all assessed
  genes) still gets a category that is not ``no_evidence``. Use the ``*_tier`` column
  and the list of true buckets, not just whether the category is empty.
* The lower buckets are predictions or annotations (a predicted pocket, a predicted
  membrane location, membership of a protein family that has been drugged before).
  They are not evidence that anyone has made a working molecule.
* Absence of evidence is not evidence of absence, and the reverse. Well-studied
  proteins have more structures, more ligands and more trials because they were
  studied, not because they are intrinsically easier.
* Clinical-precedent buckets do not say what the drug was for, whether it worked, or
  whether it was withdrawn for safety.
* Safety events are a curated list of things reported when a target is perturbed. A
  long list mostly marks a well-studied target; an empty list is not a clean bill of
  health. Many ToxCast "events" are assay readouts, not adverse effects.

Licence note: Open Targets marks its platform data CC0, and these four tables are read
from it. The origin of every bucket, column and safety source, the layer it was assigned
to and the reason are in ``ORIGIN_LICENCE``, ``COLUMN_LICENCE`` and
``SAFETY_DATASOURCES`` below. The rule applied: a value stays in the CC0 view only if
every source the Open Targets documentation names for it is listed in Open Targets'
licence table with a licence that is not share-alike, or its permissive licence was read
on the publisher's own page. Anything from a share-alike source, from a source absent
from that table whose terms could not be confirmed, or whose origin the documentation
leaves ambiguous, goes to the share-alike layer. This is an engineer's reading of
licence text, not legal advice. "CC0 view" is a project label: some of what it keeps is
CC BY 4.0 (UniProt, Gene Ontology, Ensembl, MGI), which requires attribution.

Bucket definitions are from https://platform-docs.opentargets.org/target/tractability,
prioritisation field definitions from
https://platform-docs.opentargets.org/web-interface/analysis-tools/target-prioritisation,
safety sources from https://platform-docs.opentargets.org/target/safety and source
licences from https://platform-docs.opentargets.org/licence (all read 2026-12-18).
"""

from __future__ import annotations

import json
from dataclasses import dataclass

import polars as pl

from aga import config, geneids

#: CC0 view. Nothing of share-alike or unconfirmed origin may be written here.
EVIDENCE_DIR = config.DATA_DIR / "evidence"
#: Share-alike layer (same directory the pharmacology stage writes to).
SHARE_ALIKE_DIR = config.DATA_DIR / "evidence_chembl"
DOCS_ACCESS_DATE = "2026-12-18"
GENES_PATH = config.NORMALIZED_DIR / "genes" / "genes.parquet"

SOURCE_TRACTABILITY = "opentargets_target_tractability"
SOURCE_PRIORITISATION = "opentargets_target_prioritisation"
SOURCE_SAFETY = "opentargets_target_safety_event"
SOURCE_TARGET = "opentargets_target"

EXAMPLE_SYMBOLS = (
    "AR",
    "SRD5A2",
    "WNT10A",
    "FGF5",
    "DKK2",
    "TWIST1",
    "IRF4",
    "EBF1",
    "RSPO2",
    "LGR4",
    "EDA2R",
    "PRLR",
    "PTGDR2",
)


class TractabilityError(ValueError):
    pass


# --------------------------------------------------------------------------------------
# Vocabulary
# --------------------------------------------------------------------------------------

#: Open Targets modality code -> (our readable name, column prefix in the wide table).
MODALITIES = {
    "SM": ("small_molecule", "sm"),
    "AB": ("antibody", "ab"),
    "PR": ("protac", "protac"),
    "OC": ("other_clinical", "other_clinical"),
}

NO_EVIDENCE = "no_evidence"
NOT_ASSESSED = "not_assessed"
RNA_CATEGORY = "not_assessed_by_open_targets"
#: CC0 view only. Deliberately not "no_evidence": the gene may have true buckets (even an
#: approved drug) that are withheld from this view because their origin is share-alike.
NO_EVIDENCE_CC0 = "no_evidence_in_cc0_view"
#: CC0 view only: every bucket of this modality is share-alike, so the view says nothing.
NOT_AVAILABLE_CC0 = "not_available_in_cc0_view"

TIER_CLINICAL = "clinical_precedent"
TIER_DIRECT = "direct_evidence"
TIER_INDIRECT = "indirect_or_predicted"
TIER_NONE = "none"
TIER_NONE_CC0 = "none_in_cc0_view"
#: Best first. Tiers are a coarse grouping of the categories, the same for every modality.
TIER_ORDER = (TIER_CLINICAL, TIER_DIRECT, TIER_INDIRECT, TIER_NONE, NOT_ASSESSED)
#: Tiers that can occur in the CC0 view. There is no clinical tier: it is ChEMBL-derived.
TIER_ORDER_CC0 = (TIER_DIRECT, TIER_INDIRECT, TIER_NONE_CC0, NOT_AVAILABLE_CC0, NOT_ASSESSED)

TIER_EXPLANATIONS = {
    TIER_CLINICAL: (
        "A drug of this kind acting on this target has been tested in people (phase 1 or "
        "later) or approved, for any disease. The strongest sign that this kind of drug "
        "can be made. Says nothing about hair, direction of effect or scalp delivery."
    ),
    TIER_DIRECT: (
        "No drug of this kind in trials, but there is experimental evidence that such a "
        "molecule engages the target: a crystal structure with a small molecule bound, "
        "good quality published ligands, or published degrader work."
    ),
    TIER_INDIRECT: (
        "Only predictions or annotations: a predicted pocket, a protein family that has "
        "been drugged before, a predicted or annotated cell-surface / secreted location, "
        "or features a degrader would need. Nobody is known to have made a molecule."
    ),
    TIER_NONE: "The gene was assessed and every bucket for this modality was false.",
    NOT_ASSESSED: (
        "The gene is not in the Open Targets tractability table (nearly all genes that "
        "do not code for a protein). No statement is made."
    ),
}
#: The CC0 view cannot use the wording above: it does not know whether a drug is in trials.
TIER_EXPLANATIONS_CC0 = {
    TIER_DIRECT: (
        "Among the permissively licensed buckets there is experimental evidence that a "
        "molecule of this kind engages the target: a crystal structure with a small "
        "molecule bound, or published degrader work. This view cannot say whether a "
        "drug has reached trials; that information is share-alike and withheld."
    ),
    TIER_INDIRECT: (
        "Among the permissively licensed buckets only annotations are true: a recorded "
        "cell-surface / secreted location, or features a degrader would need. Stronger "
        "evidence may exist in the share-alike view."
    ),
    TIER_NONE_CC0: (
        "The gene was assessed and no permissively licensed bucket is true. NOT the same "
        "as no evidence: buckets withheld from this view (clinical precedent, ligands, "
        "predicted pockets, ...) may be true. See the share-alike view."
    ),
    NOT_AVAILABLE_CC0: (
        "Every bucket of this modality is of share-alike origin, so this view makes no "
        "statement about any gene."
    ),
    NOT_ASSESSED: TIER_EXPLANATIONS[NOT_ASSESSED],
}


@dataclass(frozen=True)
class OriginLicence:
    """Where a value comes from, which layer it is assigned to, and why."""

    share_alike: bool  # True = share-alike layer only (also used for "could not confirm")
    licence: str
    basis: str


_OT_TABLE = f"Open Targets licence table (read {DOCS_ACCESS_DATE})"
_OWN_PAGE = f"publisher's own page (read {DOCS_ACCESS_DATE})"

#: Bucket origin (the ``origin`` string of each ``Bucket``) -> licence assignment.
#: The origin is the source the Open Targets tractability page names for the bucket.
ORIGIN_LICENCE: dict[str, OriginLicence] = {
    "ChEMBL": OriginLicence(
        True,
        "CC BY-SA 3.0",
        f"The tractability page says these assessments are 'ingested from ChEMBL' or "
        f"gives ChEMBL as source; {_OT_TABLE} lists ChEMBL as CC BY-SA 3.0.",
    ),
    "Protein Data Bank": OriginLicence(
        False,
        "CC0 1.0",
        f"Source named as the Protein Data Bank. Not in the Open Targets licence table; "
        f"wwPDB usage policy, {_OWN_PAGE}: 'Data files contained in the PDB archive are "
        f"available under the CC0 1.0 Universal (CC0 1.0) Public Domain Dedication'.",
    ),
    "DrugEBIlity": OriginLicence(
        True,
        "CC BY-SA 3.0",
        f"Source named as DrugEBIlity, a ChEMBL-group resource. Its page "
        f"(chembl.github.io/drugebility-structure-based-component, {_OWN_PAGE}) says its "
        f"licensing is 'our standard Creative Commons - Attribution Share-Alike 3.0 "
        f"Unported license'.",
    ),
    "Finan et al. druggable genome": OriginLicence(
        True,
        "unconfirmed; partly ChEMBL-derived",
        "Source named as Finan et al. 2017 (PMID 28356508), a journal supplement with no "
        "entry in the Open Targets licence table. That druggable genome was itself "
        "assembled largely from ChEMBL drug-target and bioactivity records, so the "
        "origin is at least partly share-alike and cannot be separated. Treated as "
        "share-alike.",
    ),
    "UniProt": OriginLicence(
        False, "CC BY 4.0", f"Source named as UniProt; {_OT_TABLE} lists UniProt as CC-BY 4.0."
    ),
    "Gene Ontology": OriginLicence(
        False,
        "CC BY 4.0",
        f"Source named as Gene Ontology; {_OT_TABLE} lists Gene Ontology as CC-BY 4.0.",
    ),
    "UniProt (SignalP, TMHMM predictions)": OriginLicence(
        True,
        "unclear",
        "The page gives the source as 'Uniprot SigP, TMHMM' and links the TMHMM tool at "
        "DTU. It does not say whether the predictions are the annotations UniProt "
        "distributes (CC BY 4.0) or were produced by running the tool, and TMHMM has no "
        "entry in the Open Targets licence table. Origin unclear, so treated as "
        "share-alike.",
    ),
    "Human Protein Atlas": OriginLicence(
        True,
        "CC BY-SA 3.0",
        f"Source named as the Human Protein Atlas; {_OT_TABLE} lists it as CC BY-SA 3.0.",
    ),
    "Europe PMC (curated PROTAC publications)": OriginLicence(
        False,
        "mixed publication licences, none share-alike listed",
        f"Source named as Europe PMC: whether a target is mentioned in a hand-curated set "
        f"of PROTAC papers. {_OT_TABLE} lists Europe PMC as 'CC-BY, CC-BY-NC or CC0 "
        f"license or open access (depending on publication licenses)'. No share-alike "
        f"term is listed, and the bucket is a yes/no fact about a mention, not text from "
        f"the papers, so it is kept. A lawyer may read the CC-BY-NC part differently.",
    ),
    "PhosphoSitePlus, mUbiSiDa, Kim et al. 2011": OriginLicence(
        True,
        "unconfirmed",
        "Sources named as PhosphoSitePlus, mUbiSiDa and Kim et al. 2011. None is in the "
        "Open Targets licence table, and the PhosphoSitePlus terms could not be read "
        "(its site refused automated access on the access date). Treated as share-alike. "
        "If PhosphoSitePlus turns out to be non-commercial, D003 would exclude this "
        "bucket from the project altogether: an owner decision.",
    ),
    "Mathieson et al. 2018": OriginLicence(
        False,
        "CC BY 4.0",
        f"Source named as Mathieson et al. 2018 (Nat Commun 9:689). The article, "
        f"{_OWN_PAGE}, is 'licensed under a Creative Commons Attribution 4.0 "
        f"International License'.",
    ),
}


@dataclass(frozen=True)
class Bucket:
    """One Open Targets tractability bucket and how this project names it."""

    modality: str  # Open Targets code: SM, AB, PR, OC
    bucket: str  # bucket name exactly as Open Targets provides it
    category: str  # readable name used in our tables
    tier: str
    origin: str  # where Open Targets says the underlying fact comes from; key of ORIGIN_LICENCE
    #: True = withheld from the CC0 view: the source is CC BY-SA, or its terms or the
    #: origin itself could not be confirmed. Must equal ORIGIN_LICENCE[origin].share_alike.
    share_alike_origin: bool
    explanation: str


def _clinical(modality: str, kind: str) -> list[Bucket]:
    return [
        Bucket(
            modality,
            "Approved Drug",
            "approved_drug",
            TIER_CLINICAL,
            "ChEMBL",
            True,
            f"A {kind} acting on this target is approved (phase 4), for any disease.",
        ),
        Bucket(
            modality,
            "Advanced Clinical",
            "phase2_or_3_trial",
            TIER_CLINICAL,
            "ChEMBL",
            True,
            f"A {kind} acting on this target has reached phase 2 or 3 trials, not approval.",
        ),
        Bucket(
            modality,
            "Phase 1 Clinical",
            "phase1_trial",
            TIER_CLINICAL,
            "ChEMBL",
            True,
            f"A {kind} acting on this target has reached phase 1 (first-in-human) only.",
        ),
    ]


#: Every bucket, per modality, in Open Targets' own order (strongest first). The order
#: is the ranking: a gene's category is the first true bucket. run() fails if the data
#: contains a bucket not listed here or lacks one that is.
LADDER: tuple[Bucket, ...] = (
    *_clinical("SM", "small molecule"),
    Bucket(
        "SM",
        "Structure with Ligand",
        "crystal_structure_with_ligand",
        TIER_DIRECT,
        "Protein Data Bank",
        False,
        "The protein's 3D structure has been solved with a small molecule bound to it.",
    ),
    Bucket(
        "SM",
        "High-Quality Ligand",
        "high_quality_ligand",
        TIER_DIRECT,
        "ChEMBL",
        True,
        "Published small molecules bind it and look drug-like (Open Targets: PFI <= 7, "
        "SMART hits <= 2, at least 2 chemical scaffolds).",
    ),
    Bucket(
        "SM",
        "High-Quality Pocket",
        "high_quality_pocket",
        TIER_INDIRECT,
        "DrugEBIlity",
        True,
        "A computer prediction finds a pocket well suited to a small molecule "
        "(DrugEBIlity score >= 0.7). A prediction, not a measurement.",
    ),
    Bucket(
        "SM",
        "Med-Quality Pocket",
        "medium_quality_pocket",
        TIER_INDIRECT,
        "DrugEBIlity",
        True,
        "A computer prediction finds a mediocre pocket (DrugEBIlity score between 0 and 0.7).",
    ),
    Bucket(
        "SM",
        "Druggable Family",
        "druggable_family",
        TIER_INDIRECT,
        "Finan et al. druggable genome",
        True,
        "The protein belongs to a family other members of which have been drugged. "
        "Guilt by association; says nothing about this protein itself.",
    ),
    *_clinical("AB", "antibody"),
    Bucket(
        "AB",
        "UniProt loc high conf",
        "location_uniprot_high_confidence",
        TIER_INDIRECT,
        "UniProt",
        False,
        "UniProt records, with high confidence, that the protein is on the cell surface "
        "or outside the cell, where an antibody can reach it.",
    ),
    Bucket(
        "AB",
        "GO CC high conf",
        "location_gene_ontology_high_confidence",
        TIER_INDIRECT,
        "Gene Ontology",
        False,
        "Gene Ontology records the same accessible location with high confidence.",
    ),
    Bucket(
        "AB",
        "UniProt loc med conf",
        "location_uniprot_medium_confidence",
        TIER_INDIRECT,
        "UniProt",
        False,
        "UniProt records an accessible location with medium confidence.",
    ),
    Bucket(
        "AB",
        "UniProt SigP or TMHMM",
        "predicted_signal_peptide_or_transmembrane",
        TIER_INDIRECT,
        "UniProt (SignalP, TMHMM predictions)",
        True,
        "Sequence-based prediction of a signal peptide or membrane-spanning region, not "
        "destined for an internal organelle. A prediction from sequence alone.",
    ),
    Bucket(
        "AB",
        "GO CC med conf",
        "location_gene_ontology_medium_confidence",
        TIER_INDIRECT,
        "Gene Ontology",
        False,
        "Gene Ontology records an accessible location with medium confidence.",
    ),
    Bucket(
        "AB",
        "Human Protein Atlas loc",
        "location_human_protein_atlas_plasma_membrane",
        TIER_INDIRECT,
        "Human Protein Atlas",
        True,
        "Human Protein Atlas imaging places the protein at the plasma membrane.",
    ),
    *_clinical("PR", "degrader (PROTAC)"),
    Bucket(
        "PR",
        "Literature",
        "published_degrader_literature",
        TIER_DIRECT,
        "Europe PMC (curated PROTAC publications)",
        False,
        "The target is mentioned in a manually curated set of PROTAC publications.",
    ),
    Bucket(
        "PR",
        "UniProt Ubiquitination",
        "ubiquitination_site_uniprot",
        TIER_INDIRECT,
        "UniProt",
        False,
        "UniProt records that the protein gets ubiquitin-tagged, the mark a degrader "
        "relies on. Necessary background, far from sufficient.",
    ),
    Bucket(
        "PR",
        "Database Ubiquitination",
        "ubiquitination_site_database",
        TIER_INDIRECT,
        "PhosphoSitePlus, mUbiSiDa, Kim et al. 2011",
        True,
        "A ubiquitination site is reported in a large proteomics database. True for most "
        "assessed proteins, so on its own it distinguishes almost nothing.",
    ),
    Bucket(
        "PR",
        "Half-life Data",
        "protein_half_life_measured",
        TIER_INDIRECT,
        "Mathieson et al. 2018",
        False,
        "The protein's turnover rate has been measured. This says data exists, not that "
        "the half-life is favourable.",
    ),
    Bucket(
        "PR",
        "Small Molecule Binder",
        "small_molecule_binder",
        TIER_INDIRECT,
        "ChEMBL",
        True,
        "A small molecule is reported to bind it (activity of 10 micromolar or better). "
        "A degrader needs such a binder as its handle.",
    ),
    *_clinical("OC", "drug that is neither a small molecule nor an antibody"),
)

EXPECTED_BUCKETS = {(b.modality, b.bucket) for b in LADDER}
#: Open Targets bucket names by layer. A name is never in both: the clinical buckets
#: share names across modalities and are share-alike in all of them.
SHARE_ALIKE_BUCKETS = frozenset(b.bucket for b in LADDER if b.share_alike_origin)
OPEN_BUCKETS = frozenset(b.bucket for b in LADDER if not b.share_alike_origin)
SHARE_ALIKE_CATEGORIES = frozenset(b.category for b in LADDER if b.share_alike_origin)
OPEN_CATEGORIES = frozenset(b.category for b in LADDER if not b.share_alike_origin)

NONE_EXPLANATIONS = {
    NO_EVIDENCE: "Assessed by Open Targets; every bucket for this modality was false.",
    NOT_ASSESSED: TIER_EXPLANATIONS[NOT_ASSESSED],
}

RNA_NOTE = (
    "Open Targets has no tractability assessment for RNA therapeutics (siRNA, antisense), "
    "so no per-gene category is derived. General facts only: these drugs act on the "
    "messenger RNA, so they do not depend on protein structure, pockets or location and "
    "can in principle address any transcribed gene, including ones no small molecule or "
    "antibody can reach. They can only lower a gene's output (antisense can also alter "
    "splicing); they cannot make a normal gene more active. The limiting factor is "
    "delivery into the right cells: liver delivery is established, delivery to hair "
    "follicle cells is not, and nothing in these tables measures it. An oligonucleotide "
    "drug that reached trials would appear under 'other clinical', which lumps together "
    "every modality that is not a small molecule or an antibody and cannot be split here."
)


def ladder_frame() -> pl.DataFrame:
    """The bucket vocabulary as a table, with ``rank`` (1 = strongest) per modality."""
    rows, seen = [], {}
    for b in LADDER:
        seen[b.modality] = seen.get(b.modality, 0) + 1
        name, prefix = MODALITIES[b.modality]
        rows.append(
            {
                "modality_code": b.modality,
                "modality": name,
                "prefix": prefix,
                "bucket": b.bucket,
                "category": b.category,
                "rank": seen[b.modality],
                "tier": b.tier,
                "origin": b.origin,
                "share_alike_origin": b.share_alike_origin,
                "explanation": b.explanation,
            }
        )
    out = pl.DataFrame(rows, schema_overrides={"rank": pl.Int8})
    if out.select("modality_code", "bucket").is_duplicated().any():
        raise TractabilityError("LADDER lists a bucket twice")
    if out.select("modality_code", "category").is_duplicated().any():
        raise TractabilityError("LADDER reuses a category name within a modality")
    for b in LADDER:
        if b.origin not in ORIGIN_LICENCE:
            raise TractabilityError(f"bucket {b.bucket!r}: origin {b.origin!r} has no licence entry")
        if ORIGIN_LICENCE[b.origin].share_alike != b.share_alike_origin:
            raise TractabilityError(
                f"bucket {b.bucket!r}: share_alike_origin disagrees with ORIGIN_LICENCE"
            )
    if SHARE_ALIKE_BUCKETS & OPEN_BUCKETS or SHARE_ALIKE_CATEGORIES & OPEN_CATEGORIES:
        raise TractabilityError("a bucket or category name is in both licence layers")
    return out


def has_open_bucket(modality_code: str) -> bool:
    """Whether the CC0 view can say anything about this modality."""
    return any(b.modality == modality_code and not b.share_alike_origin for b in LADDER)


def none_rank(modality_code: str) -> int:
    """Rank given to ``no_evidence``: one worse than the modality's weakest bucket."""
    return sum(1 for b in LADDER if b.modality == modality_code) + 1


# --------------------------------------------------------------------------------------
# Schema checks
# --------------------------------------------------------------------------------------

TRACTABILITY_SCHEMA = {
    "targetId": pl.String,
    "modality": pl.String,
    "category": pl.String,
    "value": pl.Boolean,
}

#: Prioritisation columns we read and their expected types. Anything else in the file is
#: listed in the report as unexpected rather than silently ignored.
PRIORITISATION_SCHEMA = {
    "targetId": pl.String,
    "isInMembrane": pl.Int32,
    "isSecreted": pl.Int32,
    "hasSafetyEvent": pl.Int32,
    "hasPocket": pl.Int32,
    "hasLigand": pl.Int32,
    "hasSmallMoleculeBinder": pl.Int32,
    "geneticConstraint": pl.Float64,
    "paralogMaxIdentityPercentage": pl.Float64,
    "mouseOrthologMaxIdentityPercentage": pl.Float64,
    "isCancerDriverGene": pl.Int32,
    "mouseKOScore": pl.Float64,
    "hasHighQualityChemicalProbes": pl.Int32,
    "maxClinicalStage": pl.Float64,
    "tissueSpecificity": pl.Float64,
    "tissueDistribution": pl.Float64,
    "celltypeSpecificity": pl.Float64,
    "celltypeDistribution": pl.Float64,
}

#: Prioritisation fields kept in the wide table: source column -> (our column, meaning).
#: Meanings are Open Targets' definitions (page cited in the module docstring).
PRIORITISATION_KEPT = {
    "isInMembrane": (
        "is_membrane",
        "True if UniProt / Human Protein Atlas place the protein in the cell (plasma) "
        "membrane, false if located elsewhere, null if no location data. Relevant to "
        "antibodies, which can only reach surface or secreted proteins. Note it does "
        "not say which side of the membrane the protein is exposed on.",
    ),
    "isSecreted": (
        "is_secreted",
        "True if the protein is secreted or predicted to be secreted, false if not, null "
        "if no location data. A secreted protein can be neutralised by an antibody, or "
        "supplied as a biologic.",
    ),
    "hasSafetyEvent": (
        "has_safety_event",
        "True if Open Targets has at least one curated safety event for the target, "
        "null if none is recorded (never false: absence of a record is not safety).",
    ),
    "geneticConstraint": (
        "genetic_constraint",
        "gnomAD intolerance to loss-of-function variants, rescaled by Open Targets to "
        "-1 (least tolerant: people almost never carry a broken copy, so strong "
        "inhibition may be harmful) .. +1 (most tolerant). A property of the general "
        "population, not of hair.",
    ),
    "mouseKOScore": (
        "mouse_ko_score",
        "Severity of what happens to knockout mice (Mouse Genome Informatics), 0 (mild "
        "or normal) .. -1 (many severe phenotypes). Null if no knockout data. Skin and "
        "coat (integument) phenotypes are weighted as mild, so a hair phenotype does not "
        "make this score worse.",
    ),
    "paralogMaxIdentityPercentage": (
        "paralog_identity_score",
        "0 if no other human gene is at least 60% identical, falling towards -1 as the "
        "closest relative approaches identical. Close relatives make a selective drug "
        "harder. Open Targets' rescaled score, not a percentage, despite the source name.",
    ),
    "mouseOrthologMaxIdentityPercentage": (
        "mouse_ortholog_identity_score",
        "0 if no mouse gene is at least 80% identical, rising linearly to 1 at 100%. "
        "Higher means mouse experiments are more likely to carry over. A rescaled score, "
        "not a percentage.",
    ),
    "hasHighQualityChemicalProbes": (
        "has_high_quality_chemical_probe",
        "True if a well characterised research compound for the target is listed "
        "(Probes & Drugs), false if assessed with none, null if no information. A probe "
        "is a laboratory tool, not a drug.",
    ),
    "maxClinicalStage": (
        "max_clinical_stage_score",
        "Furthest clinical stage reached by any drug of any kind for the target, as Open "
        "Targets' 0.01..1.0 score: 1.0 = approved / phase 4 / withdrawn, 0.01 = "
        "preclinical or unknown. The meaning of each intermediate value is not given on "
        "the documentation page, so values are stored as provided and not decoded. Null "
        "if no drug is recorded. Withdrawn drugs also score 1.0.",
    ),
    "tissueSpecificity": (
        "tissue_specificity",
        "How specific expression is to some tissue (GTEx): 1 = among the most specific "
        "genes of a tissue, -1 = not specific to any tissue. It does not say WHICH "
        "tissue, so it is not evidence of expression in skin or hair follicle.",
    ),
    "tissueDistribution": (
        "tissue_distribution",
        "How widely the gene is expressed across tissues (GTEx): -1 = in every tissue "
        "(a drug acting everywhere has more scope for side effects), towards 1 = in few "
        "or none.",
    ),
    "celltypeSpecificity": (
        "celltype_specificity",
        "Same idea as tissue_specificity, across cell types (Tabula Sapiens).",
    ),
    "celltypeDistribution": (
        "celltype_distribution",
        "Same idea as tissue_distribution, across cell types (Tabula Sapiens).",
    ),
}

#: Prioritisation fields deliberately not kept, and why.
PRIORITISATION_DROPPED = {
    "hasPocket": "duplicates the small molecule 'High-Quality Pocket' bucket (checked equal)",
    "hasLigand": "duplicates the small molecule 'High-Quality Ligand' bucket (checked equal)",
    "hasSmallMoleculeBinder": (
        "duplicates the PROTAC 'Small Molecule Binder' bucket (checked equal)"
    ),
    "isCancerDriverGene": (
        "derived from the COSMIC Cancer Gene Census, which the Open Targets licence page "
        "lists as licensed for commercial use 'for Open Targets', not as open data; "
        "excluded under D003 until the owner decides otherwise"
    ),
}

#: (prioritisation column, tractability modality, bucket) pairs that must agree exactly.
PRIORITISATION_CROSSCHECKS = (
    ("hasPocket", "SM", "High-Quality Pocket"),
    ("hasLigand", "SM", "High-Quality Ligand"),
    ("hasSmallMoleculeBinder", "PR", "Small Molecule Binder"),
)

SAFETY_REQUIRED = {
    "targetId": pl.String,
    "event": pl.String,
    "datasource": pl.String,
}
DIRECTION_INHIBITION = "Inhibition/Decrease/Downregulation"
DIRECTION_ACTIVATION = "Activation/Increase/Upregulation"


def _check_schema(df: pl.DataFrame, expected: dict, name: str, *, exact: bool) -> list[str]:
    """Fail on a missing or retyped column. Returns columns present but not expected."""
    for col, dtype in expected.items():
        if col not in df.columns:
            raise TractabilityError(f"{name}: column {col!r} is missing")
        if df.schema[col] != dtype:
            raise TractabilityError(f"{name}: column {col!r} is {df.schema[col]}, expected {dtype}")
    extra = [c for c in df.columns if c not in expected]
    if exact and extra:
        raise TractabilityError(f"{name}: unexpected columns {extra}")
    return extra


def unknown_gene_ids(ids: pl.Series, genes: pl.DataFrame) -> list[str]:
    """IDs that are null, malformed or absent from the gene index (sorted, unique)."""
    known = set(genes["gene_id"].to_list())
    return sorted({str(i) for i in ids.unique().to_list() if i is None or i not in known})


# --------------------------------------------------------------------------------------
# Long table
# --------------------------------------------------------------------------------------

LONG_COLUMNS = (
    "gene_id",
    "symbol",
    "modality",
    "modality_code",
    "bucket",
    "category",
    "rank",
    "tier",
    "value",
    "origin",
    "share_alike_origin",
)


def build_long(tractability: pl.DataFrame, genes: pl.DataFrame) -> pl.DataFrame:
    """One row per (gene, modality, bucket) with the boolean exactly as provided.

    Adds our readable names and the bucket's rank; changes no values and drops no rows.
    Fails if the source has a bucket we do not know, lacks one we expect, repeats a
    (gene, modality, bucket), has a null, or gives a gene an incomplete set of buckets.
    """
    _check_schema(tractability, TRACTABILITY_SCHEMA, SOURCE_TRACTABILITY, exact=True)
    nulls = sum(tractability.null_count().row(0))
    if nulls:
        raise TractabilityError(f"{SOURCE_TRACTABILITY}: {nulls} null cells")
    found = set(tractability.select("modality", "category").unique().iter_rows())
    if found != EXPECTED_BUCKETS:
        raise TractabilityError(
            f"{SOURCE_TRACTABILITY}: bucket vocabulary changed. "
            f"Unknown: {sorted(found - EXPECTED_BUCKETS)}. "
            f"Missing: {sorted(EXPECTED_BUCKETS - found)}"
        )
    if tractability.select("targetId", "modality", "category").is_duplicated().any():
        raise TractabilityError(f"{SOURCE_TRACTABILITY}: duplicate (gene, modality, bucket) rows")
    per_gene = tractability.group_by("targetId").len()
    incomplete = per_gene.filter(pl.col("len") != len(LADDER))
    if incomplete.height:
        raise TractabilityError(
            f"{SOURCE_TRACTABILITY}: {incomplete.height} genes lack the full set of "
            f"{len(LADDER)} buckets, e.g. {incomplete['targetId'].head(3).to_list()}"
        )
    geneids.assert_known_gene_ids(tractability["targetId"], genes, context=SOURCE_TRACTABILITY)

    vocab = ladder_frame().drop("prefix", "explanation")
    long = (
        tractability.rename(
            {"targetId": "gene_id", "modality": "modality_code", "category": "bucket"}
        )
        .join(vocab, on=["modality_code", "bucket"], how="left", validate="m:1")
        .join(genes.select("gene_id", "symbol"), on="gene_id", how="left", validate="m:1")
        .select(LONG_COLUMNS)
        .sort("gene_id", "modality_code", "rank")
    )
    if long.height != tractability.height:
        raise TractabilityError("long table row count differs from the source")
    if long["category"].null_count() or long["symbol"].null_count():
        raise TractabilityError("long table has an unmapped bucket or gene")
    return long


# --------------------------------------------------------------------------------------
# Roll-up: long -> one row per gene
# --------------------------------------------------------------------------------------


def rollup(long: pl.DataFrame, *, exclude_share_alike: bool = False) -> pl.DataFrame:
    """Collapse the long table to one row per gene: best category per modality.

    For each modality the result has ``<prefix>_category`` (the strongest true bucket,
    or ``no_evidence``), ``<prefix>_rank`` (1 = strongest; ``no_evidence`` is one past
    the weakest bucket), ``<prefix>_tier`` and ``<prefix>_buckets_true`` (every true
    bucket, source names, strongest first). Only genes present in ``long`` appear.

    ``exclude_share_alike=True`` ignores buckets whose underlying source is CC BY-SA
    (ChEMBL, Human Protein Atlas), which removes all clinical precedent. It exists so a
    table free of those sources can be made (decisions D010); it is not the default.
    """
    genes = long.select("gene_id").unique().sort("gene_id")
    out = genes
    for code, (_name, prefix) in MODALITIES.items():
        rows = long.filter(pl.col("modality_code") == code)
        present = rows.select("gene_id").unique()
        if present.height != genes.height:
            raise TractabilityError(f"modality {code}: rows missing for some genes")
        true_rows = rows.filter(pl.col("value"))
        if exclude_share_alike:
            true_rows = true_rows.filter(~pl.col("share_alike_origin"))
        best = (
            true_rows.sort("gene_id", "rank")
            .group_by("gene_id", maintain_order=True)
            .agg(
                pl.col("category").first().alias(f"{prefix}_category"),
                pl.col("rank").first().alias(f"{prefix}_rank"),
                pl.col("tier").first().alias(f"{prefix}_tier"),
                pl.col("bucket").alias(f"{prefix}_buckets_true"),
            )
        )
        out = out.join(best, on="gene_id", how="left", validate="1:1").with_columns(
            pl.col(f"{prefix}_category").fill_null(NO_EVIDENCE),
            pl.col(f"{prefix}_rank").fill_null(none_rank(code)).cast(pl.Int8),
            pl.col(f"{prefix}_tier").fill_null(TIER_NONE),
            pl.col(f"{prefix}_buckets_true").fill_null(pl.lit([], dtype=pl.List(pl.String))),
        )
    return out


# --------------------------------------------------------------------------------------
# Annotations: safety, prioritisation, location, protein class
# --------------------------------------------------------------------------------------


def summarize_safety(safety: pl.DataFrame) -> pl.DataFrame:
    """One row per gene: distinct safety events and the sources reporting them.

    ``safety_event_count`` counts distinct event names, not source rows (the same event
    from two publications counts once; ``safety_row_count`` keeps the raw number).
    ``safety_events_on_inhibition`` / ``_on_activation`` are the events Open Targets
    records as seen when the target is turned down / up; an event with no recorded
    direction is in neither list.
    """
    _check_schema(safety, SAFETY_REQUIRED, SOURCE_SAFETY, exact=False)
    if "effects" not in safety.columns:
        raise TractabilityError(f"{SOURCE_SAFETY}: column 'effects' is missing")
    for col in SAFETY_REQUIRED:
        if safety[col].null_count():
            raise TractabilityError(f"{SOURCE_SAFETY}: nulls in {col!r}")
    base = safety.group_by("targetId").agg(
        pl.col("event").n_unique().alias("safety_event_count"),
        pl.len().alias("safety_row_count"),
        pl.col("event").unique().sort().alias("safety_events"),
        pl.col("datasource").unique().sort().alias("safety_datasources"),
    )
    directions = (
        safety.select("targetId", "event", "effects")
        .explode("effects")
        .with_columns(pl.col("effects").struct.field("direction").alias("direction"))
        .drop_nulls("direction")
    )
    known = {DIRECTION_INHIBITION, DIRECTION_ACTIVATION}
    odd = set(directions["direction"].unique().to_list()) - known
    if odd:
        raise TractabilityError(f"{SOURCE_SAFETY}: unknown effect directions {sorted(odd)}")
    for label, name in (
        (DIRECTION_INHIBITION, "safety_events_on_inhibition"),
        (DIRECTION_ACTIVATION, "safety_events_on_activation"),
    ):
        part = (
            directions.filter(pl.col("direction") == label)
            .group_by("targetId")
            .agg(pl.col("event").unique().sort().alias(name))
        )
        base = base.join(part, on="targetId", how="left", validate="1:1").with_columns(
            pl.col(name).fill_null(pl.lit([], dtype=pl.List(pl.String)))
        )
    return base.rename({"targetId": "gene_id"}).with_columns(
        pl.col("safety_event_count").cast(pl.Int32), pl.col("safety_row_count").cast(pl.Int32)
    )


def _flag(col: str, *, true_value: int) -> pl.Expr:
    """Open Targets 1/0/null (or -1/null) integer flag -> nullable boolean."""
    return pl.when(pl.col(col).is_null()).then(None).otherwise(pl.col(col) == true_value)


def tidy_prioritisation(prio: pl.DataFrame) -> tuple[pl.DataFrame, dict]:
    """Select and rename the prioritisation fields we keep; check their value ranges."""
    extra = _check_schema(prio, PRIORITISATION_SCHEMA, SOURCE_PRIORITISATION, exact=False)
    if prio["targetId"].null_count() or prio["targetId"].is_duplicated().any():
        raise TractabilityError(f"{SOURCE_PRIORITISATION}: null or duplicate targetId")
    allowed = {
        "isInMembrane": {0, 1},
        "isSecreted": {0, 1},
        "hasPocket": {0, 1},
        "hasLigand": {0, 1},
        "hasSmallMoleculeBinder": {0, 1},
        "hasHighQualityChemicalProbes": {0, 1},
        "hasSafetyEvent": {-1},
        "isCancerDriverGene": {-1},
    }
    for col, ok in allowed.items():
        seen = set(prio[col].drop_nulls().unique().to_list())
        if not seen <= ok:
            raise TractabilityError(
                f"{SOURCE_PRIORITISATION}: {col} has values {sorted(seen - ok)} outside {ok}"
            )
    for col in (c for c, t in PRIORITISATION_SCHEMA.items() if t == pl.Float64):
        lo, hi = prio[col].min(), prio[col].max()
        if lo is not None and (lo < -1 or hi > 1):
            raise TractabilityError(f"{SOURCE_PRIORITISATION}: {col} outside [-1, 1]")
    exprs = [pl.col("targetId").alias("gene_id")]
    for src, (name, _meaning) in PRIORITISATION_KEPT.items():
        if src in ("isInMembrane", "isSecreted", "hasHighQualityChemicalProbes"):
            exprs.append(_flag(src, true_value=1).alias(name))
        elif src == "hasSafetyEvent":
            exprs.append(_flag(src, true_value=-1).alias(name))
        else:
            exprs.append(pl.col(src).alias(name))
    info = {
        "rows": prio.height,
        "columns_not_expected": extra,
        "non_null_counts": {
            name: int(prio[src].is_not_null().sum())
            for src, (name, _m) in PRIORITISATION_KEPT.items()
        },
        "dropped_fields": {
            src: {"reason": why, "non_null": int(prio[src].is_not_null().sum())}
            for src, why in PRIORITISATION_DROPPED.items()
        },
    }
    return prio.select(exprs), info


def crosscheck_prioritisation(prio: pl.DataFrame, long: pl.DataFrame) -> dict:
    """The three prioritisation flags that restate a bucket must equal that bucket.

    A mismatch would mean the two Open Targets tables are from different releases or
    that we misread a column, so it fails rather than being reported and ignored.
    """
    out = {}
    for col, code, bucket in PRIORITISATION_CROSSCHECKS:
        b = long.filter((pl.col("modality_code") == code) & (pl.col("bucket") == bucket)).select(
            "gene_id", "value"
        )
        j = b.join(
            prio.select(pl.col("targetId").alias("gene_id"), pl.col(col)),
            on="gene_id",
            how="full",
            coalesce=True,
        )
        mismatch = j.filter(
            pl.col("value").is_null()
            | pl.col(col).is_null()
            | (pl.col("value") != (pl.col(col) == 1))
        ).filter(~(pl.col("value").is_null() & pl.col(col).is_null()))
        out[f"{col} == {code}/{bucket}"] = {"compared": b.height, "mismatches": mismatch.height}
        if mismatch.height:
            raise TractabilityError(
                f"{col} disagrees with bucket {code}/{bucket} for {mismatch.height} genes"
            )
    return out


def summarize_target(target: pl.DataFrame) -> pl.DataFrame:
    """Per gene: protein class labels and the raw subcellular location strings.

    These are context for a reader, not inputs to any category. ``target_classes`` is
    the ChEMBL protein classification as carried by Open Targets (broadest first), e.g.
    ``["Transcription factor", "Nuclear receptor", ...]``; most genes have none.
    """
    for col in ("id", "targetClass", "subcellularLocations"):
        if col not in target.columns:
            raise TractabilityError(f"{SOURCE_TARGET}: column {col!r} is missing")
    classes = (
        target.select(pl.col("id").alias("gene_id"), "targetClass")
        .explode("targetClass")
        .with_columns(
            pl.col("targetClass").struct.field("label").alias("label"),
            pl.col("targetClass").struct.field("level").alias("level"),
        )
        .drop_nulls("label")
        .unique(["gene_id", "level", "label"])
        .sort("gene_id", "level", "label")
        .group_by("gene_id", maintain_order=True)
        .agg(pl.col("label").unique(maintain_order=True).alias("target_classes"))
    )
    loc = (
        target.select(pl.col("id").alias("gene_id"), "subcellularLocations")
        .explode("subcellularLocations")
        .with_columns(
            pl.col("subcellularLocations").struct.field("location").alias("location"),
            pl.col("subcellularLocations").struct.field("source").alias("source"),
        )
        .drop_nulls("location")
    )
    uniprot = (
        loc.filter(pl.col("source") == "uniprot")
        .group_by("gene_id")
        .agg(pl.col("location").unique().sort().alias("uniprot_locations"))
    )
    hpa = (
        loc.filter(pl.col("source").str.starts_with("HPA"))
        .group_by("gene_id")
        .agg(pl.col("location").unique().sort().alias("hpa_locations"))
    )
    other = set(loc["source"].unique().to_list()) - {"uniprot"}
    not_hpa = sorted(s for s in other if not s.startswith("HPA"))
    if not_hpa:
        raise TractabilityError(f"{SOURCE_TARGET}: unknown subcellular location sources {not_hpa}")
    out = target.select(pl.col("id").alias("gene_id"))
    for part in (classes, uniprot, hpa):
        out = out.join(part, on="gene_id", how="left", validate="1:1")
    empty = pl.lit([], dtype=pl.List(pl.String))
    return out.with_columns(
        pl.col("target_classes").fill_null(empty),
        pl.col("uniprot_locations").fill_null(empty),
        pl.col("hpa_locations").fill_null(empty),
    )


# --------------------------------------------------------------------------------------
# Wide table
# --------------------------------------------------------------------------------------


def build_wide(
    genes: pl.DataFrame,
    rolled: pl.DataFrame,
    prio: pl.DataFrame,
    safety: pl.DataFrame,
    target_info: pl.DataFrame,
) -> pl.DataFrame:
    """One row per gene in the gene index, with every modality and annotation.

    Genes absent from the tractability table get ``not_assessed`` for each modality
    (a null rank and an empty bucket list), never ``no_evidence``.
    """
    wide = genes.select("gene_id", "symbol", "biotype").join(
        rolled.with_columns(pl.lit(True).alias("in_tractability_table")),
        on="gene_id",
        how="left",
        validate="1:1",
    )
    empty = pl.lit([], dtype=pl.List(pl.String))
    fills = [pl.col("in_tractability_table").fill_null(False)]
    for _code, (_name, prefix) in MODALITIES.items():
        fills += [
            pl.col(f"{prefix}_category").fill_null(NOT_ASSESSED),
            pl.col(f"{prefix}_tier").fill_null(NOT_ASSESSED),
            pl.col(f"{prefix}_buckets_true").fill_null(empty),
        ]
    wide = wide.with_columns(fills).with_columns(pl.lit(RNA_CATEGORY).alias("rna_category"))
    for part in (prio, safety, target_info):
        wide = wide.join(part, on="gene_id", how="left", validate="1:1")
    wide = wide.with_columns(
        pl.col("safety_event_count").fill_null(0),
        pl.col("safety_row_count").fill_null(0),
        *[
            pl.col(c).fill_null(empty)
            for c in (
                "safety_events",
                "safety_datasources",
                "safety_events_on_inhibition",
                "safety_events_on_activation",
                "target_classes",
                "uniprot_locations",
                "hpa_locations",
            )
        ],
    )
    if wide.height != genes.height or wide["gene_id"].is_duplicated().any():
        raise TractabilityError("wide table is not one row per gene in the gene index")
    return wide.sort("gene_id")


# --------------------------------------------------------------------------------------
# Reporting
# --------------------------------------------------------------------------------------


def category_counts(wide: pl.DataFrame) -> dict:
    """Genes per category and per tier, for each modality, in ladder order."""
    vocab = ladder_frame()
    out = {}
    for code, (name, prefix) in MODALITIES.items():
        order = vocab.filter(pl.col("modality_code") == code)["category"].to_list()
        order += [NO_EVIDENCE, NOT_ASSESSED]
        got = dict(wide[f"{prefix}_category"].value_counts().iter_rows())
        unknown = set(got) - set(order)
        if unknown:
            raise TractabilityError(f"{name}: categories outside the ladder: {unknown}")
        tiers = dict(wide[f"{prefix}_tier"].value_counts().iter_rows())
        out[name] = {
            "by_category": {c: int(got.get(c, 0)) for c in order},
            "by_tier": {t: int(tiers.get(t, 0)) for t in TIER_ORDER},
        }
    out["rna_therapeutic"] = {"by_category": {RNA_CATEGORY: wide.height}}
    return out


def disagreements(wide: pl.DataFrame) -> dict:
    """Counts of places where Open Targets' own tables tell different stories.

    Nothing is corrected. These are reported so that a reader does not treat any one
    column as the truth: the clinical buckets and ``max_clinical_stage_score`` come from
    different Open Targets pipelines, and the membrane / secreted flags use a narrower
    rule than the antibody location buckets.
    """
    prefixes = [p for _n, p in MODALITIES.values()]
    any_clinical = pl.any_horizontal([pl.col(f"{p}_tier") == TIER_CLINICAL for p in prefixes])
    any_approved = pl.any_horizontal([pl.col(f"{p}_category") == "approved_drug" for p in prefixes])
    stage = pl.col("max_clinical_stage_score")
    ab_high = pl.col("ab_category").is_in(
        ["location_uniprot_high_confidence", "location_gene_ontology_high_confidence"]
    )
    n_true = pl.col("protac_buckets_true").list.len()
    return {
        "genes_with_a_clinical_bucket": wide.filter(any_clinical).height,
        "clinical_bucket_but_no_max_clinical_stage": wide.filter(
            any_clinical & stage.is_null()
        ).height,
        "max_clinical_stage_but_no_clinical_bucket": wide.filter(
            ~any_clinical & stage.is_not_null()
        ).height,
        "approved_bucket_but_max_clinical_stage_below_1": wide.filter(
            any_approved & (stage < 1)
        ).height,
        "max_clinical_stage_1_but_no_approved_bucket": wide.filter(
            ~any_approved & (stage == 1)
        ).height,
        "antibody_high_confidence_location_genes": wide.filter(ab_high).height,
        "of_which_neither_is_membrane_nor_is_secreted": wide.filter(
            ab_high & ~pl.col("is_membrane") & ~pl.col("is_secreted")
        ).height,
        "small_molecule_category_rests_on_structure_with_ligand_alone": wide.filter(
            (pl.col("sm_category") == "crystal_structure_with_ligand")
            & (pl.col("sm_buckets_true").list.len() == 1)
        ).height,
        "protac_category_rests_on_database_ubiquitination_alone": wide.filter(
            (pl.col("protac_category") == "ubiquitination_site_database") & (n_true == 1)
        ).height,
    }


def example_rows(wide: pl.DataFrame, genes: pl.DataFrame, symbols=EXAMPLE_SYMBOLS) -> dict:
    """The named example genes, resolved by symbol without guessing."""
    resolved = geneids.resolve_symbols(list(symbols), genes)
    bad = resolved.filter(pl.col("gene_id").is_null())
    if bad.height:
        unresolved = bad.select("input_symbol", "resolution").rows()
        raise TractabilityError(f"example symbols did not resolve to one gene: {unresolved}")
    keep = [
        "gene_id",
        "in_tractability_table",
        *[f"{p}_category" for _n, p in MODALITIES.values()],
        *[f"{p}_tier" for _n, p in MODALITIES.values()],
        *[f"{p}_buckets_true" for _n, p in MODALITIES.values()],
        "rna_category",
        "is_membrane",
        "is_secreted",
        "target_classes",
        "safety_event_count",
        "max_clinical_stage_score",
        "genetic_constraint",
    ]
    out = {}
    for symbol, gene_id, how in resolved.iter_rows():
        row = wide.filter(pl.col("gene_id") == gene_id).select(keep).to_dicts()
        if len(row) != 1:
            raise TractabilityError(f"example gene {symbol} has {len(row)} rows")
        out[symbol] = {"symbol_resolution": how, **row[0]}
    return out


def explanations() -> dict:
    """Plain-language meaning of every category, tier and kept column."""
    vocab = ladder_frame()
    per_modality = {}
    for code, (name, _prefix) in MODALITIES.items():
        rows = vocab.filter(pl.col("modality_code") == code)
        per_modality[name] = [
            {
                "rank": r["rank"],
                "category": r["category"],
                "open_targets_bucket": r["bucket"],
                "tier": r["tier"],
                "origin": r["origin"],
                "share_alike_origin": r["share_alike_origin"],
                "explanation": r["explanation"],
            }
            for r in rows.iter_rows(named=True)
        ] + [
            {"rank": none_rank(code), "category": NO_EVIDENCE, "tier": TIER_NONE}
            | {"explanation": NONE_EXPLANATIONS[NO_EVIDENCE]},
            {"rank": None, "category": NOT_ASSESSED, "tier": NOT_ASSESSED}
            | {"explanation": NONE_EXPLANATIONS[NOT_ASSESSED]},
        ]
    return {
        "what_tractable_means": (
            "A statement about chemistry and precedent: whether a drug of this kind could "
            "plausibly be made. Not about whether modulating the target would regrow hair, "
            "and not about direction (activating versus blocking)."
        ),
        "categories": per_modality,
        "tiers": TIER_EXPLANATIONS,
        "rna_therapeutic": RNA_NOTE,
        "other_clinical": (
            "A drug that is neither a small molecule nor an antibody (for example a "
            "peptide, a protein, an oligonucleotide, a cell or gene therapy) has reached "
            "trials for this target. The table does not say which kind."
        ),
        "prioritisation_fields_kept": {n: m for n, m in PRIORITISATION_KEPT.values()},
        "prioritisation_fields_dropped": PRIORITISATION_DROPPED,
        "safety_columns": {
            "safety_event_count": "number of distinct curated safety event names",
            "safety_row_count": "number of source rows (one event can be reported twice)",
            "safety_events": "the distinct event names, alphabetical",
            "safety_datasources": "which sources reported them",
            "safety_events_on_inhibition": "events recorded when the target is turned down",
            "safety_events_on_activation": "events recorded when the target is turned up",
        },
        "context_columns": {
            "target_classes": "ChEMBL protein classification via Open Targets, broadest first",
            "uniprot_locations": "UniProt subcellular location strings, as provided",
            "hpa_locations": "Human Protein Atlas location strings, as provided",
            "in_tractability_table": "false = gene not assessed by Open Targets at all",
        },
    }


# --------------------------------------------------------------------------------------
# Entry point
# --------------------------------------------------------------------------------------


def run(log=print) -> dict:
    """Rebuild both tractability tables and the report from the pinned raw sources."""
    from aga.manifest import load_lock
    from aga.normalize import read_parquet_source  # local import: reads S3

    lock = load_lock()
    genes = pl.read_parquet(GENES_PATH)
    if genes["gene_id"].is_duplicated().any():
        raise TractabilityError("gene index has duplicate gene IDs")

    log("reading Open Targets tractability, prioritisation, safety and target tables")
    tractability = read_parquet_source(SOURCE_TRACTABILITY, lock)
    prio_raw = read_parquet_source(SOURCE_PRIORITISATION, lock)
    safety_raw = read_parquet_source(SOURCE_SAFETY, lock)
    target = read_parquet_source(
        SOURCE_TARGET, lock, columns=["id", "targetClass", "subcellularLocations"]
    )

    # Every gene ID in every source must be in the gene index. Count first so the
    # report says how many are unknown per source, then refuse to continue if any are.
    sources = {
        SOURCE_TRACTABILITY: tractability["targetId"],
        SOURCE_PRIORITISATION: prio_raw["targetId"],
        SOURCE_SAFETY: safety_raw["targetId"],
        SOURCE_TARGET: target["id"],
    }
    unknown = {name: unknown_gene_ids(ids, genes) for name, ids in sources.items()}
    id_report = {
        name: {
            "rows": int(ids.len()),
            "distinct_gene_ids": int(ids.n_unique()),
            "gene_ids_not_in_gene_index": len(unknown[name]),
            "examples_not_in_gene_index": unknown[name][:5],
        }
        for name, ids in sources.items()
    }
    log(json.dumps(id_report, indent=1))
    for name, ids in sources.items():
        geneids.assert_known_gene_ids(ids, genes, context=name)

    long = build_long(tractability, genes)
    rolled = rollup(long)
    prio, prio_info = tidy_prioritisation(prio_raw)
    crosschecks = crosscheck_prioritisation(prio_raw, long)
    safety = summarize_safety(safety_raw)
    target_info = summarize_target(target)
    wide = build_wide(genes, rolled, prio, safety, target_info)

    # The prioritisation table's safety flag and the safety table must name the same genes.
    flagged = set(wide.filter(pl.col("has_safety_event").fill_null(False))["gene_id"].to_list())
    listed = set(safety["gene_id"].to_list())
    if flagged != listed:
        raise TractabilityError(
            f"has_safety_event and the safety table disagree for {len(flagged ^ listed)} genes"
        )

    in_table = wide.filter(pl.col("in_tractability_table"))
    no_share_alike = rollup(long, exclude_share_alike=True)
    changed = {}
    for _code, (name, prefix) in MODALITIES.items():
        j = rolled.select("gene_id", f"{prefix}_category").join(
            no_share_alike.select("gene_id", pl.col(f"{prefix}_category").alias("alt")),
            on="gene_id",
            validate="1:1",
        )
        changed[name] = j.filter(pl.col(f"{prefix}_category") != pl.col("alt")).height

    report = {
        "open_targets_release": config.OPEN_TARGETS_RELEASE,
        "sources": id_report,
        "rows": {
            "gene_tractability_long": long.height,
            "gene_tractability": wide.height,
            "genes_in_gene_index": genes.height,
            "genes_in_tractability_table": in_table.height,
            "genes_not_assessed": wide.height - in_table.height,
            "rows_dropped": 0,
        },
        "assessed_genes_by_biotype": dict(in_table["biotype"].value_counts(sort=True).iter_rows()),
        "protein_coding_genes_not_assessed": wide.filter(
            (pl.col("biotype") == "protein_coding") & ~pl.col("in_tractability_table")
        ).height,
        "category_counts": category_counts(wide),
        "bucket_true_counts": {
            f"{m}/{b}": int(n)
            for m, b, n in long.group_by("modality_code", "bucket", maintain_order=True)
            .agg(pl.col("value").sum())
            .iter_rows()
        },
        "genes_whose_category_changes_without_share_alike_buckets": changed,
        "prioritisation": prio_info,
        "prioritisation_crosschecks": crosschecks,
        "safety": {
            "source_rows": safety_raw.height,
            "genes_with_events": safety.height,
            "distinct_event_names": int(safety_raw["event"].n_unique()),
            "rows_by_datasource": dict(
                safety_raw["datasource"].value_counts(sort=True).iter_rows()
            ),
            "matches_prioritisation_flag": True,
        },
        "location": {
            "is_membrane_true": int(wide["is_membrane"].fill_null(False).sum()),
            "is_secreted_true": int(wide["is_secreted"].fill_null(False).sum()),
            "location_flags_null": int(wide["is_membrane"].null_count()),
            "genes_with_target_class": wide.filter(pl.col("target_classes").list.len() > 0).height,
        },
        "things_that_do_not_line_up": disagreements(wide),
        "examples": example_rows(wide, genes),
        "explanations": explanations(),
    }

    EVIDENCE_DIR.mkdir(parents=True, exist_ok=True)
    long.write_parquet(EVIDENCE_DIR / "gene_tractability_long.parquet", compression="zstd")
    wide.write_parquet(EVIDENCE_DIR / "gene_tractability.parquet", compression="zstd")
    (EVIDENCE_DIR / "tractability_report.json").write_text(json.dumps(report, indent=1) + "\n")
    log(json.dumps({k: v for k, v in report.items() if k != "explanations"}, indent=1))
    return report
