from __future__ import annotations

import polars as pl
import pytest

from aga import config, pharmacology
from aga.geneids import GeneIdError
from aga.pharmacology import PharmacologyError

AR, SRD5A1, SRD5A2, JAK1, PROBE_ONLY = (
    "ENSG00000000001",
    "ENSG00000000002",
    "ENSG00000000003",
    "ENSG00000000004",
    "ENSG00000000005",
)
GENES = pl.DataFrame(
    {
        "gene_id": [AR, SRD5A1, SRD5A2, JAK1, PROBE_ONLY],
        "symbol": ["AR", "SRD5A1", "SRD5A2", "JAK1", "LONELY"],
    }
)


def molecule(rows=None) -> pl.DataFrame:
    rows = rows or [
        ("CHEMBL1", "FINASTERIDE", "Small molecule", None, "APPROVAL"),
        ("CHEMBL2", "DUTASTERIDE", "Small molecule", None, "APPROVAL"),
        ("CHEMBL3", "ANTIANDROGEN", "Small molecule", None, "PHASE_3"),
        ("CHEMBL4", "ANTIANDROGEN SODIUM", "Small molecule", "CHEMBL3", "PHASE_2"),
        ("CHEMBL5", "JAKMAB", "Antibody", None, "APPROVAL"),
        ("CHEMBL6", "ANTIBIOTIC", "Small molecule", None, "APPROVAL"),
        ("CHEMBL7", "NO MECHANISM", "Small molecule", None, "PHASE_2"),
    ]
    return pl.DataFrame(
        rows,
        schema={
            n: pl.String for n in ["id", "name", "drugType", "parentId", "maximumClinicalStage"]
        },  # fmt: skip
        orient="row",
    )


def mechanism(rows=None) -> pl.DataFrame:
    rows = rows or [
        (
            "SRD5A2 inhibitor",
            "INHIBITOR",
            ["CHEMBL1"],
            "SRD5A2",
            "single protein",
            [SRD5A2],
            "manual",
        ),  # fmt: skip
        (
            "5AR inhibitor",
            "INHIBITOR",
            ["CHEMBL2"],
            "5AR",
            "protein family",
            [SRD5A1, SRD5A2],
            "manual",
        ),  # fmt: skip
        (
            "AR antagonist",
            "ANTAGONIST",
            ["CHEMBL3", "CHEMBL4"],
            "AR",
            "single protein",
            [AR],
            "manual",
        ),  # fmt: skip
        ("AR degrader", "DEGRADER", ["CHEMBL3"], "AR", "single protein", [AR], "electronic"),
        ("JAK1 inhibitor", "INHIBITOR", ["CHEMBL5"], "JAK1", "single protein", [JAK1], "manual"),
        (
            "Bacterial gyrase inhibitor",
            "INHIBITOR",
            ["CHEMBL6"],
            "gyrase",
            "single protein",
            [],
            "manual",
        ),  # fmt: skip
    ]
    return pl.DataFrame(
        rows,
        schema={
            "mechanismOfAction": pl.String,
            "actionType": pl.String,
            "chemblIds": pl.List(pl.String),
            "targetName": pl.String,
            "targetType": pl.String,
            "targets": pl.List(pl.String),
            "curation": pl.String,
        },
        orient="row",
    )


def clinical_target(rows=None) -> pl.DataFrame:
    rows = rows or [
        ("CHEMBL1", SRD5A2, "PHASE_4"),
        ("CHEMBL2", SRD5A1, "WITHDRAWAL"),
        ("CHEMBL2", SRD5A2, "WITHDRAWAL"),
        ("CHEMBL3", AR, "PHASE_3"),
        ("CHEMBL5", JAK1, "APPROVAL"),
    ]
    return pl.DataFrame(
        rows,
        schema={"drugId": pl.String, "targetId": pl.String, "maxClinicalStage": pl.String},
        orient="row",
    )


def indication(rows=None) -> pl.DataFrame:
    rows = rows or [
        ("CHEMBL1", "MONDO_0005339", "APPROVAL"),
        ("CHEMBL1", "MONDO_0004907", "PHASE_3"),
        ("CHEMBL1", "HP_0001007", "PHASE_2"),  # hirsutism: near miss, must not count
        ("CHEMBL2", "MONDO_0005339", "PHASE_3"),
        ("CHEMBL3", "EFO_0000001", "PHASE_3"),
        ("CHEMBL5", "MONDO_0005340", "APPROVAL"),  # alopecia areata: alopecia, not AGA
        ("CHEMBL5", "MONDO_0003037", "PHASE_2"),  # hypotrichosis: kept apart
        ("CHEMBL7", "MONDO_0005339", "PHASE_2"),  # hair drug with no target
    ]
    return pl.DataFrame(
        rows,
        schema={"drugId": pl.String, "diseaseId": pl.String, "maxClinicalStage": pl.String},
        orient="row",
    )


def disease(extra=None) -> pl.DataFrame:
    rows = [
        (d, n, [])
        for d, (n, _) in {**pharmacology.HAIR_INDICATIONS, **pharmacology.HAIR_NEAR_MISSES}.items()
    ]
    rows = [
        (d, n, ["MONDO_0005339", "MONDO_0005340"] if d == "MONDO_0004907" else desc)
        for d, n, desc in rows
    ]
    rows.append(("EFO_0000001", "prostate cancer", []))
    rows.extend(extra or [])
    return pl.DataFrame(
        rows,
        schema={"id": pl.String, "name": pl.String, "descendants": pl.List(pl.String)},
        orient="row",
    )


def probe(rows=None) -> pl.DataFrame:
    rows = rows or [
        (AR, "Probe-B", "PD2", False),
        (AR, "Probe-A", "PD1", True),
        (PROBE_ONLY, "Probe-C", "PD3", False),
    ]
    return pl.DataFrame(
        rows,
        schema={
            "targetId": pl.String,
            "drugFromSource": pl.String,
            "drugFromSourceId": pl.String,
            "isHighQuality": pl.Boolean,
        },
        orient="row",
    )


def inputs(**over) -> dict[str, pl.DataFrame]:
    base = {
        "molecule": molecule(),
        "mechanism": mechanism(),
        "clinical_target": clinical_target(),
        "indication": indication(),
        "disease": disease(),
        "probe": probe(),
    }
    return {**base, **over}


@pytest.fixture(scope="module")
def built():
    return pharmacology.build(inputs(), GENES)


def row(df: pl.DataFrame, **where) -> dict:
    out = df.filter(pl.all_horizontal([pl.col(k) == v for k, v in where.items()]))
    assert out.height == 1, out
    return out.row(0, named=True)


def test_one_row_per_gene_drug_with_exact_schema(built):
    gd = built[0]["gene_drug"]
    assert dict(gd.schema) == pharmacology.GENE_DRUG_SCHEMA
    assert gd.select("gene_id", "drug_id").n_unique() == gd.height == 6
    assert set(gd["release"]) == {config.OPEN_TARGETS_RELEASE}


def test_family_target_expands_to_members_and_is_flagged(built):
    gd = built[0]["gene_drug"]
    fin = row(gd, drug_name="FINASTERIDE")
    assert fin["symbol"] == "SRD5A2" and fin["is_single_protein_target"]
    dut = gd.filter(pl.col("drug_name") == "DUTASTERIDE")
    assert sorted(dut["symbol"]) == ["SRD5A1", "SRD5A2"]
    assert not dut["is_single_protein_target"].any()
    assert dut["target_types"].to_list() == [["protein family"]] * 2


def test_several_mechanisms_for_one_pair_are_collected_not_duplicated(built):
    r = row(built[0]["gene_drug"], drug_id="CHEMBL3")
    assert r["action_types"] == ["ANTAGONIST", "DEGRADER"]
    assert r["curation"] == ["electronic", "manual"]
    assert built[1]["gene_drug"]["n_pairs_with_several_action_types"] == 1


def test_stages_approval_and_withdrawal(built):
    gd = built[0]["gene_drug"]
    fin = row(gd, drug_name="FINASTERIDE")
    assert fin["max_stage"] == "APPROVAL" and fin["is_approved"]
    assert fin["target_clinical_stage"] == "PHASE_4" and not fin["withdrawal_evidence"]
    assert fin["n_indications"] == 3 and fin["n_approved_indications"] == 1
    assert fin["max_indication_stage"] == "APPROVAL"
    assert gd.filter(pl.col("drug_name") == "DUTASTERIDE")["withdrawal_evidence"].all()
    salt = row(gd, drug_id="CHEMBL4")
    assert salt["parent_drug_id"] == "CHEMBL3" and not salt["has_clinical_record"]
    assert salt["target_clinical_stage"] is None and salt["max_indication_stage"] is None
    assert salt["n_indications"] == 0 and not salt["is_approved"]


def test_hair_indication_flags_keep_categories_apart(built):
    gd = built[0]["gene_drug"]
    fin = row(gd, drug_name="FINASTERIDE")
    assert fin["has_aga_indication"] and fin["aga_stage"] == "APPROVAL"
    assert fin["has_alopecia_indication"] and fin["alopecia_best_stage"] == "APPROVAL"
    assert {h["disease_id"] for h in fin["hair_indications"]} == {"MONDO_0005339", "MONDO_0004907"}
    jak = row(gd, drug_name="JAKMAB")
    assert not jak["has_aga_indication"] and jak["aga_stage"] is None
    assert jak["has_alopecia_indication"] and jak["alopecia_best_stage"] == "APPROVAL"
    assert jak["has_hypotrichosis_indication"]
    anti = row(gd, drug_id="CHEMBL3")
    assert not anti["has_alopecia_indication"] and anti["hair_indications"] == []


def test_near_miss_is_reported_and_not_matched(built):
    hair = built[1]["hair_indications"]
    matched = {m["disease_id"]: m for m in hair["matched"]}
    assert (
        matched["MONDO_0005339"]["n_drugs"] == 3 and matched["MONDO_0005339"]["category"] == "aga"
    )
    near = {m["disease_id"]: m for m in hair["near_misses_excluded"]}
    assert near["HP_0001007"]["n_drugs"] == 1
    assert "HP_0001007" not in matched


def test_hair_drug_without_target_is_reported_not_lost(built):
    hair = built[1]["hair_indications"]
    assert [d["drug_name"] for d in hair["hair_indication_drugs_without_target"]] == [
        "NO MECHANISM"
    ]
    aga = {d["drug_name"]: d["target_symbols"] for d in hair["androgenetic_alopecia_drugs"]}
    assert aga == {
        "FINASTERIDE": ["SRD5A2"],
        "DUTASTERIDE": ["SRD5A1", "SRD5A2"],
        "NO MECHANISM": [],
    }


def test_rows_without_a_human_gene_are_counted(built):
    gd = built[1]["gene_drug"]
    assert gd["n_mechanism_rows_without_gene_target"] == 1
    assert gd["n_drugs_with_mechanism"] == 6
    assert gd["n_drugs_with_mechanism_but_no_gene_target"] == 1
    assert gd["n_target_gene_ids_not_in_gene_index"] == 0
    assert "ANTIBIOTIC" not in built[0]["gene_drug"]["drug_name"].to_list()


def test_gene_summary(built):
    gp = built[0]["gene_pharmacology"]
    assert dict(gp.schema) == pharmacology.GENE_PHARMACOLOGY_SCHEMA
    assert gp["gene_id"].n_unique() == gp.height == 5
    ar = row(gp, symbol="AR")
    assert ar["n_drugs"] == 2 and ar["n_parent_drugs"] == 1
    assert ar["max_stage"] == "PHASE_3" and ar["n_approved"] == 0
    assert ar["action_types"] == ["ANTAGONIST", "DEGRADER"]
    assert ar["top_drugs"] == ["ANTIANDROGEN", "ANTIANDROGEN SODIUM"]
    assert ar["has_chemical_probe"] and ar["n_probes"] == 2 and ar["n_high_quality_probes"] == 1
    assert ar["probe_names"] == ["Probe-A", "Probe-B"]
    s2 = row(gp, symbol="SRD5A2")
    assert s2["n_drugs"] == 2 and s2["n_drugs_single_protein"] == 1 and s2["n_approved"] == 2
    assert s2["aga_drug_names"] == ["DUTASTERIDE", "FINASTERIDE"] and s2["n_aga_drugs"] == 2
    assert s2["top_drugs"] == ["FINASTERIDE", "DUTASTERIDE"]  # single-protein statement first
    assert [d["aga_stage"] for d in s2["alopecia_drugs"]] == ["APPROVAL", "PHASE_3"]
    jak = row(gp, symbol="JAK1")
    assert jak["modalities"] == ["Antibody"] and jak["n_alopecia_drugs"] == 1
    assert jak["n_aga_drugs"] == 0 and jak["aga_drug_names"] == []


def test_probe_only_gene_is_kept_with_zero_drugs(built):
    lonely = row(built[0]["gene_pharmacology"], symbol="LONELY")
    assert lonely["n_drugs"] == 0 and lonely["max_stage"] is None
    assert lonely["has_chemical_probe"] and lonely["probe_names"] == ["Probe-C"]
    assert lonely["top_drugs"] == [] and lonely["modalities"] == []
    assert built[1]["gene_pharmacology"]["n_genes_with_probe_but_no_drug"] == 1


def test_sanity_checks_pass_and_fail():
    tables, report = pharmacology.build(inputs(), GENES)
    drugs = pharmacology.build_drugs(molecule(), indication())
    checks = pharmacology.sanity_checks(tables["gene_drug"], drugs)
    assert checks["drugs"]["FINASTERIDE"]["passed"]
    assert checks["drugs"]["DUTASTERIDE"]["passed"]
    # The synthetic table has no clascoterone, baricitinib, ...: reported as failures.
    assert any(f.startswith("CLASCOTERONE") for f in checks["failed"])
    assert checks["drugs"]["MINOXIDIL"] == {
        "in_molecule_table": False,
        "drug_ids": [],
        "max_stage": [],
        "targets": [],
        "hair_indications": None,
    }
    broken = tables["gene_drug"].filter(pl.col("drug_name") != "FINASTERIDE")
    assert any(
        f.startswith("FINASTERIDE") for f in pharmacology.sanity_checks(broken, drugs)["failed"]
    )


def test_unknown_gene_id_fails():
    bad = mechanism().vstack(
        mechanism(
            [
                (
                    "X inhibitor",
                    "INHIBITOR",
                    ["CHEMBL1"],
                    "X",
                    "single protein",
                    ["ENSG00000999999"],
                    "manual",
                )
            ]  # fmt: skip
        )
    )
    with pytest.raises(GeneIdError, match="not in the gene index"):
        pharmacology.build(inputs(mechanism=bad), GENES)
    with pytest.raises(GeneIdError, match="chemical probe"):
        pharmacology.build(inputs(probe=probe([("ENSG00000999999", "P", "PD9", True)])), GENES)


def test_unknown_stage_fails():
    bad = molecule([("CHEMBL1", "FINASTERIDE", "Small molecule", None, "PHASE_9")])
    with pytest.raises(PharmacologyError, match="unknown clinical stage"):
        pharmacology.build_drugs(bad, indication([("CHEMBL1", "MONDO_0005339", "APPROVAL")]))
    # PHASE_4 is legal for a drug-target pair but not for a drug or an indication.
    with pytest.raises(PharmacologyError, match="unknown clinical stage"):
        pharmacology.build_drugs(molecule(), indication([("CHEMBL1", "MONDO_0005339", "PHASE_4")]))


def test_clinical_pair_without_mechanism_fails_instead_of_dropping():
    extra = clinical_target().vstack(clinical_target([("CHEMBL5", AR, "PHASE_1")]))
    with pytest.raises(PharmacologyError, match="no mechanism-of-action row"):
        pharmacology.build(inputs(clinical_target=extra), GENES)


def test_drug_missing_from_molecule_table_fails():
    with pytest.raises(PharmacologyError, match="not in molecule"):
        pharmacology.build(inputs(molecule=molecule().filter(pl.col("id") != "CHEMBL5")), GENES)


def test_unreviewed_hair_disease_stops_the_build():
    ind = indication().vstack(indication([("CHEMBL3", "EFO_9999999", "PHASE_2")]))
    dis = disease([("EFO_9999999", "telogen effluvium", [])])
    with pytest.raises(PharmacologyError, match="telogen effluvium"):
        pharmacology.classify_hair_indications(ind, dis)
    # A term under "alopecia" in the ontology is caught even if its name looks innocent.
    dis = disease([("EFO_9999999", "Smith syndrome", [])]).with_columns(
        pl.when(pl.col("id") == "MONDO_0004907")
        .then(pl.lit(["EFO_9999999"]))
        .otherwise(pl.col("descendants"))
        .alias("descendants")
    )
    with pytest.raises(PharmacologyError, match="Smith syndrome"):
        pharmacology.classify_hair_indications(ind, dis)


@pytest.mark.parametrize(
    "name",
    [
        "lichen planopilaris",  # the term the old screen let through
        "pili torti",
        "madarosis",
        "loss of eyelashes",
        "Sparse eyebrows, familial",
        "hidrotic ectodermal dysplasia",
    ],
)
def test_wider_name_screen_catches_hair_names_the_old_pattern_missed(name):
    old_pattern = r"(?i)alopec|hair|bald|hirsut|trich|scalp|follic|effluvium"
    assert not pl.Series([name]).str.contains(old_pattern)[0]  # the old screen missed it
    ind = indication().vstack(indication([("CHEMBL3", "EFO_9999999", "PHASE_2")]))
    dis = disease([("EFO_9999999", name, [])])
    with pytest.raises(PharmacologyError, match="neither HAIR_INDICATIONS"):
        pharmacology.classify_hair_indications(ind, dis)


def test_lichen_planopilaris_is_an_alopecia_like_frontal_fibrosing_alopecia():
    """Both scarring alopecias get the same category and both set the alopecia flag."""
    hi = pharmacology.HAIR_INDICATIONS
    assert hi["EFO_0009856"] == ("lichen planopilaris", "alopecia_other")
    assert hi["EFO_0009856"][1] == hi["EFO_0009855"][1]
    ind = indication().vstack(indication([("CHEMBL3", "EFO_0009856", "PHASE_2")]))
    tables, report = pharmacology.build(inputs(indication=ind), GENES)
    anti = row(tables["gene_drug"], drug_id="CHEMBL3")
    assert anti["has_alopecia_indication"] and not anti["has_aga_indication"]
    assert anti["alopecia_best_stage"] == "PHASE_2"
    assert {h["disease_id"] for h in anti["hair_indications"]} == {"EFO_0009856"}
    matched = {m["disease_id"]: m for m in report["hair_indications"]["matched"]}
    assert matched["EFO_0009856"]["n_drugs"] == 1


def test_reviewed_near_misses_from_the_wider_screen_are_excluded_with_a_reason():
    for did in ("MONDO_0100017", "MONDO_0010585"):
        assert did in pharmacology.HAIR_NEAR_MISSES and did not in pharmacology.HAIR_INDICATIONS
        assert pharmacology.HAIR_NEAR_MISSES[did][1].strip()
    ind = indication().vstack(indication([("CHEMBL3", "MONDO_0010585", "PHASE_2")]))
    tables, report = pharmacology.build(inputs(indication=ind), GENES)
    anti = row(tables["gene_drug"], drug_id="CHEMBL3")
    assert not anti["has_alopecia_indication"] and anti["hair_indications"] == []
    near = {m["disease_id"]: m for m in report["hair_indications"]["near_misses_excluded"]}
    assert near["MONDO_0010585"]["n_drugs"] == 1


def test_renamed_reviewed_disease_stops_the_build():
    dis = disease().with_columns(
        pl.when(pl.col("id") == "MONDO_0005339")
        .then(pl.lit("something else"))
        .otherwise(pl.col("name"))
        .alias("name")
    )
    with pytest.raises(PharmacologyError, match="review the list"):
        pharmacology.classify_hair_indications(indication(), dis)


def test_indication_disease_missing_from_index_fails():
    ind = indication([("CHEMBL1", "EFO_1234567", "PHASE_2")])
    with pytest.raises(PharmacologyError, match="not in the disease index"):
        pharmacology.classify_hair_indications(ind, disease())


def test_schema_drift_fails():
    with pytest.raises(PharmacologyError, match="missing column"):
        pharmacology.validate_input(molecule().drop("parentId"), "molecule")
    with pytest.raises(PharmacologyError, match="expected"):
        pharmacology.validate_input(
            mechanism().with_columns(pl.col("targets").list.first()), "mechanism"
        )
    with pytest.raises(PharmacologyError, match="empty"):
        pharmacology.validate_input(molecule().clear(), "molecule")


def test_reviewed_lists_are_disjoint_and_stage_ranks_are_ordered():
    assert not set(pharmacology.HAIR_INDICATIONS) & set(pharmacology.HAIR_NEAR_MISSES)
    assert pharmacology.HAIR_INDICATIONS["MONDO_0005339"][1] == "aga"
    r = pharmacology.STAGE_RANK
    assert r["UNKNOWN"] < r["PHASE_1"] < r["PHASE_2"] < r["PHASE_3"] < r["APPROVAL"]
    assert len(set(r.values())) == len(r)


def test_output_directory_is_separate_from_cc0_evidence():
    assert pharmacology.OUT_DIR == config.DATA_DIR / "evidence_chembl"
    pharmacology._assert_out_dir(pharmacology.OUT_DIR)
    for forbidden in (
        config.DATA_DIR / "evidence",
        config.DATA_DIR / "evidence" / "chembl",
        config.NORMALIZED_DIR / "x",
        config.LOCI_DIR,
    ):
        with pytest.raises(PharmacologyError, match="refusing"):
            pharmacology._assert_out_dir(forbidden)


def test_licence_note_names_the_licence_and_sources():
    note = pharmacology.LICENSE_NOTE.format(release=config.OPEN_TARGETS_RELEASE)
    assert "CC BY-SA 3.0" in note and "2026-12-18" in note
    assert "https://platform-docs.opentargets.org/licence" in note
    assert "https://chembl.gitbook.io/chembl-interface-documentation/about" in note
    assert "{release}" not in note
