"""Mouse hair phenotype evidence: term selection, categorisation, direction, roll-up."""

import polars as pl
import pytest

from aga import mouse_phenotypes as mp
from aga.geneids import GeneIdError


@pytest.mark.parametrize(
    ("label", "expected"),
    [
        ("alopecia", True),
        ("abnormal hair cycle anagen phase", True),
        ("absent vibrissae", True),
        ("diluted coat color", True),
        ("abnormal hair follicle dermal papilla morphology", True),
        # look-alikes that are not hair
        ("cochlear outer hair cell degeneration", False),
        ("abnormal hair cell morphology", False),
        ("short inner hair cell stereocilia", False),
        ("absent ovarian follicles", False),
        ("abnormal thyroid follicle morphology", False),
        ("decreased follicular B cell number", False),
        ("increased circulating follicle stimulating hormone level", False),
        ("hairpin sperm flagellum", False),
        ("abnormal Hertwig epithelial root sheath morphology", False),
        ("abnormal ciliary body morphology", False),
        ("decreased body weight", False),
    ],
)
def test_is_hair_term(label, expected):
    assert mp.is_hair_term(label) is expected


@pytest.mark.parametrize(
    ("label", "category"),
    [
        ("alopecia", "hair_loss_or_absent"),
        ("sparse hair", "hair_loss_or_absent"),
        ("focal hair loss in thorax region", "hair_loss_or_absent"),
        ("absent zigzag hairs", "hair_loss_or_absent"),
        ("absent vibrissae", "hair_loss_or_absent"),
        ("long hair", "excess_or_long_hair"),
        ("increased guard hair length", "excess_or_long_hair"),
        ("abnormal hair cycle", "hair_cycle_abnormal"),
        ("early exit from anagen phase", "hair_cycle_abnormal"),
        ("delayed hair regrowth", "hair_cycle_abnormal"),
        ("retarded hair growth", "hair_cycle_abnormal"),
        # follicle regression is the catagen phase: cycle rule outranks the follicle rule
        ("accelerated hair follicle regression", "hair_cycle_abnormal"),
        ("absent hair follicles", "follicle_morphology"),
        ("abnormal hair follicle dermal papilla morphology", "follicle_morphology"),
        ("waved hair", "hair_shaft_or_texture"),
        ("curly vibrissae", "hair_shaft_or_texture"),
        ("short hair", "hair_shaft_or_texture"),
        # pigment outranks follicle and shaft rules
        ("abnormal hair follicle melanocyte morphology", "pigment_only"),
        ("abnormal hair shaft melanin granule shape", "pigment_only"),
        ("yellow coat color", "pigment_only"),
        # generic, ill-health or non-growth terms are never guessed
        ("abnormal hair growth", "other"),
        ("abnormal coat appearance", "other"),
        ("abnormal zigzag hair morphology", "other"),
        ("ruffled hair", "other"),
        ("folliculitis", "other"),
        ("increased trichoepithelioma incidence", "other"),
        ("abnormal vibrissae reflex", "other"),
    ],
)
def test_categorise(label, category):
    assert mp.categorise(label)[0] == category


def test_counted_categories_exclude_pigment_and_other():
    assert "pigment_only" not in mp.COUNTED_CATEGORIES
    assert "other" not in mp.COUNTED_CATEGORIES
    assert set(mp.CATEGORIES) == mp.COUNTED_CATEGORIES | {"pigment_only", "other"}
    assert {c for _, c, _ in mp.CATEGORY_RULES} <= set(mp.CATEGORIES)


@pytest.mark.parametrize(
    ("allele", "cls"),
    [
        ("+", "wild_type"),
        ("tm1b(EUCOMM)Hmgu", "designed_null"),
        ("tm1a(KOMP)Wtsi", "designed_null"),
        ("tm1.1(KOMP)Vlcg", "designed_null"),
        ("em1(IMPC)J", "designed_null"),
        # conditional-ready allele leaves the gene working
        ("tm1c(EUCOMM)Wtsi", "targeted_unknown_effect"),
        # a lab's own targeted allele can be a knock-in or humanised gene
        ("tm2(EGFR)Wag", "targeted_unknown_effect"),
        ("tm1Zuk", "targeted_unknown_effect"),
        ("em1Maak", "endonuclease_unknown_effect"),
        ("Tg(OVE1B)Ove", "transgene_insertion"),
        ("Gt(ROSA)41Sor", "gene_trap"),
        ("hr", "spontaneous_induced_or_other"),
        ("m1Btlr", "spontaneous_induced_or_other"),
    ],
)
def test_classify_allele(allele, cls):
    assert mp.classify_allele(allele) == cls


def test_parse_model():
    hom = mp.parse_model("Far2<em1(IMPC)J> hom early", "Far2")
    assert hom["designed_null"] and hom["alleles"] == ["Far2<em1(IMPC)J>"]
    het = mp.parse_model("Abc<tm1b(KOMP)Wtsi>/Abc<+>", "Abc")
    assert het["designed_null"] and het["classes"] == ["designed_null"]
    # a homozygote counts its allele once
    spont = mp.parse_model("Hr<hr>/Hr<hr>", "Hr")
    assert not spont["designed_null"] and spont["classes"] == ["spontaneous_induced_or_other"]
    # compound with a non-designed allele is not a clean designed null
    mixed = mp.parse_model("Mpzl3<rc>/Mpzl3<tm1(KOMP)Mbp>", "Mpzl3")
    assert not mixed["designed_null"]
    # multi-gene allele
    multi = mp.parse_model("Ltb/Tnf<tm1Dvk>/Ltb/Tnf<tm1Dvk>", "Tnf")
    assert not multi["designed_null"] and multi["classes"] == ["other_or_multi_gene"]
    # hemizygous male
    assert mp.parse_model("Eda<Ta>/Y", "Eda")["alleles"] == ["Eda<Ta>"]
    bare = mp.parse_model("Mpv17/Mpv17", "Mpv17")
    assert not bare["parsed"] and bare["classes"] == ["no_allele_symbol"]


def _row(human, mouse, mgi, mp_id, label, models, classes=("integument phenotype",)):
    return {
        "targetInModel": mouse,
        "targetInModelMgiId": mgi,
        "targetInModelEnsemblId": "ENSMUSG" + mgi[-5:].zfill(11),
        "targetFromSourceId": human,
        "modelPhenotypeId": mp_id,
        "modelPhenotypeLabel": label,
        "biologicalModels": [
            {"allelicComposition": c, "geneticBackground": "B6", "id": i, "literature": lit}
            for c, i, lit in models
        ],
        "modelPhenotypeClasses": [{"id": "MP:0000001", "label": c} for c in classes],
    }


G1, G2, G3, G4 = (f"ENSG{n:011d}" for n in (1, 2, 3, 4))


@pytest.fixture
def genes():
    return pl.DataFrame({"gene_id": [G1, G2, G3, G4], "symbol": ["AAA", "BBB", "CCC", "DDD"]})


@pytest.fixture
def raw():
    null = "Aaa<em1(IMPC)J> hom early"
    rows = [
        # G1: designed null with alopecia, plus the same term through a second mouse gene
        _row(G1, "Aaa", "MGI:10001", "MP:0000414", "alopecia", [(null, "MGI:1", None)]),
        _row(
            G1,
            "Aaa2",
            "MGI:10002",
            "MP:0000414",
            "alopecia",
            [("Aaa2<bal>/Aaa2<bal>", "MGI:2", ["111", "222"])],
        ),
        _row(G1, "Aaa", "MGI:10001", "MP:0000427", "abnormal hair cycle", [(null, "MGI:1", None)]),
        # G2: spontaneous allele with long hair -> direction cannot be told
        _row(
            G2,
            "Bbb",
            "MGI:10003",
            "MP:0002881",
            "long hair",
            [("Bbb<go>/Bbb<go>", "MGI:3", ["333"]), ("Bbb<go>/Bbb<go>", "MGI:3", ["333"])],
        ),
        # G3: coat colour only -> kept, not counted
        _row(
            G3,
            "Ccc",
            "MGI:10004",
            "MP:0000371",
            "diluted coat color",
            [("Ccc<d>/Ccc<d>", "MGI:4", None)],
            classes=("pigmentation phenotype", "integument phenotype"),
        ),
        # G4: inner-ear "hair cell" and a non-hair term -> not selected at all
        _row(
            G4,
            "Ddd",
            "MGI:10005",
            "MP:0004362",
            "cochlear hair cell degeneration",
            [("Ddd<tm1Xyz>/Ddd<tm1Xyz>", "MGI:5", None)],
            classes=("hearing/vestibular/ear phenotype",),
        ),
        _row(
            G4,
            "Ddd",
            "MGI:10005",
            "MP:0001262",
            "decreased body weight",
            [("Ddd<tm1Xyz>/Ddd<tm1Xyz>", "MGI:5", None)],
            classes=("growth/size/body region phenotype",),
        ),
    ]
    return pl.DataFrame(rows, schema=mp.RAW_SCHEMA)


def test_build_terms(raw):
    terms, report = mp.build_terms(raw)
    assert dict(terms.select("mp_label", "category").iter_rows()) == {
        "alopecia": "hair_loss_or_absent",
        "abnormal hair cycle": "hair_cycle_abnormal",
        "long hair": "excess_or_long_hair",
        "diluted coat color": "pigment_only",
    }
    assert [t["mp_label"] for t in report["excluded_terms"]] == ["cochlear hair cell degeneration"]
    counted = dict(terms.select("mp_label", "counted").iter_rows())
    assert counted["diluted coat color"] is False and counted["alopecia"] is True
    assert dict(terms.select("mp_label", "n_human_genes").iter_rows())["alopecia"] == 1


def test_rollup_and_summary(raw, genes):
    l2g = pl.DataFrame(
        {
            "credible_set_id": ["cs1", "cs2", "cs3"],
            "gene_id": [G1, G1, G3],
            "l2g_score": [0.2, 0.9, 0.8],
        }
    )
    built = mp.build(raw, genes, l2g)
    rollup = built["rollup"]
    assert dict(rollup.schema) == mp.ROLLUP_SCHEMA
    assert rollup.height == 4  # two source rows for (G1, alopecia) collapse into one
    by_key = {(r["gene_id"], r["mp_label"]): r for r in rollup.iter_rows(named=True)}

    alo = by_key[(G1, "alopecia")]
    assert alo["symbol"] == "AAA"
    assert alo["mouse_gene"] == "Aaa|Aaa2" and alo["mouse_gene_mgi_id"] == "MGI:10001|MGI:10002"
    assert alo["n_models"] == 2 and alo["n_alleles"] == 2 and alo["n_models_designed_null"] == 1
    assert alo["allele_classes"] == "designed_null:1;spontaneous_induced_or_other:1"
    assert alo["n_pmids"] == 2 and alo["example_pmids"] == "111|222"
    assert alo["direction"] == mp.DIRECTION_LOSS
    assert alo["tier"] == "R3" and alo["evidence_kind"] == "mouse_genetic"
    assert alo["source"] == "Open Targets 26.12 mouse_phenotype (MGI/IMPC)"

    # a designed null does not give a direction to a category that has none
    assert by_key[(G1, "abnormal hair cycle")]["direction"] == mp.DIRECTION_UNCLEAR
    # excess hair in a spontaneous mutant: not claimed as loss of function
    long_hair = by_key[(G2, "long hair")]
    assert long_hair["direction"] == mp.DIRECTION_UNCLEAR
    assert long_hair["n_models"] == 1  # the same model id listed twice counts once
    assert by_key[(G3, "diluted coat color")]["counted"] is False
    assert G4 not in set(rollup["gene_id"])

    s = built["report"]["summary"]
    assert s["n_genes_any_hair_term"] == 3
    assert s["n_genes_counted"] == 2
    assert s["n_genes_only_uncounted_terms"] == 1
    assert s["genes_per_category"]["hair_loss_or_absent"] == 1
    assert s["genes_per_category"]["pigment_only"] == 1
    assert s["genes_per_direction"] == {mp.DIRECTION_LOSS: 1, mp.DIRECTION_EXCESS: 0}
    overlap = s["l2g_overlap"]
    assert overlap["n_counted_genes_with_l2g"] == 1  # G3 has L2G but only a pigment term
    assert overlap["n_any_hair_term_genes_with_l2g"] == 2
    top = overlap["top"][0]
    assert top["gene_id"] == G1 and top["max_l2g"] == 0.9 and top["best_credible_set_id"] == "cs2"
    assert top["phenotypes"] == "abnormal hair cycle; alopecia"
    assert built["report"]["n_source_human_genes_not_in_gene_index"] == 0


def test_designed_null_gives_excess_direction(genes):
    raw = pl.DataFrame(
        [
            _row(
                G2,
                "Bbb",
                "MGI:10003",
                "MP:0002881",
                "long hair",
                [("Bbb<tm1b(KOMP)Wtsi> hom early", None, None)],
            )
        ],
        schema=mp.RAW_SCHEMA,
    )
    rollup = mp.build(raw, genes)["rollup"]
    assert rollup["direction"].to_list() == [mp.DIRECTION_EXCESS]
    assert rollup["n_models"].to_list() == [1]  # a model without an id is still counted


def test_unknown_human_gene_fails(raw, genes):
    with pytest.raises(GeneIdError):
        mp.build(raw, genes.filter(pl.col("gene_id") != G1))


def test_hair_term_in_non_hair_class_fails(raw):
    bad = raw.vstack(
        pl.DataFrame(
            [
                _row(
                    G4,
                    "Ddd",
                    "MGI:10005",
                    "MP:9999999",
                    "abnormal hair widget",
                    [("Ddd<x>/Ddd<x>", "MGI:9", None)],
                    classes=("hearing/vestibular/ear phenotype",),
                )
            ],
            schema=mp.RAW_SCHEMA,
        )
    )
    with pytest.raises(mp.MousePhenotypeError, match="selected as a hair term"):
        mp.build_terms(bad)


def test_validate_raw_rejects_duplicates_and_schema(raw):
    with pytest.raises(mp.MousePhenotypeError, match="duplicate"):
        mp.validate_raw(raw.vstack(raw.head(1)))
    with pytest.raises(mp.MousePhenotypeError, match="schema"):
        mp.validate_raw(raw.drop("biologicalModels"))
