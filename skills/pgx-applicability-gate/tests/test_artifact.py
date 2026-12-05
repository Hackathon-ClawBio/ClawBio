"""Tests for the app-facing coverage artifact.

`build_artifact` collapses the gene x population-group summary into one
range per gene, for a consumer that does not know the person's ancestry: the
span between the worst and best covered group, the worst verdict of any group,
and the alleles behind the gap. It is a pure function of rows already computed
by `summarise` and `build_allele_rows`, so these tests feed it literal rows
rather than touching CPIC or the reporter.

One integration test builds the artifact from the committed TSVs and pins the
headline CYP2C9 and DPYD figures, so a change in the reference data or in the
detectability rules cannot silently move what the app displays.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
SCRIPT = HERE.parent / "reference" / "coverage_report.py"

spec = importlib.util.spec_from_file_location("_coverage_report_under_test", SCRIPT)
cov = importlib.util.module_from_spec(spec)
sys.modules["_coverage_report_under_test"] = cov
spec.loader.exec_module(cov)


def summary_row(gene, group, **over):
    """A gene x group summary row in the shape `summarise` emits."""
    row = {
        "gene": gene,
        "population_group": group,
        "panel_rsids": 2,
        "cpic_alleles": 94,
        "altered_freq_total": 0.1,
        "seen_strict": 0.05,
        "seen_lenient": 0.05,
        "unseen_min": 0.05,
        "unseen_max": 0.05,
        "covered_min": 0.5,
        "covered_max": 0.5,
        "carrier_risk_unseen": 0.0975,
        "verdict": "OVERCONFIDENT",
    }
    row.update(over)
    return row


def allele_row(gene, group, allele, **over):
    """An allele row in the shape `build_allele_rows` emits."""
    row = {
        "gene": gene,
        "population_group": group,
        "allele": allele,
        "function": "no function",
        "frequency": 0.01,
        "subjectcount": "1000",
        "detectable": cov.NONE,
        "defining_rsids": "rs999",
        "panel_rsids_hit": "-",
        "missing_rsids": "rs999",
    }
    row.update(over)
    return row


def test_range_spans_the_worst_and_best_group():
    summary = [
        summary_row("CYP2C9", "European", covered_min=0.98, covered_max=0.98,
                    carrier_risk_unseen=0.008, verdict="SUPPORTED"),
        summary_row("CYP2C9", "Sub-Saharan African", covered_min=0.168,
                    covered_max=0.168, carrier_risk_unseen=0.227,
                    verdict="OVERCONFIDENT"),
    ]

    gene = cov.build_artifact(summary, [], {"CYP2C9": {"rs1", "rs2"}}, {})["genes"]["CYP2C9"]

    assert gene["covered_min"] == 0.168
    assert gene["covered_max"] == 0.98
    assert gene["carrier_risk_min"] == 0.008
    assert gene["carrier_risk_max"] == 0.227
    assert gene["groups_total"] == 2


def test_strict_and_lenient_widen_the_same_range():
    """covered_min comes from strict calling, covered_max from lenient."""
    summary = [summary_row("CYP2D6", "European", covered_min=0.459, covered_max=0.766)]

    gene = cov.build_artifact(summary, [], {"CYP2D6": {"rs1"}}, {})["genes"]["CYP2D6"]

    assert gene["covered_min"] == 0.459
    assert gene["covered_max"] == 0.766


def test_worst_verdict_wins_over_milder_groups():
    summary = [
        summary_row("TPMT", "European", verdict="SUPPORTED"),
        summary_row("TPMT", "Latino", verdict="LIMITED"),
        summary_row("TPMT", "Sub-Saharan African", verdict="OVERCONFIDENT"),
    ]

    gene = cov.build_artifact(summary, [], {"TPMT": {"rs1"}}, {})["genes"]["TPMT"]

    assert gene["worst_verdict"] == "OVERCONFIDENT"
    assert gene["groups_by_verdict"] == {
        "OVERCONFIDENT": 1,
        "LIMITED": 1,
        "SUPPORTED": 1,
    }


def test_group_with_no_altered_frequency_is_excluded_from_the_range():
    """covered_* is None when a group has no function-altering frequency at all."""
    summary = [
        summary_row("SLCO1B1", "Oceanian", covered_min=None, covered_max=None,
                    altered_freq_total=0.0, carrier_risk_unseen=0.0,
                    verdict="SUPPORTED"),
        summary_row("SLCO1B1", "European", covered_min=0.9, covered_max=0.95),
    ]

    gene = cov.build_artifact(summary, [], {"SLCO1B1": {"rs1"}}, {})["genes"]["SLCO1B1"]

    assert gene["covered_min"] == 0.9
    assert gene["covered_max"] == 0.95
    assert gene["groups_total"] == 2


def test_gene_with_no_measurable_group_reports_no_range():
    summary = [summary_row("SLCO1B1", "Oceanian", covered_min=None, covered_max=None,
                           altered_freq_total=0.0)]

    gene = cov.build_artifact(summary, [], {"SLCO1B1": {"rs1"}}, {})["genes"]["SLCO1B1"]

    assert gene["covered_min"] is None
    assert gene["covered_max"] is None


def test_top_unseen_lists_only_alleles_the_panel_cannot_reach():
    rows = [
        allele_row("CYP2C9", "European", "*2", detectable=cov.STRICT),
        allele_row("CYP2C9", "European", "*11", detectable=cov.LENIENT),
        allele_row("CYP2C9", "Sub-Saharan African", "*8", detectable=cov.NONE),
        allele_row("CYP2D6", "European", "*5", detectable=cov.UNTYPEABLE),
    ]

    artifact = cov.build_artifact(
        [summary_row("CYP2C9", "European"), summary_row("CYP2D6", "European")],
        rows, {"CYP2C9": {"rs1"}, "CYP2D6": {"rs2"}}, {},
    )

    assert [a["allele"] for a in artifact["genes"]["CYP2C9"]["top_unseen"]] == ["*8"]
    assert [a["allele"] for a in artifact["genes"]["CYP2D6"]["top_unseen"]] == ["*5"]


def test_top_unseen_ranks_by_frequency_and_caps_the_list():
    rows = [
        allele_row("CYP2C9", "Sub-Saharan African", "*small", frequency=0.001),
        allele_row("CYP2C9", "Sub-Saharan African", "*big", frequency=0.06),
        allele_row("CYP2C9", "Sub-Saharan African", "*mid", frequency=0.02),
    ]

    gene = cov.build_artifact([summary_row("CYP2C9", "Sub-Saharan African")], rows,
                              {"CYP2C9": {"rs1"}}, {}, top_unseen=2)["genes"]["CYP2C9"]

    assert [a["allele"] for a in gene["top_unseen"]] == ["*big", "*mid"]


def test_top_unseen_keeps_the_worst_group_frequency_and_names_the_groups():
    rows = [
        allele_row("CYP2C9", "European", "*8", frequency=0.002),
        allele_row("CYP2C9", "Sub-Saharan African", "*8", frequency=0.06),
    ]

    entry = cov.build_artifact([summary_row("CYP2C9", "European")], rows,
                               {"CYP2C9": {"rs1"}}, {})["genes"]["CYP2C9"]["top_unseen"][0]

    assert entry["max_frequency"] == 0.06
    assert entry["worst_group"] == "Sub-Saharan African"
    assert entry["groups"] == ["European", "Sub-Saharan African"]


def test_remedy_separates_a_missing_probe_from_a_different_assay():
    rows = [
        allele_row("CYP2C9", "Sub-Saharan African", "*8", detectable=cov.NONE,
                   missing_rsids="rs7900194,rs9332131"),
        allele_row("CYP2D6", "European", "*5", detectable=cov.UNTYPEABLE,
                   defining_rsids="(none on record)",
                   missing_rsids="(no rsID definition: needs CNV/indel assay)"),
    ]

    artifact = cov.build_artifact(
        [summary_row("CYP2C9", "Sub-Saharan African"), summary_row("CYP2D6", "European")],
        rows, {"CYP2C9": {"rs1"}, "CYP2D6": {"rs2"}}, {},
    )

    probe = artifact["genes"]["CYP2C9"]["top_unseen"][0]
    assay = artifact["genes"]["CYP2D6"]["top_unseen"][0]

    assert probe["remedy"] == "add_probe"
    assert probe["missing_rsids"] == ["rs7900194", "rs9332131"]
    assert assay["remedy"] == "different_assay"
    assert assay["missing_rsids"] == []


def test_artifact_carries_the_panel_and_thresholds_it_was_built_from():
    artifact = cov.build_artifact(
        [summary_row("CYP2C9", "European")], [],
        {"CYP2C9": {"rs1799853", "rs1057910"}, "TPMT": {"rs1800460"}}, {},
    )

    assert artifact["panel"]["rsids_total"] == 3
    assert artifact["panel"]["genes"]["CYP2C9"] == 2
    assert artifact["thresholds"] == {
        "overconfident_at": cov.OVERCONFIDENT_AT,
        "limited_at": cov.LIMITED_AT,
    }
    assert artifact["schema_version"] == 1


def test_panel_genes_the_analysis_does_not_measure_are_named():
    """A gene the reporter calls but this analysis never measured has no verdict."""
    artifact = cov.build_artifact(
        [summary_row("CYP2C9", "European")], [],
        {"CYP2C9": {"rs1"}, "VKORC1": {"rs9923231"}, "MTHFR": {"rs1801133"}}, {},
    )

    assert artifact["panel"]["genes_without_coverage"] == ["MTHFR", "VKORC1"]
    assert "VKORC1" not in artifact["genes"]


def test_provenance_is_passed_through_when_supplied():
    prov = {"api_base": "https://api.cpicpgx.org/v1", "retrieved_at": "2026-12-05T09:34:33Z"}

    artifact = cov.build_artifact([summary_row("CYP2C9", "European")], [],
                                  {"CYP2C9": {"rs1"}}, {}, provenance=prov)

    assert artifact["provenance"] == prov


def test_function_altering_allele_count_is_distinct_across_groups():
    rows = [
        allele_row("CYP2C9", "European", "*8"),
        allele_row("CYP2C9", "Sub-Saharan African", "*8"),
        allele_row("CYP2C9", "Sub-Saharan African", "*6"),
    ]

    gene = cov.build_artifact([summary_row("CYP2C9", "European")], rows,
                              {"CYP2C9": {"rs1"}}, {})["genes"]["CYP2C9"]

    assert gene["function_altering_alleles"] == 2


def test_built_from_the_committed_reference_data():
    """End-to-end over the committed TSVs: pins what the app would display."""
    panel, function, _defining, rows = cov.load_dataset()
    summary = cov.summarise(rows, panel, function)

    artifact = cov.build_artifact(summary, rows, panel, function)
    genes = artifact["genes"]

    assert sorted(genes) == sorted(cov.GENES)

    cyp2c9 = genes["CYP2C9"]
    assert cyp2c9["covered_min"] == pytest.approx(0.168, abs=1e-3)
    assert cyp2c9["carrier_risk_max"] == pytest.approx(0.227, abs=1e-3)
    assert cyp2c9["worst_verdict"] == "OVERCONFIDENT"
    assert cyp2c9["panel_rsids"] == 2
    assert cyp2c9["cpic_alleles"] == 94

    assert cyp2c9["groups_total"] == 9
    assert cyp2c9["groups_unmeasured"] == []

    # DPYD has a function-altering frequency on record for only 6 of the 9
    # groups, so its range speaks for 6. The artifact must name the other three
    # rather than let a consumer read the range as covering every ancestry.
    dpyd = genes["DPYD"]
    assert dpyd["covered_min"] == pytest.approx(0.0, abs=1e-6)
    assert dpyd["groups_total"] == 6
    assert len(dpyd["groups_unmeasured"]) == 3
    assert set(dpyd["groups_unmeasured"]) <= set(artifact["population_groups"])

    assert len(artifact["population_groups"]) == 9

    for gene in genes.values():
        assert gene["groups_total"] + len(gene["groups_unmeasured"]) == 9
        if gene["covered_min"] is not None:
            assert gene["covered_min"] <= gene["covered_max"]
