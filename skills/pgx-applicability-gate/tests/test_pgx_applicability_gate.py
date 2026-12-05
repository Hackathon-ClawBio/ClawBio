"""Tests for pgx-applicability-gate.

The reference CPIC tables are fetched, not committed as test data, so every test
points the coverage loader at small fixture tables in tests/fixtures/. That keeps
the suite independent of whether anyone has run the fetch scripts.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

_SKILL_DIR = Path(__file__).resolve().parent.parent
_PROJECT_ROOT = _SKILL_DIR.parent.parent
for p in (_PROJECT_ROOT, _SKILL_DIR, _SKILL_DIR / "reference"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

import coverage_report as cov  # noqa: E402
import pgx_applicability_gate as gate  # noqa: E402

FIXTURES = Path(__file__).resolve().parent / "fixtures"
DEMO_INPUT = _SKILL_DIR / "example_data" / "demo_pharmgx_result.json"


@pytest.fixture(autouse=True)
def fixture_tables(monkeypatch):
    """Read the small committed tables instead of whatever the fetch scripts wrote."""
    monkeypatch.setattr(cov, "HERE", FIXTURES)
    monkeypatch.setattr(gate, "REFERENCE", FIXTURES)


@pytest.fixture
def allele_rows():
    return gate.load_coverage()[1]


def profile(diplotype: str, phenotype: str) -> dict:
    return {"diplotype": diplotype, "phenotype": phenotype}


def report_with(profiles: dict, drugs: dict | None = None) -> dict:
    return {"data": {"gene_profiles": profiles,
                     "drug_recommendations": drugs or {}}}


# --------------------------------------------------------------- call classification

@pytest.mark.parametrize("phenotype,expected", [
    ("Normal Metabolizer", True),
    ("Poor Metabolizer", True),
    ("Indeterminate (not genotyped)", False),
    ("Indeterminate (incomplete coverage: 2/4 SNPs tested)", False),
    ("  indeterminate (unrecognised reference genome)", False),
])
def test_confidence_detection(phenotype, expected):
    assert gate.is_confident(phenotype) is expected


@pytest.mark.parametrize("diplotype,expected", [
    ("*1/*1", True),
    ("*1/*1 (3/4 SNPs tested)", True),
    ("*1 / *1", True),
    ("*1/*2", False),
    ("*2/*2", False),
    ("NOT_TESTED", False),
    ("", False),
])
def test_reference_only_detection(diplotype, expected):
    assert gate.is_reference_call(diplotype) is expected


# --------------------------------------------------------------- verdicts

def test_reference_only_call_is_overconfident_where_coverage_is_poor(allele_rows):
    g = gate.gate_gene("CYP2C9", profile("*1/*1", "Normal Metabolizer"), allele_rows)
    by_pop = {p["population"]: p for p in g["populations"]}
    assert by_pop["Sub-Saharan African"]["verdict"] == gate.OVERCONFIDENT
    assert by_pop["European"]["verdict"] == gate.SUPPORTED
    assert g["ancestry_dependent"] is True


def test_variant_anchored_call_is_downgraded_not_flagged(allele_rows):
    """Finding a variant anchors the call, so the same coverage yields LIMITED."""
    ref = gate.gate_gene("CYP2C9", profile("*1/*1", "Normal Metabolizer"), allele_rows)
    anchored = gate.gate_gene("CYP2C9", profile("*1/*2", "Intermediate Metabolizer"),
                              allele_rows)
    pop = "Sub-Saharan African"
    assert next(p for p in ref["populations"] if p["population"] == pop)["verdict"] \
        == gate.OVERCONFIDENT
    assert next(p for p in anchored["populations"] if p["population"] == pop)["verdict"] \
        == gate.LIMITED


def test_indeterminate_call_never_upgraded(allele_rows):
    """Whatever the coverage, a withheld call stays withheld."""
    g = gate.gate_gene("CYP2C9", profile("*1/*1", "Indeterminate (not genotyped)"),
                       allele_rows)
    assert {p["verdict"] for p in g["populations"]} == {gate.CANNOT}


def test_good_coverage_is_supported_everywhere(allele_rows):
    g = gate.gate_gene("CYP2C19", profile("*1/*2", "Intermediate Metabolizer"), allele_rows)
    assert all(p["verdict"] in (gate.SUPPORTED, gate.LIMITED) for p in g["populations"])


def test_invisible_alleles_name_their_remedy(allele_rows):
    g = gate.gate_gene("CYP2C9", profile("*1/*1", "Normal Metabolizer"), allele_rows)
    ssa = next(p for p in g["populations"] if p["population"] == "Sub-Saharan African")
    alleles = {a["allele"]: a for a in ssa["invisible_alleles"]}
    assert "*8" in alleles
    assert alleles["*8"]["remedy"] == "add_probe"
    assert "rs7900194" in alleles["*8"]["missing_rsids"]


def test_untypeable_allele_recommends_a_different_assay(allele_rows):
    g = gate.gate_gene("CYP2D6", profile("*1/*1", "Normal Metabolizer"), allele_rows)
    found = [a for p in g["populations"] for a in p["invisible_alleles"]
             if a["allele"] == "*5"]
    assert found, "CYP2D6*5 should appear as invisible"
    assert all(a["remedy"] == "different_assay" for a in found)
    assert all(a["missing_rsids"] == [] for a in found)


# --------------------------------------------------------------- ancestry handling

def test_default_reports_every_group(allele_rows):
    out = gate.gate_report(report_with({"CYP2C9": profile("*1/*1", "Normal Metabolizer")}),
                           allele_rows, None)
    assert out["ancestry_applied"] is None
    assert len(out["genes"]["CYP2C9"]["populations"]) >= 3


def test_ancestry_override_changes_drug_verdicts(allele_rows):
    drugs = {"standard": [{"drug": "Warfarin", "gene": "CYP2C9"}]}
    rep = report_with({"CYP2C9": profile("*1/*1", "Normal Metabolizer")}, drugs)

    ssa = gate.gate_report(rep, allele_rows, "Sub-Saharan African")
    eur = gate.gate_report(rep, allele_rows, "European")
    assert ssa["drugs"][0]["flagged"] is True
    assert eur["drugs"][0]["flagged"] is False
    # Worst case is used when no ancestry is given, so the default flags it.
    assert gate.gate_report(rep, allele_rows, None)["drugs"][0]["flagged"] is True


def test_unknown_ancestry_is_rejected_with_the_known_list(allele_rows):
    with pytest.raises(SystemExit) as e:
        gate.gate_report(report_with({"CYP2C9": profile("*1/*1", "Normal Metabolizer")}),
                         allele_rows, "Atlantis")
    assert "Atlantis" in str(e.value) and "European" in str(e.value)


def test_genes_without_coverage_data_are_skipped(allele_rows):
    out = gate.gate_report(report_with({"VKORC1": profile("*1/*1", "Normal")}),
                           allele_rows, None)
    assert out["genes"] == {}


# --------------------------------------------------------------- properties

@settings(deadline=None, max_examples=50)
@given(st.floats(min_value=0.0, max_value=1.0))
def test_carrier_risk_is_monotonic_in_unseen(u):
    risk = 1 - (1 - u) ** 2
    assert 0.0 <= risk <= 1.0
    assert risk >= u - 1e-12          # never understates the per-copy figure
    bigger = 1 - (1 - min(u + 0.01, 1.0)) ** 2
    assert bigger >= risk - 1e-12


@settings(deadline=None, max_examples=25)
@given(st.sampled_from(["*1/*1", "*1/*2", "*2/*3", "NOT_TESTED"]),
       st.sampled_from(["Normal Metabolizer", "Poor Metabolizer",
                        "Indeterminate (not genotyped)"]))
def test_indeterminate_dominates_any_diplotype(diplotype, phenotype):
    """No diplotype shape can turn a withheld call into a supported one."""
    rows = gate.load_coverage()[1]
    g = gate.gate_gene("CYP2C9", profile(diplotype, phenotype), rows)
    if not gate.is_confident(phenotype):
        assert {p["verdict"] for p in g["populations"]} == {gate.CANNOT}


# --------------------------------------------------------------- CLI / output contract

@pytest.mark.skipif(not DEMO_INPUT.is_file(), reason="demo input not present")
def test_demo_writes_output_contract(tmp_path, monkeypatch):
    out = tmp_path / "out"
    assert gate.main(["--demo", "--output", str(out)]) == 0
    for rel in ("report.md", "result.json", "tables/gene_verdicts.tsv",
                "tables/drug_verdicts.tsv", "tables/invisible_alleles.tsv",
                "reproducibility/commands.sh", "reproducibility/checksums.sha256"):
        assert (out / rel).is_file(), rel
    result = json.loads((out / "result.json").read_text())
    assert result["summary"]["genes_assessed"] >= 1
    assert str(tmp_path) not in (out / "report.md").read_text()


@pytest.mark.skipif(not DEMO_INPUT.is_file(), reason="demo input not present")
def test_strict_exits_nonzero_when_flagged(tmp_path):
    assert gate.main(["--demo", "--output", str(tmp_path / "a"), "--strict"]) == 1
    assert gate.main(["--demo", "--ancestry", "European",
                      "--output", str(tmp_path / "b"), "--strict"]) == 0


def test_missing_input_is_a_clean_error(tmp_path):
    with pytest.raises(SystemExit):
        gate.main(["--input", str(tmp_path / "nope.json"), "--output", str(tmp_path)])


def test_malformed_json_is_a_clean_error(tmp_path):
    bad = tmp_path / "bad.json"
    bad.write_text("{not json")
    with pytest.raises(SystemExit) as e:
        gate.main(["--input", str(bad), "--output", str(tmp_path / "o")])
    assert "valid JSON" in str(e.value)
