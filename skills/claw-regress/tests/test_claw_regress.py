"""Tests for claw-regress."""

from __future__ import annotations

import hashlib
import json
import math
import shutil
import sys
from pathlib import Path

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

_SKILL_DIR = Path(__file__).resolve().parent.parent
_PROJECT_ROOT = _SKILL_DIR.parent.parent
for p in (_PROJECT_ROOT, _SKILL_DIR):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

import claw_regress as cr  # noqa: E402

DEMO = _SKILL_DIR / "example_data" / "synthetic_run_pair"


# --------------------------------------------------------------------------- helpers

def make_run(root: Path, files: dict[str, str], *, checksums: bool = True) -> Path:
    root.mkdir(parents=True, exist_ok=True)
    for rel, text in files.items():
        p = root / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(text, encoding="utf-8")
    if checksums:
        lines = [f"{hashlib.sha256((root / r).read_bytes()).hexdigest()}  {r}" for r in sorted(files)]
        (root / "reproducibility").mkdir(exist_ok=True)
        (root / "reproducibility" / "checksums.sha256").write_text("\n".join(lines) + "\n")
    return root


TABLE = "id\tvalue\tlabel\nv1\t0.5\tA\nv2\t1.25\tB\nv3\t3\tC\n"
VCF = (
    "##fileformat=VCFv4.2\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
    "chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n"
    "chr2\t200\t.\tC\tT,G\t50\tPASS\t.\tGT\t1|2\n"
)


# --------------------------------------------------------------------------- known answers

def test_demo_pair_is_drift_with_the_injected_changes():
    comp = cr.compare_runs(DEMO / "baseline", DEMO / "candidate")
    assert comp["verdict"] == cr.DRIFT
    by_path = {r.path: r for r in comp["files"]}

    table = by_path["tables/ranked_variants.tsv"]
    assert table.details["key_column"] == "variant_id"
    assert table.details["rows_removed"] == ["synth_v12"]
    assert {(c["row_key"], c["column"]) for c in table.details["cell_changes"]} == {
        ("synth_v04", "tier"), ("synth_v04", "score"), ("synth_v09", "tier"), ("synth_v09", "score")}
    assert table.details["cells_within_tolerance"] == 3  # last-bit float noise is not drift

    vcf = by_path["variants/filtered.vcf"]
    assert vcf.details["filter_changed"] == ["17:1717171 T>G"]
    assert vcf.details["genotypes_discordant"] == 1
    assert vcf.details["site_jaccard"] == 1.0

    assert by_path["figures/tier_counts.png"].status == cr.PASS  # bytes differ, not counted
    diff = "\n".join(by_path["report.md"].details["diff"])
    assert "-**Run completed" not in diff and "+**Run completed" not in diff  # timestamp line masked
    assert all(not chk["mismatched"] for chk in comp["integrity"].values())


def test_identical_runs_pass(tmp_path):
    a = make_run(tmp_path / "a", {"t.tsv": TABLE, "v.vcf": VCF, "report.md": "# R\nok\n"})
    b = tmp_path / "b"
    shutil.copytree(a, b)
    assert cr.compare_runs(a, b)["verdict"] == cr.PASS


def test_timestamps_paths_and_float_noise_pass(tmp_path):
    a = make_run(tmp_path / "a", {
        "report.md": f"Run at 2026-01-01T10:00:00Z\nOutput: {tmp_path / 'a'}\n",
        "t.tsv": TABLE,
        "result.json": json.dumps({"completed_at": "2026-01-01T10:00:00Z", "x": 0.1 + 0.2}),
    })
    b = make_run(tmp_path / "b", {
        "report.md": f"Run at 2026-06-30 23:59:59\nOutput: {tmp_path / 'b'}\n",
        "t.tsv": TABLE.replace("0.5", "0.5000000000000001"),
        "result.json": json.dumps({"completed_at": "2026-06-30T23:59:59+03:00", "x": 0.3}),
    })
    comp = cr.compare_runs(a, b)
    assert comp["verdict"] == cr.PASS, comp["reasons"]


def test_tampered_file_fails_integrity(tmp_path):
    a = make_run(tmp_path / "a", {"t.tsv": TABLE})
    b = tmp_path / "b"
    shutil.copytree(a, b)
    (b / "t.tsv").write_text(TABLE.replace("C", "Z"))  # edited after the run wrote its checksums
    comp = cr.compare_runs(a, b)
    assert comp["verdict"] == cr.FAIL
    assert comp["integrity"]["candidate"]["mismatched"] == ["t.tsv"]


def test_missing_output_fails_and_new_output_drifts(tmp_path):
    a = make_run(tmp_path / "a", {"t.tsv": TABLE, "extra.md": "x\n"})
    b = make_run(tmp_path / "b", {"t.tsv": TABLE})
    assert cr.compare_runs(a, b)["verdict"] == cr.FAIL
    assert cr.compare_runs(b, a)["verdict"] == cr.DRIFT


def test_removed_column_fails(tmp_path):
    a = make_run(tmp_path / "a", {"t.tsv": TABLE})
    b = make_run(tmp_path / "b", {"t.tsv": "id\tvalue\nv1\t0.5\nv2\t1.25\nv3\t3\n"})
    comp = cr.compare_runs(a, b)
    assert comp["verdict"] == cr.FAIL
    assert comp["files"][0].details["columns_removed"] == ["label"]


def test_vcf_chr_prefix_and_phasing_are_normalised(tmp_path):
    a = make_run(tmp_path / "a", {"v.vcf": VCF})
    b = make_run(tmp_path / "b", {"v.vcf": VCF.replace("chr1", "1").replace("chr2", "2").replace("1|2", "1/2")})
    assert cr.compare_runs(a, b)["verdict"] == cr.PASS


def test_multiallelic_alt_compared_per_allele(tmp_path):
    a = make_run(tmp_path / "a", {"v.vcf": VCF})
    b = make_run(tmp_path / "b", {"v.vcf": VCF.replace("T,G", "T")})
    r = cr.compare_runs(a, b)["files"][0]
    assert r.details["sites_baseline_only"] == ["2:200 C>G"]


def test_bare_filename_checksum_labels_resolve(tmp_path):
    run = make_run(tmp_path / "a", {"tables/t.tsv": TABLE}, checksums=False)
    digest = hashlib.sha256((run / "tables" / "t.tsv").read_bytes()).hexdigest()
    (run / "reproducibility").mkdir()
    (run / "reproducibility" / "checksums.sha256").write_text(f"{digest}  t.tsv\n")
    chk = cr.verify_checksums(run)
    assert chk["ok"] == ["t.tsv"] and not chk["missing"]


def test_unreadable_json_is_fail_not_crash(tmp_path):
    a = make_run(tmp_path / "a", {"result.json": "{}"})
    b = make_run(tmp_path / "b", {"result.json": "{not json"})
    assert cr.compare_runs(a, b)["verdict"] == cr.FAIL


# --------------------------------------------------------------------------- properties

finite = st.floats(allow_nan=False, allow_infinity=False, width=64)
any_float = finite | st.just(float("nan")) | st.just(float("inf")) | st.just(float("-inf"))


@given(any_float, any_float)
def test_numbers_equal_is_symmetric(a, b):
    assert cr.numbers_equal(a, b) == cr.numbers_equal(b, a)


@given(finite)
def test_nan_never_equals_a_number(x):
    assert not cr.numbers_equal(float("nan"), x)
    assert cr.numbers_equal(float("nan"), float("nan"))


@given(finite)
def test_a_number_equals_itself(x):
    assert cr.numbers_equal(x, x)


cell = st.text(alphabet="ACGT0123456789.", min_size=1, max_size=6)


@settings(deadline=None, max_examples=40)
@given(st.lists(st.tuples(cell, cell), min_size=1, max_size=8, unique_by=lambda t: t[0]), st.randoms())
def test_table_verdict_does_not_depend_on_row_order(rows, rnd):
    import tempfile
    body = ["id\tval"] + [f"k{i}_{k}\t{v}" for i, (k, v) in enumerate(rows)]
    shuffled = body[1:]
    rnd.shuffle(shuffled)
    with tempfile.TemporaryDirectory() as d:
        a = make_run(Path(d) / "a", {"t.tsv": "\n".join(body) + "\n"})
        b = make_run(Path(d) / "b", {"t.tsv": "\n".join([body[0], *shuffled]) + "\n"})
        assert cr.compare_runs(a, b)["verdict"] == cr.PASS


@given(finite, st.floats(min_value=0.01, max_value=1e6))
def test_real_change_is_never_masked_by_tolerance(x, delta):
    assert not cr.numbers_equal(x, x + delta * max(1.0, abs(x)))


# --------------------------------------------------------------------------- CLI and output contract

def test_demo_writes_output_contract(tmp_path):
    out = tmp_path / "out"
    assert cr.main(["--demo", "--output", str(out)]) == 0
    for rel in ("report.md", "result.json", "tables/file_comparison.tsv", "tables/cell_changes.tsv",
                "figures/drift_overview.png", "reproducibility/commands.sh",
                "reproducibility/environment.yml", "reproducibility/checksums.sha256"):
        assert (out / rel).is_file(), rel
    result = json.loads((out / "result.json").read_text())
    assert result["summary"]["verdict"] == "DRIFT"
    assert str(tmp_path) not in (out / "report.md").read_text()  # no absolute input paths in shared report
    # claw-regress's own output passes its own integrity check
    assert not cr.verify_checksums(out)["mismatched"]


def test_input_folder_mode_and_strict_exit(tmp_path):
    pair = tmp_path / "pair"
    shutil.copytree(DEMO, pair)
    assert cr.main(["--input", str(pair), "--output", str(tmp_path / "o1")]) == 0
    assert cr.main(["--input", str(pair), "--output", str(tmp_path / "o2"), "--strict"]) == 1


def test_mode_arguments_are_exclusive(tmp_path):
    assert cr.main(["--demo", "--skill", "x", "--output", str(tmp_path)]) == 2
    assert cr.main(["--baseline", "a", "--output", str(tmp_path)]) == 2


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    from inline_snapshot import snapshot
    from clawbio.common import demo_runner
    outputs = demo_runner.demo_outputs("claw-regress", tmp_path)
    assert outputs["tables/file_comparison.tsv"] == snapshot("""\
file	kind	status	units	total	changed	changed_pct	summary
figures/tier_counts.png	binary	PASS	files	1	0	0.00	bytes differ (not counted: figures/PDFs vary with library versions)
report.md	text	DRIFT	lines	13	4	30.77	4 line(s) differ after masking timestamps and paths
result.json	json	DRIFT	keys	8	5	62.50	5 value(s) changed
tables/ranked_variants.tsv	table	DRIFT	rows	12	3	25.00	1 row(s) removed; 4 cell(s) changed in 2 row(s); 3 cell(s) equal within tolerance
variants/filtered.vcf	vcf	DRIFT	sites	12	2	16.67	FILTER changed at 1 site(s); 1/24 genotype(s) discordant (site Jaccard 1.000)
""")
