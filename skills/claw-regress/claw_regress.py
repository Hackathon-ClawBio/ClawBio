#!/usr/bin/env python3
"""claw-regress: regression and reproducibility testing for ClawBio skill runs.

Compares two output folders of the same skill (a baseline run and a candidate run)
and returns one verdict: PASS, DRIFT or FAIL.

    PASS   every output matches after masking timestamps/output paths and
           applying numeric tolerance (binary files may differ by bytes).
    DRIFT  the runs are intact, but outputs differ beyond tolerance
           (rows, cells, VCF sites or genotypes, report text, new files).
    FAIL   a run cannot be trusted or compared: a file listed in a run's own
           checksums.sha256 no longer matches it, a baseline output is missing
           from the candidate, a table lost a column, or a file is unreadable.

Usage:
    python skills/claw-regress/claw_regress.py --baseline RUN_A --candidate RUN_B --output OUT
    python skills/claw-regress/claw_regress.py --input PAIR_DIR --output OUT   # PAIR_DIR/{baseline,candidate}
    python skills/claw-regress/claw_regress.py --skill pharmgx --output OUT    # run a catalog demo twice
    python skills/claw-regress/claw_regress.py --demo --output OUT

The skill never executes a run's commands.sh. --skill only runs the demo command
that skills/catalog.json advertises, through ClawBio's own demo runner.
"""

from __future__ import annotations

import argparse
import csv
import difflib
import gzip
import hashlib
import json
import math
import re
import sys
import tempfile
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

_SKILL_DIR = Path(__file__).resolve().parent
_PROJECT_ROOT = _SKILL_DIR.parent.parent
if str(_PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(_PROJECT_ROOT))

SKILL_NAME = "claw-regress"
try:
    from clawbio.common.report import skill_version
    VERSION = skill_version(__file__)
except ImportError:  # standalone use outside the ClawBio repo
    VERSION = "unknown"
DEMO_PAIR = _SKILL_DIR / "example_data" / "synthetic_run_pair"

# Tolerance for numbers: equal if |a-b| <= ABS_TOL or |a-b| <= REL_TOL * max(|a|,|b|).
# Chosen to absorb last-bit float noise from library upgrades (cf. demo_runner.round_floats)
# while catching any change a reader of the report could see.
REL_TOL = 1e-9
ABS_TOL = 1e-12

MAX_CELL_CHANGES_LISTED = 500
MAX_DIFF_LINES = 40

TABLE_SUFFIXES = {".tsv": "\t", ".csv": ","}
VCF_SUFFIXES = (".vcf", ".vcf.gz")
TEXT_SUFFIXES = {".md", ".txt", ".html", ".log", ".sh", ".yml", ".yaml", ".bed", ".gff", ".gtf"}
# reproducibility/ holds replay paths and checksums that legitimately differ per run;
# its integrity is checked separately, its content is not compared.
IGNORED_DIRS = {"reproducibility", "__pycache__", ".git"}

PASS, DRIFT, FAIL = "PASS", "DRIFT", "FAIL"
_RANK = {PASS: 0, DRIFT: 1, FAIL: 2}

_TIMESTAMP = re.compile(r"\d{4}-\d{2}-\d{2}[T ]\d{2}:\d{2}(:\d{2})?([.,]\d+)?(Z|[+-]\d{2}:?\d{2})?")

DISCLAIMER = "*ClawBio is a research tool. Not a medical device.*"


# --------------------------------------------------------------------------- #
# Masking and numeric comparison
# --------------------------------------------------------------------------- #

def mask(text: str, run_dir: Path | None = None) -> str:
    """Remove what legitimately differs between two runs: the run's own folder path and timestamps.

    Mirrors clawbio.common.demo_runner.mask so claw-regress and the demo snapshot
    tests agree on what "the same output" means.
    """
    if run_dir is not None:
        for p in {str(run_dir), str(run_dir.resolve())}:
            text = text.replace(p, "<OUTPUT_DIR>")
    return _TIMESTAMP.sub("<TIMESTAMP>", text)


def to_number(value: Any) -> float | None:
    """Parse a cell as a float, or None when it is not a number. Booleans are not numbers."""
    if isinstance(value, bool):
        return None
    if isinstance(value, (int, float)):
        return float(value)
    if not isinstance(value, str):
        return None
    s = value.strip()
    if not s:
        return None
    try:
        return float(s)
    except ValueError:
        return None


def numbers_equal(a: float, b: float, rel_tol: float = REL_TOL, abs_tol: float = ABS_TOL) -> bool:
    """Tolerant float equality. NaN equals NaN (same missing value), inf equals only the same inf."""
    if math.isnan(a) or math.isnan(b):
        return math.isnan(a) and math.isnan(b)
    if math.isinf(a) or math.isinf(b):
        return a == b
    return math.isclose(a, b, rel_tol=rel_tol, abs_tol=abs_tol)


def values_equal(a: Any, b: Any, run_a: Path | None = None, run_b: Path | None = None) -> bool:
    """Compare two scalar values: numerically with tolerance when both are numbers, else as masked text."""
    na, nb = to_number(a), to_number(b)
    if na is not None and nb is not None:
        return numbers_equal(na, nb)
    return mask(str(a), run_a) == mask(str(b), run_b)


# --------------------------------------------------------------------------- #
# Run integrity
# --------------------------------------------------------------------------- #

def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_checksums(run_dir: Path) -> dict[str, Any]:
    """Check a run's files against its own reproducibility/checksums.sha256.

    Labels are paths relative to the run folder; older skills wrote bare file
    names, so a bare name is resolved when exactly one file in the run has it.
    """
    manifest = run_dir / "reproducibility" / "checksums.sha256"
    if not manifest.is_file():
        return {"present": False, "checked": 0, "ok": [], "mismatched": [], "missing": [], "ambiguous": []}
    ok, mismatched, missing, ambiguous = [], [], [], []
    for raw in manifest.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split(None, 1)
        if len(parts) != 2:
            continue
        expected, label = parts[0].lower(), parts[1].lstrip("*").strip()
        target = run_dir / label
        if not target.is_file() and "/" not in label:
            hits = [p for p in run_dir.rglob(label) if p.is_file()]
            if len(hits) > 1:
                ambiguous.append(label)
                continue
            target = hits[0] if hits else target
        if not target.is_file():
            missing.append(label)
        elif sha256_file(target) != expected:
            mismatched.append(label)
        else:
            ok.append(label)
    return {
        "present": True,
        "checked": len(ok) + len(mismatched) + len(missing) + len(ambiguous),
        "ok": ok,
        "mismatched": mismatched,
        "missing": missing,
        "ambiguous": ambiguous,
    }


def list_outputs(run_dir: Path) -> list[str]:
    """Relative POSIX paths of every compared file in a run, sorted (order-independent)."""
    out = []
    for p in run_dir.rglob("*"):
        if not p.is_file():
            continue
        rel = p.relative_to(run_dir)
        if rel.parts[0] in IGNORED_DIRS or any(part in IGNORED_DIRS for part in rel.parts):
            continue
        out.append(rel.as_posix())
    return sorted(out)


def file_kind(rel: str) -> str:
    low = rel.lower()
    if low.endswith(VCF_SUFFIXES):
        return "vcf"
    suffix = Path(low).suffix
    if suffix in TABLE_SUFFIXES:
        return "table"
    if suffix == ".json":
        return "json"
    if suffix in TEXT_SUFFIXES:
        return "text"
    return "binary"


# --------------------------------------------------------------------------- #
# Comparators. Each returns a FileResult.
# --------------------------------------------------------------------------- #

@dataclass
class FileResult:
    path: str
    kind: str
    status: str = PASS
    units: str = ""          # what was counted: rows, lines, keys, sites, bytes
    total: int = 0           # units in the larger of the two files
    changed: int = 0         # units that differ
    summary: str = "identical"
    details: dict[str, Any] = field(default_factory=dict)

    @property
    def changed_pct(self) -> float:
        return 100.0 * self.changed / self.total if self.total else (100.0 if self.changed else 0.0)


def read_table(path: Path) -> tuple[list[str], list[list[str]]]:
    delim = TABLE_SUFFIXES[path.suffix.lower()]
    with open(path, newline="", encoding="utf-8") as fh:
        rows = [r for r in csv.reader(fh, delimiter=delim)]
    rows = [r for r in rows if r and not (len(r) == 1 and not r[0].strip())]
    if not rows:
        return [], []
    return rows[0], rows[1:]


def choose_key(header: list[str], rows_a: list[list[str]], rows_b: list[list[str]]) -> int | None:
    """Index of the first column that uniquely identifies rows in both tables, or None (compare by position)."""
    for i, _ in enumerate(header):
        col_a = [r[i] if i < len(r) else "" for r in rows_a]
        col_b = [r[i] if i < len(r) else "" for r in rows_b]
        if col_a and len(set(col_a)) == len(col_a) and len(set(col_b)) == len(col_b) and all(col_a):
            return i
    return None


def compare_tables(rel: str, a: Path, b: Path, run_a: Path, run_b: Path) -> FileResult:
    res = FileResult(rel, "table", units="rows")
    hdr_a, rows_a = read_table(a)
    hdr_b, rows_b = read_table(b)
    removed_cols = [c for c in hdr_a if c not in hdr_b]
    added_cols = [c for c in hdr_b if c not in hdr_a]
    shared_cols = [c for c in hdr_a if c in hdr_b]

    # Key on a column both tables share; rows_b is re-ordered into hdr_a's column order for the check.
    key_name = None
    if not removed_cols:
        rows_b_aligned = [[(r[hdr_b.index(h)] if hdr_b.index(h) < len(r) else "") for h in hdr_a] for r in rows_b]
        key_idx = choose_key(hdr_a, rows_a, rows_b_aligned)
        key_name = hdr_a[key_idx] if key_idx is not None else None

    def keyed(rows: list[list[str]], hdr: list[str]) -> dict[str, dict[str, str]]:
        out = {}
        ki = hdr.index(key_name) if key_name is not None else None
        for n, r in enumerate(rows):
            rec = {h: (r[i] if i < len(r) else "") for i, h in enumerate(hdr)}
            k = r[ki] if ki is not None and ki < len(r) else f"row {n + 1}"
            out[k] = rec
        return out

    ka, kb = keyed(rows_a, hdr_a), keyed(rows_b, hdr_b)
    removed_rows = [k for k in ka if k not in kb]
    added_rows = [k for k in kb if k not in ka]
    cell_changes, within_tol, changed_rows = [], 0, set()
    for k in ka:
        if k not in kb:
            continue
        for c in shared_cols:
            va, vb = ka[k][c], kb[k][c]
            if va == vb:
                continue
            if values_equal(va, vb, run_a, run_b):
                within_tol += 1
                continue
            changed_rows.add(k)
            cell_changes.append({"file": rel, "row_key": k, "column": c, "baseline": va, "candidate": vb})

    res.total = max(len(rows_a), len(rows_b))
    res.changed = len(changed_rows) + len(removed_rows) + len(added_rows)
    res.details = {
        "key_column": key_name,
        "rows_baseline": len(rows_a),
        "rows_candidate": len(rows_b),
        "rows_removed": removed_rows,
        "rows_added": added_rows,
        "columns_removed": removed_cols,
        "columns_added": added_cols,
        "cells_changed": len(cell_changes),
        "cells_within_tolerance": within_tol,
        "cell_changes": cell_changes,
        "changed_columns": sorted({c["column"] for c in cell_changes}),
    }
    bits = []
    if removed_cols:
        res.status = FAIL
        bits.append(f"column(s) removed: {', '.join(removed_cols)}")
    if added_cols:
        bits.append(f"column(s) added: {', '.join(added_cols)}")
    if removed_rows:
        bits.append(f"{len(removed_rows)} row(s) removed")
    if added_rows:
        bits.append(f"{len(added_rows)} row(s) added")
    if cell_changes:
        bits.append(f"{len(cell_changes)} cell(s) changed in {len(changed_rows)} row(s)")
    if bits and res.status != FAIL:
        res.status = DRIFT
    if within_tol:
        bits.append(f"{within_tol} cell(s) equal within tolerance")
    res.summary = "; ".join(bits) if bits else "identical"
    return res


def flatten_json(obj: Any, prefix: str = "") -> dict[str, Any]:
    flat: dict[str, Any] = {}
    if isinstance(obj, dict):
        if not obj and prefix:
            flat[prefix] = {}
        for k, v in obj.items():
            flat.update(flatten_json(v, f"{prefix}.{k}" if prefix else str(k)))
    elif isinstance(obj, list):
        if not obj and prefix:
            flat[prefix] = []
        for i, v in enumerate(obj):
            flat.update(flatten_json(v, f"{prefix}[{i}]"))
    else:
        flat[prefix] = obj
    return flat


def compare_json(rel: str, a: Path, b: Path, run_a: Path, run_b: Path) -> FileResult:
    res = FileResult(rel, "json", units="keys")
    fa = flatten_json(json.loads(a.read_text(encoding="utf-8")))
    fb = flatten_json(json.loads(b.read_text(encoding="utf-8")))
    removed = sorted(set(fa) - set(fb))
    added = sorted(set(fb) - set(fa))
    changes = []
    for k in sorted(set(fa) & set(fb)):
        va, vb = fa[k], fb[k]
        if va == vb or values_equal(va, vb, run_a, run_b):
            continue
        changes.append({"key": k, "baseline": va, "candidate": vb})
    res.total = max(len(fa), len(fb))
    res.changed = len(removed) + len(added) + len(changes)
    res.details = {"keys_removed": removed, "keys_added": added, "values_changed": changes}
    bits = []
    if removed:
        bits.append(f"{len(removed)} key(s) removed")
    if added:
        bits.append(f"{len(added)} key(s) added")
    if changes:
        bits.append(f"{len(changes)} value(s) changed")
    if bits:
        res.status = DRIFT
        res.summary = "; ".join(bits)
    return res


def read_vcf(path: Path) -> tuple[list[str], dict[tuple[str, str, str, str], dict[str, Any]]]:
    """Parse a VCF into {(chrom, pos, ref, alt): {filter, gts}}. Multi-allelic ALTs are split per allele."""
    opener = gzip.open if path.name.lower().endswith(".gz") else open
    samples: list[str] = []
    sites: dict[tuple[str, str, str, str], dict[str, Any]] = {}
    with opener(path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                samples = line.rstrip("\n").split("\t")[9:]
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 8:
                continue
            chrom = f[0][3:] if f[0].lower().startswith("chr") else f[0]
            gts = {}
            if len(f) > 9:
                fmt = f[8].split(":")
                gi = fmt.index("GT") if "GT" in fmt else None
                for s, col in zip(samples, f[9:]):
                    vals = col.split(":")
                    gt = vals[gi] if gi is not None and gi < len(vals) else "."
                    gts[s] = gt.replace("|", "/")
            for alt in f[4].split(","):
                sites[(chrom, f[1], f[3].upper(), alt.upper())] = {"filter": f[6], "gts": gts}
    return samples, sites


def compare_vcfs(rel: str, a: Path, b: Path) -> FileResult:
    res = FileResult(rel, "vcf", units="sites")
    samples_a, sa = read_vcf(a)
    samples_b, sb = read_vcf(b)
    shared = sorted(set(sa) & set(sb))
    only_a = sorted(set(sa) - set(sb))
    only_b = sorted(set(sb) - set(sa))
    shared_samples = [s for s in samples_a if s in samples_b]
    filter_changed, gt_compared, gt_discordant, discordant_sites = [], 0, 0, set()
    for site in shared:
        if sa[site]["filter"] != sb[site]["filter"]:
            filter_changed.append(site)
        for s in shared_samples:
            ga, gb = sa[site]["gts"].get(s, "."), sb[site]["gts"].get(s, ".")
            gt_compared += 1
            if ga != gb:
                gt_discordant += 1
                discordant_sites.add(site)
    union = len(set(sa) | set(sb))
    jaccard = len(shared) / union if union else 1.0
    gt_concordance = 1.0 - gt_discordant / gt_compared if gt_compared else None
    changed_sites = set(only_a) | set(only_b) | set(filter_changed) | discordant_sites
    res.total = union
    res.changed = len(changed_sites)
    fmt = lambda s: f"{s[0]}:{s[1]} {s[2]}>{s[3]}"  # noqa: E731
    res.details = {
        "sites_baseline": len(sa),
        "sites_candidate": len(sb),
        "sites_shared": len(shared),
        "sites_baseline_only": [fmt(s) for s in only_a],
        "sites_candidate_only": [fmt(s) for s in only_b],
        "site_jaccard": round(jaccard, 6),
        "filter_changed": [fmt(s) for s in filter_changed],
        "samples_compared": shared_samples,
        "genotypes_compared": gt_compared,
        "genotypes_discordant": gt_discordant,
        "genotype_concordance": None if gt_concordance is None else round(gt_concordance, 6),
        "samples_removed": [s for s in samples_a if s not in samples_b],
        "samples_added": [s for s in samples_b if s not in samples_a],
    }
    bits = []
    if only_a:
        bits.append(f"{len(only_a)} site(s) lost")
    if only_b:
        bits.append(f"{len(only_b)} site(s) gained")
    if filter_changed:
        bits.append(f"FILTER changed at {len(filter_changed)} site(s)")
    if gt_discordant:
        bits.append(f"{gt_discordant}/{gt_compared} genotype(s) discordant")
    if res.details["samples_removed"] or res.details["samples_added"]:
        bits.append("sample columns differ")
    if bits:
        res.status = DRIFT
        res.summary = "; ".join(bits) + f" (site Jaccard {jaccard:.3f})"
    else:
        res.summary = f"identical ({len(shared)} sites, {gt_compared} genotypes)"
    return res


def compare_text(rel: str, a: Path, b: Path, run_a: Path, run_b: Path) -> FileResult:
    res = FileResult(rel, "text", units="lines")
    la = mask(a.read_text(encoding="utf-8"), run_a).splitlines()
    lb = mask(b.read_text(encoding="utf-8"), run_b).splitlines()
    sm = difflib.SequenceMatcher(a=la, b=lb, autojunk=False)
    changed = sum(max(i2 - i1, j2 - j1) for tag, i1, i2, j1, j2 in sm.get_opcodes() if tag != "equal")
    res.total = max(len(la), len(lb))
    res.changed = changed
    if changed:
        diff = list(difflib.unified_diff(la, lb, "baseline/" + rel, "candidate/" + rel, lineterm="", n=1))
        res.status = DRIFT
        res.summary = f"{changed} line(s) differ after masking timestamps and paths"
        res.details = {"diff": diff[:MAX_DIFF_LINES], "diff_truncated": len(diff) > MAX_DIFF_LINES}
    return res


def compare_binary(rel: str, a: Path, b: Path) -> FileResult:
    res = FileResult(rel, "binary", units="files", total=1)
    ha, hb = sha256_file(a), sha256_file(b)
    if ha != hb:
        # Figures and PDFs change bytes with library versions and embedded dates;
        # a byte change alone is reported, not counted as drift.
        res.summary = "bytes differ (not counted: figures/PDFs vary with library versions)"
        res.details = {"note": "binary_differs", "baseline_sha256": ha, "candidate_sha256": hb}
    return res


def compare_file(rel: str, run_a: Path, run_b: Path) -> FileResult:
    a, b = run_a / rel, run_b / rel
    kind = file_kind(rel)
    try:
        if kind == "table":
            return compare_tables(rel, a, b, run_a, run_b)
        if kind == "json":
            return compare_json(rel, a, b, run_a, run_b)
        if kind == "vcf":
            return compare_vcfs(rel, a, b)
        if kind == "text":
            return compare_text(rel, a, b, run_a, run_b)
        return compare_binary(rel, a, b)
    except (UnicodeDecodeError, json.JSONDecodeError, csv.Error, OSError, EOFError) as exc:
        return FileResult(rel, kind, status=FAIL, summary=f"unreadable: {type(exc).__name__}: {exc}")


# --------------------------------------------------------------------------- #
# Run comparison
# --------------------------------------------------------------------------- #

def worst(statuses: list[str]) -> str:
    return max(statuses, key=_RANK.__getitem__) if statuses else PASS


def compare_runs(run_a: Path, run_b: Path) -> dict[str, Any]:
    run_a, run_b = Path(run_a), Path(run_b)
    for label, run in (("baseline", run_a), ("candidate", run_b)):
        if not run.is_dir():
            raise FileNotFoundError(f"{label} run folder not found: {run.name}")

    integrity = {"baseline": verify_checksums(run_a), "candidate": verify_checksums(run_b)}
    files_a, files_b = set(list_outputs(run_a)), set(list_outputs(run_b))
    results: list[FileResult] = []
    for rel in sorted(files_a - files_b):
        results.append(FileResult(rel, file_kind(rel), status=FAIL, units="files", total=1, changed=1,
                                  summary="missing from candidate"))
    for rel in sorted(files_b - files_a):
        results.append(FileResult(rel, file_kind(rel), status=DRIFT, units="files", total=1, changed=1,
                                  summary="new in candidate"))
    for rel in sorted(files_a & files_b):
        results.append(compare_file(rel, run_a, run_b))
    results.sort(key=lambda r: r.path)

    reasons = []
    for label, chk in integrity.items():
        if chk["mismatched"] or chk["missing"]:
            reasons.append(f"{label} run fails its own checksums.sha256 "
                           f"({len(chk['mismatched'])} mismatched, {len(chk['missing'])} missing)")
    for r in results:
        if r.status == FAIL:
            reasons.append(f"{r.path}: {r.summary}")
    drift_files = [r for r in results if r.status == DRIFT]

    if reasons:
        verdict = FAIL
    elif drift_files:
        verdict = DRIFT
        reasons = [f"{r.path}: {r.summary}" for r in drift_files]
    else:
        verdict = PASS
    return {"verdict": verdict, "reasons": reasons, "integrity": integrity, "files": results}


# --------------------------------------------------------------------------- #
# Outputs
# --------------------------------------------------------------------------- #

STATUS_COLOR = {PASS: "#0aac23", DRIFT: "#fbb315", FAIL: "#dc3c3d"}  # dataviz status palette
TEXT_INK, MUTED_INK, GRID, BASELINE = "#0b0b0b", "#5c5c5c", "#e7e7e7", "#c2c2c2"
STATUS_ICON = {PASS: "PASS", DRIFT: "DRIFT", FAIL: "FAIL"}


def plot_drift_overview(results: list[FileResult], path: Path) -> Path | None:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return None
    rows = [r for r in results if r.kind != "binary" or r.status != PASS] or results
    if not rows:
        return None
    rows = rows[::-1]  # first file at the top
    fig, ax = plt.subplots(figsize=(8.5, 0.48 * len(rows) + 1.4), dpi=150)
    y = range(len(rows))
    vals = [min(r.changed_pct, 100.0) for r in rows]
    ax.barh(list(y), vals, height=0.56, color=[STATUS_COLOR[r.status] for r in rows],
            edgecolor="white", linewidth=2)
    for i, r in enumerate(rows):
        unit = f"{r.changed}/{r.total} {r.units}" if r.total else r.units
        ax.text(min(vals[i], 100.0) + 1.5, i, f"{STATUS_ICON[r.status]}  ·  {unit}",
                va="center", ha="left", fontsize=8, color=TEXT_INK)
    ax.set_yticks(list(y))
    ax.set_yticklabels([r.path for r in rows], fontsize=8, color=TEXT_INK)
    ax.set_xlim(0, 135)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xlabel("Share of units changed (%)", fontsize=8, color=MUTED_INK)
    ax.tick_params(axis="x", labelsize=8, colors=MUTED_INK)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color(BASELINE)
    ax.set_title("What changed between baseline and candidate, per output file",
                 fontsize=10, color=TEXT_INK, loc="left")
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path)
    plt.close(fig)
    return path


def plot_vcf_concordance(vcf_results: list[FileResult], path: Path) -> Path | None:
    if not vcf_results:
        return None
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return None
    r = vcf_results[0]
    d = r.details
    cats = ["Shared sites", "Baseline only", "Candidate only", "FILTER changed", "Genotypes discordant"]
    vals = [d["sites_shared"], len(d["sites_baseline_only"]), len(d["sites_candidate_only"]),
            len(d["filter_changed"]), d["genotypes_discordant"]]
    colors = ["#2a6fdb", STATUS_COLOR[DRIFT], STATUS_COLOR[DRIFT], STATUS_COLOR[DRIFT], STATUS_COLOR[DRIFT]]
    fig, ax = plt.subplots(figsize=(7.5, 3.2), dpi=150)
    ax.barh(cats[::-1], vals[::-1], height=0.56, color=colors[::-1], edgecolor="white", linewidth=2)
    for i, v in enumerate(vals[::-1]):
        ax.text(v + max(vals) * 0.02 + 0.1, i, str(v), va="center", fontsize=8, color=TEXT_INK)
    conc = d["genotype_concordance"]
    sub = f"site Jaccard {d['site_jaccard']:.3f}" + (f" · genotype concordance {conc:.3f}" if conc is not None else "")
    ax.set_title(f"{r.path}: {sub}", fontsize=10, color=TEXT_INK, loc="left")
    ax.tick_params(axis="y", length=0, labelsize=8, colors=TEXT_INK)
    ax.tick_params(axis="x", labelsize=8, colors=MUTED_INK)
    ax.grid(axis="x", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color(BASELINE)
    ax.set_xlim(0, max(vals) * 1.15 + 1)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path)
    plt.close(fig)
    return path


def _md_escape(s: Any) -> str:
    return str(s).replace("|", "\\|").replace("\n", " ")


def build_report(comp: dict[str, Any], labels: dict[str, str], figures: list[str]) -> str:
    v = comp["verdict"]
    files = comp["files"]
    counts = {s: sum(1 for r in files if r.status == s) for s in (PASS, DRIFT, FAIL)}
    lines = [
        "# claw-regress: Reproducibility Report",
        "",
        f"**Verdict: {v}**",
        "",
        f"- **Baseline**: `{labels['baseline']}`",
        f"- **Candidate**: `{labels['candidate']}`",
        f"- **Files compared**: {len(files)} ({counts[PASS]} PASS, {counts[DRIFT]} DRIFT, {counts[FAIL]} FAIL)",
        f"- **Numeric tolerance**: rel {REL_TOL:g}, abs {ABS_TOL:g}; timestamps and output paths masked",
        "",
        "## Why this verdict",
        "",
    ]
    if comp["reasons"]:
        lines += [f"- {_md_escape(r)}" for r in comp["reasons"]]
    else:
        lines.append("- Every output matches after masking and tolerance.")
    lines += ["", "## Run integrity (each run against its own `checksums.sha256`)", "",
              "| Run | Manifest | Checked | OK | Mismatched | Missing |", "|---|---|---|---|---|---|"]
    for label, chk in comp["integrity"].items():
        if chk["present"]:
            lines.append(f"| {label} | present | {chk['checked']} | {len(chk['ok'])} | "
                         f"{len(chk['mismatched'])} | {len(chk['missing'])} |")
        else:
            lines.append(f"| {label} | absent | 0 | - | - | - |")
    lines += ["", "## Per-file comparison", "", "| File | Kind | Status | Changed | Summary |", "|---|---|---|---|---|"]
    for r in files:
        changed = f"{r.changed}/{r.total} {r.units}" if r.total else "-"
        lines.append(f"| `{r.path}` | {r.kind} | {r.status} | {changed} | {_md_escape(r.summary)} |")
    for fig in figures:
        lines += ["", f"![{Path(fig).stem}]({fig})"]

    cell_changes = [c for r in files if r.kind == "table" for c in r.details.get("cell_changes", [])]
    if cell_changes:
        lines += ["", "## Changed table cells", "", "| File | Row | Column | Baseline | Candidate |", "|---|---|---|---|---|"]
        for c in cell_changes[:25]:
            lines.append(f"| `{c['file']}` | {_md_escape(c['row_key'])} | {_md_escape(c['column'])} | "
                         f"{_md_escape(c['baseline'])} | {_md_escape(c['candidate'])} |")
        if len(cell_changes) > 25:
            lines.append(f"\n{len(cell_changes) - 25} more in `tables/cell_changes.tsv`.")
    for r in files:
        if r.kind == "table" and (r.details.get("rows_removed") or r.details.get("rows_added")):
            lines += ["", f"### Row membership: `{r.path}`", ""]
            if r.details["rows_removed"]:
                lines.append(f"- Removed: {', '.join(map(str, r.details['rows_removed']))}")
            if r.details["rows_added"]:
                lines.append(f"- Added: {', '.join(map(str, r.details['rows_added']))}")
    for r in files:
        if r.kind == "vcf" and r.status != PASS:
            d = r.details
            lines += ["", f"## VCF concordance: `{r.path}`", "",
                      f"- Sites: {d['sites_shared']} shared, {len(d['sites_baseline_only'])} baseline-only, "
                      f"{len(d['sites_candidate_only'])} candidate-only (Jaccard {d['site_jaccard']:.3f})",
                      f"- Genotype concordance: {d['genotype_concordance']} over {d['genotypes_compared']} calls"]
            for name, key in (("Lost", "sites_baseline_only"), ("Gained", "sites_candidate_only"),
                              ("FILTER changed", "filter_changed")):
                if d[key]:
                    lines.append(f"- {name}: {', '.join(d[key][:20])}")
    for r in files:
        if r.kind == "text" and r.details.get("diff"):
            lines += ["", f"## Text diff: `{r.path}`", "", "```diff", *r.details["diff"], "```"]
            if r.details.get("diff_truncated"):
                lines.append("(diff truncated)")
    lines += ["", "## How to read this", "",
              "- **PASS**: safe to treat the candidate as a reproduction of the baseline.",
              "- **DRIFT**: both runs are intact but disagree. Decide whether the change is intended "
              "(new tool or database version) before accepting it.",
              "- **FAIL**: a run is corrupted, incomplete or changed shape; the comparison cannot be trusted.",
              "", DISCLAIMER, ""]
    return "\n".join(lines)


def write_tables(comp: dict[str, Any], out: Path) -> list[Path]:
    tdir = out / "tables"
    tdir.mkdir(parents=True, exist_ok=True)
    fc = tdir / "file_comparison.tsv"
    with open(fc, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["file", "kind", "status", "units", "total", "changed", "changed_pct", "summary"])
        for r in comp["files"]:
            w.writerow([r.path, r.kind, r.status, r.units, r.total, r.changed, f"{r.changed_pct:.2f}", r.summary])
    cc = tdir / "cell_changes.tsv"
    with open(cc, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["file", "row_key", "column", "baseline", "candidate"])
        n = 0
        for r in comp["files"]:
            for c in r.details.get("cell_changes", []):
                if n >= MAX_CELL_CHANGES_LISTED:
                    break
                w.writerow([c["file"], c["row_key"], c["column"], c["baseline"], c["candidate"]])
                n += 1
    return [fc, cc]


def _result_payload(comp: dict[str, Any]) -> dict[str, Any]:
    files = []
    for r in comp["files"]:
        d = dict(r.details)
        d.pop("cell_changes", None)  # in tables/cell_changes.tsv
        files.append({"path": r.path, "kind": r.kind, "status": r.status, "units": r.units,
                      "total": r.total, "changed": r.changed, "summary": r.summary, "details": d})
    return {"verdict": comp["verdict"], "reasons": comp["reasons"], "integrity": comp["integrity"], "files": files}


def write_outputs(comp: dict[str, Any], out: Path, labels: dict[str, str], argv: list[str]) -> dict[str, Path]:
    out.mkdir(parents=True, exist_ok=True)
    written: list[Path] = []
    figures = []
    f1 = plot_drift_overview(comp["files"], out / "figures" / "drift_overview.png")
    if f1:
        figures.append("figures/drift_overview.png")
        written.append(f1)
    f2 = plot_vcf_concordance([r for r in comp["files"] if r.kind == "vcf"], out / "figures" / "vcf_concordance.png")
    if f2:
        figures.append("figures/vcf_concordance.png")
        written.append(f2)
    written += write_tables(comp, out)
    report = out / "report.md"
    report.write_text(build_report(comp, labels, figures), encoding="utf-8")
    written.append(report)

    payload = _result_payload(comp)
    summary = {"verdict": comp["verdict"], "files_compared": len(comp["files"]),
               **{s.lower(): sum(1 for r in comp["files"] if r.status == s) for s in (PASS, DRIFT, FAIL)},
               "baseline": labels["baseline"], "candidate": labels["candidate"]}
    try:
        from clawbio.common.report import write_result_json
        result = write_result_json(out, SKILL_NAME, VERSION, summary, payload, status="ok", ok=True)
    except ImportError:  # standalone use outside the ClawBio repo
        result = out / "result.json"
        result.write_text(json.dumps({"status": "ok", "ok": True, "skill": SKILL_NAME, "version": VERSION,
                                      "completed_at": datetime.now(timezone.utc).isoformat(),
                                      "summary": summary, "data": payload}, indent=2, default=str))
    written.append(result)
    _write_repro_bundle(out, written, argv)
    return {"report": report, "result": result}


def _write_repro_bundle(out: Path, written: list[Path], argv: list[str]) -> None:
    repro = out / "reproducibility"
    repro.mkdir(parents=True, exist_ok=True)
    try:
        from clawbio.common.reproducibility import write_checksums, write_commands_sh, write_environment_yml
        cmd = " ".join(["python", "skills/claw-regress/claw_regress.py", *argv])
        write_commands_sh(out, cmd)
        write_environment_yml(out, "clawbio-claw-regress", pip_deps=["matplotlib>=3.8"])
        write_checksums(written, out, anchor=out)
    except ImportError:
        (repro / "commands.sh").write_text("#!/usr/bin/env bash\n" + " ".join(
            ["python", "skills/claw-regress/claw_regress.py", *argv]) + "\n")
        lines = [f"{sha256_file(p)}  {p.relative_to(out).as_posix()}" for p in written if p.exists()]
        (repro / "checksums.sha256").write_text("\n".join(lines) + "\n")


# --------------------------------------------------------------------------- #
# Modes
# --------------------------------------------------------------------------- #

def run_skill_twice(skill: str, workdir: Path) -> tuple[Path, Path]:
    """Run a skill's catalog demo twice into workdir/{baseline,candidate} via ClawBio's demo runner."""
    from clawbio.common.demo_runner import run_demo
    runs = []
    for label in ("baseline", "candidate"):
        target = workdir / label
        res = run_demo(skill, target)
        if not res["passed"]:
            raise RuntimeError(f"{skill} demo failed on the {label} run "
                               f"(exit {res['exit_code']}): {res['stderr_tail']}")
        runs.append(target)
    return runs[0], runs[1]


def _relabel(p: Path) -> str:
    """A path safe to print in a shared report: relative to the repo or cwd, else the folder name."""
    p = p.resolve()
    for base in (_PROJECT_ROOT, Path.cwd().resolve()):
        try:
            return p.relative_to(base).as_posix()
        except ValueError:
            continue
    return p.name


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    ap = argparse.ArgumentParser(description="Compare two ClawBio skill runs: PASS, DRIFT or FAIL.")
    ap.add_argument("--input", help="Folder holding baseline/ and candidate/ run folders")
    ap.add_argument("--baseline", help="Baseline run output folder")
    ap.add_argument("--candidate", help="Candidate run output folder")
    ap.add_argument("--skill", help="Run this skill's catalog demo twice and compare (determinism check)")
    ap.add_argument("--output", required=True, help="Report output folder")
    ap.add_argument("--demo", action="store_true", help="Compare the bundled synthetic run pair")
    ap.add_argument("--strict", action="store_true", help="Exit 1 on DRIFT or FAIL (for CI)")
    return ap.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    raw = list(sys.argv[1:] if argv is None else argv)
    args = parse_args(raw)
    out = Path(args.output)
    modes = sum(bool(x) for x in (args.demo, args.input, args.skill, args.baseline or args.candidate))
    if modes != 1:
        print("Give exactly one of --demo, --input, --skill, or --baseline with --candidate.", file=sys.stderr)
        return 2

    tmp = None
    if args.demo:
        run_a, run_b = DEMO_PAIR / "baseline", DEMO_PAIR / "candidate"
    elif args.input:
        pair = Path(args.input)
        run_a, run_b = pair / "baseline", pair / "candidate"
    elif args.skill:
        tmp = tempfile.TemporaryDirectory(prefix="claw-regress-")
        try:
            run_a, run_b = run_skill_twice(args.skill, Path(tmp.name))
        except (LookupError, RuntimeError) as exc:
            tmp.cleanup()
            print(f"claw-regress: cannot run '{args.skill}' twice: {exc}. "
                  "Use the skill's folder name as listed in skills/catalog.json.", file=sys.stderr)
            return 2
    else:
        if not (args.baseline and args.candidate):
            print("--baseline and --candidate must be given together.", file=sys.stderr)
            return 2
        run_a, run_b = Path(args.baseline), Path(args.candidate)

    try:
        comp = compare_runs(run_a, run_b)
        if args.skill:
            labels = {"baseline": f"{args.skill} demo, run 1", "candidate": f"{args.skill} demo, run 2"}
        else:
            labels = {"baseline": _relabel(run_a), "candidate": _relabel(run_b)}
        write_outputs(comp, out, labels, raw)
    except FileNotFoundError as exc:
        print(f"claw-regress: {exc}", file=sys.stderr)
        return 2
    finally:
        if tmp is not None:
            tmp.cleanup()

    print(f"claw-regress verdict: {comp['verdict']}")
    for r in comp["reasons"][:10]:
        print(f"  - {r}")
    print(f"Report: {out / 'report.md'}")
    if args.strict and comp["verdict"] != PASS:
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
