#!/usr/bin/env python3
"""How much of each gene's function-altering variation can the SNP panel actually see?

Compares CPIC's allele definitions against the rsIDs pharmgx-reporter genotypes,
and reports what share of function-altering allele frequency the panel can detect
per CPIC biogeographic group.

    # gene-level summary (default)
    python .../coverage_report.py

    # per-allele breakdown: what exactly is invisible, biggest first
    python .../coverage_report.py --alleles
    python .../coverage_report.py --alleles --gene CYP2C9 --group "Sub-Saharan African"

    # the largest single blind spots across every gene and group
    python .../coverage_report.py --top-misses 25

    # full allele-level table for the report / further analysis
    python .../coverage_report.py --tsv allele_coverage.tsv

Needs alleles.tsv, frequencies.tsv (fetch_cpic_tables.py) and
allele_variants.tsv (fetch_allele_variants.py).

Two decisions worth knowing before quoting any number from this:

1. Matching is at the VARIANT level, not the allele label. A panel genotypes
   rsIDs; a star allele is a combination of variants. TPMT *3A is defined by
   rs1800460 and rs1142345, both on the panel, so it is detectable even though
   "*3A" never appears in the panel's own list of names.

2. Detectability is a RANGE:
     strict   every variant defining the allele is genotyped (full haplotype
              resolution). Understates coverage.
     lenient  at least one defining variant is genotyped, so a carrier is
              flagged even if the exact allele is ambiguous. Overstates it.
   Verdicts use the lenient end, the most generous reading for the panel.

Only alleles CPIC marks "No function" or "Decreased function" are counted: an
allele of uncertain function is not evidence of a missed call. Frequencies are
CPIC weighted averages across published studies, so they describe populations,
not individuals.

Standard library only.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPORTER = HERE.parent.parent / "pharmgx-reporter" / "pharmgx_reporter.py"

GENES = ["CYP2C9", "CYP2C19", "CYP2D6", "DPYD", "SLCO1B1", "TPMT"]
ALTERED = {"no function", "decreased function"}

OVERCONFIDENT_AT = 0.02
LIMITED_AT = 0.005

_PANEL_RE = re.compile(r'"(rs\d+)":\s*\{\s*"gene":\s*"([A-Z0-9]+)"', re.MULTILINE)

STRICT, LENIENT, NONE, UNTYPEABLE = "strict", "lenient", "none", "untypeable"

# IUPAC ambiguity codes. CPIC's allele definition table is a grid: every allele
# carries a value at every position in the gene's definition set. A code wider
# than one base ("R" = A or G) marks a position the allele definition ignores,
# so it is not something a panel must genotype.
UNAMBIGUOUS = set("ACGT")


def discriminating(defs: dict[str, dict[str, str]], allele: str,
                   reference: str = "*1") -> set[str]:
    """rsIDs that actually distinguish `allele` from the reference allele.

    Two kinds of row in the definition grid are not requirements:
      - an ambiguity code (R, Y, N ...), which the definition ignores outright;
      - a base identical to the reference allele's base at the same position,
        which carries no information for telling the two apart.

    CYP2C19 *10 lists rs6413438=T and rs3758581=G, but *1 also carries G at
    rs3758581, so only rs6413438 discriminates. Counting both would demand the
    panel genotype a position that cannot change the call.
    """
    ref = defs.get(reference, {})
    out = set()
    for rsid, base in defs.get(allele, {}).items():
        b = (base or "").strip().upper()
        if len(b) != 1 or b not in UNAMBIGUOUS:
            continue
        if ref.get(rsid, "").strip().upper() == b:
            continue
        out.add(rsid)
    return out


def read_panel(path: Path) -> dict[str, set[str]]:
    """Extract {gene: {rsid, ...}} from pharmgx-reporter's PGX_SNPS table.

    Read from the reporter's source rather than copied here, so these figures
    cannot drift from the panel they describe.
    """
    if not path.is_file():
        raise SystemExit(f"Cannot find {path}. Run from the ClawBio repo.")
    panel: dict[str, set[str]] = {}
    for rsid, gene in _PANEL_RE.findall(path.read_text(encoding="utf-8")):
        panel.setdefault(gene, set()).add(rsid)
    if not panel:
        raise SystemExit(f"No PGX_SNPS entries found in {path.name}.")
    return panel


def load(name: str) -> list[dict]:
    path = HERE / name
    if not path.is_file():
        raise SystemExit(f"{name} not found. Run the fetch scripts first.")
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def build_allele_rows(panel, function, defining, freqs) -> list[dict]:
    """One row per (gene, population group, function-altering allele)."""
    rows = []
    for r in freqs:
        gene = r["genesymbol"]
        if gene not in GENES:
            continue
        allele = r["name"]
        fn = function.get(gene, {}).get(allele)
        if fn not in ALTERED:
            continue
        try:
            freq = float(r["freq_weighted_avg"] or 0)
        except ValueError:
            continue

        prs = panel.get(gene, set())
        rsids = defining.get(gene, {}).get(allele, set())
        if not rsids:
            # No rsID-based definition at all. CYP2D6*5 is the whole-gene
            # deletion and carries zero variant entries; it is detected by copy
            # number, not by genotyping a position. No SNP panel can reach it,
            # so adding probes would not help - which is a different message to
            # the user than "these specific probes are missing".
            detect = UNTYPEABLE
        elif rsids <= prs:
            detect = STRICT
        elif rsids & prs:
            detect = LENIENT
        else:
            detect = NONE

        rows.append({
            "gene": gene,
            "population_group": r["population_group"],
            "allele": allele,
            "function": fn,
            "frequency": freq,
            "subjectcount": r.get("subjectcount", ""),
            "detectable": detect,
            "defining_rsids": ",".join(sorted(rsids)) or "(none on record)",
            "panel_rsids_hit": ",".join(sorted(rsids & prs)) or "-",
            "missing_rsids": (",".join(sorted(rsids - prs)) or "-") if rsids
                             else "(no rsID definition: needs CNV/indel assay)",
        })
    return rows


def summarise(rows: list[dict], panel, function) -> list[dict]:
    """Aggregate allele rows up to gene x population group."""
    acc: dict[tuple[str, str], list[float]] = {}
    for r in rows:
        k = (r["gene"], r["population_group"])
        slot = acc.setdefault(k, [0.0, 0.0, 0.0])
        slot[0] += r["frequency"] if r["detectable"] == STRICT else 0.0
        slot[1] += r["frequency"] if r["detectable"] in (STRICT, LENIENT) else 0.0
        slot[2] += r["frequency"]

    out = []
    for (gene, group), (strict, lenient, total) in sorted(acc.items()):
        unseen_lo, unseen_hi = total - lenient, total - strict
        out.append({
            "gene": gene,
            "population_group": group,
            "panel_rsids": len(panel.get(gene, set())),
            "cpic_alleles": len(function.get(gene, {})),
            "altered_freq_total": round(total, 5),
            "seen_strict": round(strict, 5),
            "seen_lenient": round(lenient, 5),
            "unseen_min": round(unseen_lo, 5),
            "unseen_max": round(unseen_hi, 5),
            "covered_min": round(strict / total, 4) if total else None,
            "covered_max": round(lenient / total, 4) if total else None,
            "carrier_risk_unseen": round(1 - (1 - unseen_lo) ** 2, 4),
            "verdict": ("OVERCONFIDENT" if unseen_lo >= OVERCONFIDENT_AT
                        else "LIMITED" if unseen_lo >= LIMITED_AT
                        else "SUPPORTED"),
        })
    return out


def fmt_range(r: dict) -> str:
    if r["covered_min"] is None:
        return "n/a"
    if r["covered_min"] == r["covered_max"]:
        return f"{r['covered_min']:.1%}"
    return f"{r['covered_min']:.1%}-{r['covered_max']:.1%}"


def print_summary(summary, panel, function):
    print(f"{'gene':9s} {'population group':32s} {'covered':>15s} {'unseen':>8s} "
          f"{'carrier':>8s}  verdict")
    print("-" * 90)
    last = None
    for r in summary:
        if last and r["gene"] != last:
            print()
        last = r["gene"]
        print(f"{r['gene']:9s} {r['population_group'][:32]:32s} {fmt_range(r):>15s} "
              f"{r['unseen_min']:8.4f} {r['carrier_risk_unseen']:7.1%}  {r['verdict']}")
    print("\nPanel vs CPIC:")
    for gene in GENES:
        known = function.get(gene, {})
        altered = sum(1 for s in known.values() if s in ALTERED)
        print(f"  {gene:9s} panel genotypes {len(panel.get(gene, set())):2d} rsIDs   "
              f"CPIC lists {len(known):4d} alleles, {altered:3d} function-altering")
    print("\n'covered': strict (every defining variant genotyped) to lenient (at least one).")
    print("'carrier': share of people expected to carry >=1 undetectable altered allele,")
    print("           as 1-(1-unseen)^2. A population estimate, not an individual risk.")
    print(f"Thresholds: OVERCONFIDENT at unseen >= {OVERCONFIDENT_AT}, LIMITED at >= {LIMITED_AT}.")


def print_alleles(rows, top: int | None):
    """Per-allele breakdown, biggest frequency first within each gene x group."""
    label = {STRICT: "yes", LENIENT: "partial", NONE: "NO", UNTYPEABLE: "CNV/indel"}
    groups: dict[tuple[str, str], list[dict]] = {}
    for r in rows:
        groups.setdefault((r["gene"], r["population_group"]), []).append(r)

    for (gene, group), items in sorted(groups.items()):
        items.sort(key=lambda r: -r["frequency"])
        shown = items[:top] if top else items
        fixable = sum(r["frequency"] for r in items if r["detectable"] == NONE)
        structural = sum(r["frequency"] for r in items if r["detectable"] == UNTYPEABLE)
        print(f"\n{gene} - {group}   ({len(items)} altered-function alleles; "
              f"{fixable:.4f} missable by SNP, {structural:.4f} needs CNV/indel assay)")
        print(f"  {'allele':10s} {'freq':>8s} {'function':20s} {'detect':8s} missing rsIDs")
        print("  " + "-" * 76)
        for r in shown:
            print(f"  {r['allele'][:10]:10s} {r['frequency']:8.5f} "
                  f"{r['function'][:20]:20s} {label[r['detectable']]:8s} "
                  f"{r['missing_rsids'][:34]}")
        if top and len(items) > top:
            rest = sum(x["frequency"] for x in items[top:])
            print(f"  ... {len(items) - top} more, {rest:.5f} combined frequency")


def print_top_misses(rows, n: int):
    """The largest single blind spots anywhere in the data."""
    misses = sorted((r for r in rows if r["detectable"] in (NONE, UNTYPEABLE)),
                    key=lambda r: -r["frequency"])[:n]
    print(f"Largest undetectable alleles across all genes and groups (top {n})")
    print(f"{'gene':9s} {'allele':10s} {'population group':30s} {'freq':>8s}  {'why':10s} fix")
    print("-" * 100)
    for r in misses:
        why = "no probe" if r["detectable"] == NONE else "CNV/indel"
        fix = (f"add {r['missing_rsids'][:30]}" if r["detectable"] == NONE
               else "copy-number or indel assay")
        print(f"{r['gene']:9s} {r['allele'][:10]:10s} {r['population_group'][:30]:30s} "
              f"{r['frequency']:8.5f}  {why:10s} {fix}")


def load_dataset(reporter: Path | None = None):
    """Read the panel and the three CPIC tables into the shapes used throughout.

    Returns (panel, function, defining, allele_rows). Split out of main so the
    artifact builder and its tests can reach the same data without the CLI.
    """
    panel = read_panel(reporter or REPORTER)
    function: dict[str, dict[str, str]] = {}
    for r in load("alleles.tsv"):
        function.setdefault(r["genesymbol"], {})[r["name"]] = \
            (r.get("clinicalfunctionalstatus") or "").strip().lower()

    grid: dict[str, dict[str, dict[str, str]]] = {}
    for r in load("allele_variants.tsv"):
        grid.setdefault(r["genesymbol"], {}).setdefault(r["allele"], {})[r["dbsnpid"]] = \
            r.get("variantallele", "")
    # Reduce the grid to the variants that actually distinguish each allele from *1.
    defining: dict[str, dict[str, set[str]]] = {
        gene: {allele: discriminating(defs, allele) for allele in defs}
        for gene, defs in grid.items()
    }

    rows = build_allele_rows(panel, function, defining, load("frequencies.tsv"))
    return panel, function, defining, rows


# Worst first. A gene is reported at the severity of its worst group, because a
# consumer that does not know the person's ancestry cannot rule that group out.
_VERDICT_SEVERITY = ["OVERCONFIDENT", "LIMITED", "SUPPORTED"]

# Sentinels build_allele_rows writes into the rsID columns when there is nothing
# to name. They are prose for a human reading the TSV, not rsIDs.
_NOT_AN_RSID = {"-", "(none on record)", "(no rsID definition: needs CNV/indel assay)"}


def _rsid_list(cell: str) -> list[str]:
    return [p for p in (p.strip() for p in (cell or "").split(","))
            if p and p not in _NOT_AN_RSID]


def _unseen_alleles(rows: list[dict], limit: int) -> list[dict]:
    """Alleles no probe on the panel can reach, worst frequency first.

    `lenient` alleles are left out: one of their discriminating variants is on
    the panel, so a carrier is flagged even though the exact allele is
    ambiguous. Only `none` (rsIDs exist, none genotyped) and `untypeable` (no
    rsID definition at all) are invisible, which is the same generous reading
    the verdict uses.
    """
    by_allele: dict[str, dict] = {}
    for r in rows:
        if r["detectable"] not in (NONE, UNTYPEABLE):
            continue
        entry = by_allele.get(r["allele"])
        if entry is None:
            entry = {
                "allele": r["allele"],
                "function": r["function"],
                "max_frequency": r["frequency"],
                "worst_group": r["population_group"],
                "groups": {r["population_group"]},
                "remedy": "add_probe" if r["detectable"] == NONE else "different_assay",
                "missing_rsids": _rsid_list(r["missing_rsids"]),
            }
            by_allele[r["allele"]] = entry
            continue
        entry["groups"].add(r["population_group"])
        if r["frequency"] > entry["max_frequency"]:
            entry["max_frequency"] = r["frequency"]
            entry["worst_group"] = r["population_group"]

    out = sorted(by_allele.values(),
                 key=lambda e: (-e["max_frequency"], e["allele"]))[:limit]
    for entry in out:
        entry["groups"] = sorted(entry["groups"])
    return out


def read_provenance() -> dict | None:
    """The retrieval facts a consumer needs to show how old these figures are.

    Only the stable fields: when each table was fetched, from where, and the
    checksums the fetch recorded. Row counts and call URLs stay in the
    PROVENANCE files themselves.
    """
    out: dict[str, dict] = {}
    for key, name in (("cpic_tables", "PROVENANCE.json"),
                      ("allele_variants", "PROVENANCE_allele_variants.json")):
        path = HERE / name
        if not path.is_file():
            continue
        data = json.loads(path.read_text(encoding="utf-8"))
        entry = {k: data[k] for k in ("source", "api_base", "retrieved_at") if k in data}
        files = data.get("files")
        if isinstance(files, dict):
            entry["sha256"] = {f: v.get("sha256") for f, v in sorted(files.items())
                               if isinstance(v, dict)}
        out[key] = entry
    return out or None


def build_artifact(summary: list[dict], rows: list[dict], panel, function,
                   provenance: dict | None = None, top_unseen: int = 10) -> dict:
    """Collapse the gene x group summary into one range per gene.

    For a consumer with no ancestry input, a single figure per gene would be a
    choice of which group to privilege. This reports the span instead: the
    lowest strict coverage of any group, the highest lenient coverage of any
    group, and the worst verdict among them.

    Deliberately carries no build timestamp. The artifact is a pure function of
    the committed TSVs and the panel, so keeping it byte-stable lets CI diff a
    regenerated copy against the committed one and catch drift.
    """
    # Not every gene has a function-altering frequency on record for every
    # group: DPYD covers 6 of the 9. A range over 6 groups must not be read as
    # a range over all of them, so each gene names the groups it cannot speak
    # for. Absence of data there is not evidence of coverage.
    known_groups = sorted({r["population_group"] for r in rows}
                          | {r["population_group"] for r in summary})

    genes: dict[str, dict] = {}
    for row in summary:
        gene = row["gene"]
        slot = genes.setdefault(gene, {
            "panel_rsids": row["panel_rsids"],
            "cpic_alleles": row["cpic_alleles"],
            "function_altering_alleles": 0,
            "groups_total": 0,
            "groups_by_verdict": {v: 0 for v in _VERDICT_SEVERITY},
            "covered_min": None,
            "covered_max": None,
            "carrier_risk_min": None,
            "carrier_risk_max": None,
            "worst_verdict": None,
            "by_group": [],
            "top_unseen": [],
        })
        slot["groups_total"] += 1
        slot["groups_by_verdict"][row["verdict"]] += 1
        slot["by_group"].append({
            "population_group": row["population_group"],
            "covered_min": row["covered_min"],
            "covered_max": row["covered_max"],
            "carrier_risk_unseen": row["carrier_risk_unseen"],
            "verdict": row["verdict"],
        })

        # A group with no function-altering frequency on record carries no
        # coverage ratio at all; it must not drag the range down to zero.
        if row["covered_min"] is not None:
            lo, hi = slot["covered_min"], slot["covered_max"]
            slot["covered_min"] = row["covered_min"] if lo is None else min(lo, row["covered_min"])
            slot["covered_max"] = row["covered_max"] if hi is None else max(hi, row["covered_max"])
            risk = row["carrier_risk_unseen"]
            rlo, rhi = slot["carrier_risk_min"], slot["carrier_risk_max"]
            slot["carrier_risk_min"] = risk if rlo is None else min(rlo, risk)
            slot["carrier_risk_max"] = risk if rhi is None else max(rhi, risk)

    for gene, slot in genes.items():
        gene_rows = [r for r in rows if r["gene"] == gene]
        slot["function_altering_alleles"] = len({r["allele"] for r in gene_rows})
        slot["top_unseen"] = _unseen_alleles(gene_rows, top_unseen)
        slot["worst_verdict"] = next(
            (v for v in _VERDICT_SEVERITY if slot["groups_by_verdict"][v]), None)
        slot["by_group"].sort(key=lambda g: g["population_group"])
        measured = {g["population_group"] for g in slot["by_group"]}
        slot["groups_unmeasured"] = [g for g in known_groups if g not in measured]

    artifact = {
        "schema_version": 1,
        "panel": {
            "source": "/".join(REPORTER.parts[-3:]),
            "rsids_total": sum(len(v) for v in panel.values()),
            "genes": {g: len(v) for g, v in sorted(panel.items())},
            # The reporter genotypes more genes than this analysis measures.
            # For those, no verdict exists and none may be inferred: a consumer
            # must say "not assessed" rather than treat a missing entry as
            # adequate coverage.
            "genes_without_coverage": sorted(set(panel) - set(genes)),
        },
        "thresholds": {
            "overconfident_at": OVERCONFIDENT_AT,
            "limited_at": LIMITED_AT,
        },
        "population_groups": known_groups,
        "genes": dict(sorted(genes.items())),
    }
    if provenance is not None:
        artifact["provenance"] = provenance
    return artifact


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Panel coverage against CPIC allele definitions.")
    ap.add_argument("--alleles", action="store_true", help="Per-allele breakdown")
    ap.add_argument("--gene", help="Filter to one gene")
    ap.add_argument("--group", help="Filter to one population group (substring match)")
    ap.add_argument("--top", type=int, help="With --alleles, show only the N most frequent")
    ap.add_argument("--top-misses", type=int, metavar="N",
                    help="Rank the N largest undetectable alleles overall")
    ap.add_argument("--tsv", help="Write the full allele-level table to this path")
    ap.add_argument("--json", action="store_true", help="Emit the gene-level summary as JSON")
    ap.add_argument("--artifact", metavar="PATH",
                    help="Write the per-gene coverage ranges a consumer without "
                         "ancestry input needs (use - for stdout)")
    args = ap.parse_args(argv)

    panel, function, _defining, rows = load_dataset()

    if args.artifact:
        # Built from the whole dataset on purpose: a range over a filtered
        # subset of groups or genes would read as a range over all of them.
        if args.gene or args.group:
            raise SystemExit("--artifact covers every gene and group; drop --gene/--group.")
        artifact = build_artifact(summarise(rows, panel, function), rows, panel,
                                  function, provenance=read_provenance())
        text = json.dumps(artifact, indent=2, sort_keys=False) + "\n"
        if args.artifact == "-":
            print(text, end="")
        else:
            Path(args.artifact).write_text(text, encoding="utf-8")
            print(f"Wrote {args.artifact} ({len(artifact['genes'])} genes)")
        return 0

    if args.gene:
        rows = [r for r in rows if r["gene"].upper() == args.gene.upper()]
    if args.group:
        g = args.group.lower()
        rows = [r for r in rows if g in r["population_group"].lower()]
    if not rows:
        raise SystemExit("No rows match those filters.")

    if args.tsv:
        path = Path(args.tsv)
        fields = ["gene", "population_group", "allele", "function", "frequency",
                  "subjectcount", "detectable", "defining_rsids", "panel_rsids_hit",
                  "missing_rsids"]
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
            w.writeheader()
            for r in sorted(rows, key=lambda r: (r["gene"], r["population_group"],
                                                 -r["frequency"])):
                w.writerow(r)
        print(f"Wrote {path} ({len(rows)} rows)")
        if not (args.alleles or args.top_misses or args.json):
            return 0

    if args.top_misses:
        print_top_misses(rows, args.top_misses)
        return 0
    if args.alleles:
        print_alleles(rows, args.top)
        return 0

    summary = summarise(rows, panel, function)
    if args.json:
        print(json.dumps(summary, indent=2))
        return 0
    print_summary(summary, panel, function)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
