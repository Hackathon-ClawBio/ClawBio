#!/usr/bin/env python3
"""pgx-applicability-gate: does this pharmacogenomic report rest on evidence that was gathered?

Reads a pharmgx-reporter result.json and, for every gene call and every drug
recommendation derived from it, returns one of:

    SUPPORTED        the panel covers the variation that matters for this call
    LIMITED          partly covered; a carrier would be flagged but detail is missing
    OVERCONFIDENT    a confident "normal" call resting on alleles never genotyped
    CANNOT CONCLUDE  not enough data; the reporter already said so

The gate does not dispute any genotype. It asks a narrower question: of the
function-altering alleles CPIC knows for this gene, what share could this panel
have seen at all? When a "Normal Metabolizer" call comes from finding none of two
tested variants, and 34 function-altering alleles exist, the call is an absence
of evidence rather than evidence of absence.

Because that share depends on ancestry, and a result.json carries no ancestry,
every gene is reported across all CPIC biogeographic groups by default. Pass
--ancestry to foreground one; the others are still reported, because a person is
not always well described by one group.

    python skills/pgx-applicability-gate/pgx_applicability_gate.py \
        --input run/result.json --output /tmp/gate
    python .../pgx_applicability_gate.py --input run/result.json \
        --ancestry "Sub-Saharan African" --output /tmp/gate
    python .../pgx_applicability_gate.py --demo --output /tmp/gate_demo
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent
REFERENCE = SKILL_DIR / "reference"
PROJECT_ROOT = SKILL_DIR.parent.parent
for p in (PROJECT_ROOT, REFERENCE):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

import coverage_report as cov  # noqa: E402

SKILL_NAME = "pgx-applicability-gate"
try:
    from clawbio.common.report import skill_version
    VERSION = skill_version(__file__)
except Exception:  # outside the repo, or before SKILL.md exists
    VERSION = "unknown"

DEMO_RESULT = SKILL_DIR / "example_data" / "demo_pharmgx_result.json"
DISCLAIMER = "*ClawBio is a research tool. Not a medical device.*"

SUPPORTED, LIMITED, OVERCONFIDENT, CANNOT = \
    "SUPPORTED", "LIMITED", "OVERCONFIDENT", "CANNOT CONCLUDE"
_RANK = {SUPPORTED: 0, LIMITED: 1, OVERCONFIDENT: 2, CANNOT: 3}

# A diplotype of only reference alleles means the call was reached by finding
# none of the tested variants. That is the case where unseen alleles matter
# most, because nothing was found to anchor the call.
_REFERENCE_DIPLOTYPE = re.compile(r"^\s*\*1\s*/\s*\*1\b")


def is_confident(phenotype: str) -> bool:
    """The reporter prefixes every call it will not stand behind with 'Indeterminate'."""
    return not phenotype.strip().lower().startswith("indeterminate")


def is_reference_call(diplotype: str) -> bool:
    return bool(_REFERENCE_DIPLOTYPE.match(diplotype or ""))


def load_coverage() -> tuple[dict, list[dict]]:
    """Return (panel, allele rows) from the committed CPIC tables."""
    missing = [n for n in ("alleles.tsv", "frequencies.tsv", "allele_variants.tsv")
               if not (REFERENCE / n).is_file()]
    if missing:
        raise SystemExit(
            f"Reference tables missing: {', '.join(missing)}.\n"
            f"Run reference/fetch_cpic_tables.py then reference/fetch_allele_variants.py.")

    panel = cov.read_panel(cov.REPORTER)
    function: dict[str, dict[str, str]] = {}
    for r in cov.load("alleles.tsv"):
        function.setdefault(r["genesymbol"], {})[r["name"]] = \
            (r.get("clinicalfunctionalstatus") or "").strip().lower()
    grid: dict[str, dict[str, dict[str, str]]] = {}
    for r in cov.load("allele_variants.tsv"):
        grid.setdefault(r["genesymbol"], {}).setdefault(r["allele"], {})[r["dbsnpid"]] = \
            r.get("variantallele", "")
    defining = {g: {a: cov.discriminating(d, a) for a in d} for g, d in grid.items()}
    rows = cov.build_allele_rows(panel, function, defining, cov.load("frequencies.tsv"))
    return panel, rows


def gate_gene(gene: str, profile: dict, allele_rows: list[dict]) -> dict:
    """Verdict for one gene, per population group."""
    diplotype = profile.get("diplotype", "")
    phenotype = profile.get("phenotype", "")
    confident = is_confident(phenotype)
    reference_only = is_reference_call(diplotype)

    per_pop = {}
    for r in allele_rows:
        if r["gene"] != gene:
            continue
        g = per_pop.setdefault(r["population_group"],
                               {"total": 0.0, "seen": 0.0, "invisible": []})
        g["total"] += r["frequency"]
        if r["detectable"] in (cov.STRICT, cov.LENIENT):
            g["seen"] += r["frequency"]
        else:
            g["invisible"].append(r)

    populations = []
    for group, d in sorted(per_pop.items()):
        unseen = d["total"] - d["seen"]
        carrier = 1 - (1 - unseen) ** 2
        if not confident:
            verdict = CANNOT
        elif unseen >= cov.OVERCONFIDENT_AT:
            # A reference-only call is the acute case: nothing was found, and a
            # fifth of what could have been found was never looked for. A call
            # anchored on a variant that WAS found is downgraded one step.
            verdict = OVERCONFIDENT if reference_only else LIMITED
        elif unseen >= cov.LIMITED_AT:
            verdict = LIMITED
        else:
            verdict = SUPPORTED
        d["invisible"].sort(key=lambda r: (-r["frequency"], r["allele"]))
        populations.append({
            "population": group,
            "unseen": round(unseen, 5),
            "covered": round(d["seen"] / d["total"], 4) if d["total"] else None,
            "carrier_risk": round(carrier, 4),
            "verdict": verdict,
            "invisible_alleles": [{
                "allele": r["allele"],
                "function": r["function"],
                "frequency": round(r["frequency"], 5),
                "remedy": ("add_probe" if r["detectable"] == cov.NONE
                           else "different_assay"),
                "missing_rsids": [] if r["missing_rsids"].startswith("(")
                                 or r["missing_rsids"] == "-"
                                 else r["missing_rsids"].split(","),
            } for r in d["invisible"][:12]],
        })

    worst = max((p["verdict"] for p in populations), key=_RANK.__getitem__, default=CANNOT)
    best = min((p["verdict"] for p in populations), key=_RANK.__getitem__, default=CANNOT)
    return {
        "gene": gene,
        "diplotype": diplotype,
        "phenotype": phenotype,
        "call_is_confident": confident,
        "call_is_reference_only": reference_only,
        "verdict_worst_case": worst,
        "verdict_best_case": best,
        "ancestry_dependent": worst != best,
        "populations": populations,
    }


def gate_report(result: dict, allele_rows: list[dict], ancestry: str | None) -> dict:
    data = result.get("data", result)
    profiles = data.get("gene_profiles") or {}
    buckets = data.get("drug_recommendations") or {}

    genes = {}
    for gene, profile in profiles.items():
        if not any(r["gene"] == gene for r in allele_rows):
            continue  # no CPIC coverage data for this gene; stay silent rather than guess
        genes[gene] = gate_gene(gene, profile, allele_rows)

    chosen = None
    if ancestry:
        groups = {p["population"] for g in genes.values() for p in g["populations"]}
        matches = [g for g in groups if ancestry.lower() in g.lower()]
        if not matches:
            raise SystemExit(f"Unknown ancestry group '{ancestry}'. "
                             f"Known groups: {', '.join(sorted(groups))}")
        chosen = sorted(matches)[0]

    def verdict_for(gene: str) -> str:
        g = genes.get(gene)
        if not g:
            return ""
        if chosen:
            for p in g["populations"]:
                if p["population"] == chosen:
                    return p["verdict"]
        return g["verdict_worst_case"]

    drugs = []
    for bucket, items in buckets.items():
        for item in items:
            gene = item.get("gene", "")
            v = verdict_for(gene)
            if not v:
                continue
            drugs.append({
                "drug": item.get("drug", ""),
                "gene": gene,
                "reporter_classification": bucket,
                "gate_verdict": v,
                # The dangerous combination: the reporter says proceed as normal,
                # and the basis for "normal" was never gathered.
                "flagged": bucket == "standard" and v == OVERCONFIDENT,
            })
    drugs.sort(key=lambda d: (-_RANK[d["gate_verdict"]], d["gene"], d["drug"]))

    return {
        "ancestry_applied": chosen,
        "genes": genes,
        "drugs": drugs,
        "counts": {
            "genes_assessed": len(genes),
            "genes_overconfident": sum(1 for g in genes.values()
                                       if g["verdict_worst_case"] == OVERCONFIDENT),
            "genes_ancestry_dependent": sum(1 for g in genes.values()
                                            if g["ancestry_dependent"]),
            "drugs_assessed": len(drugs),
            "drugs_flagged": sum(1 for d in drugs if d["flagged"]),
        },
    }


# --------------------------------------------------------------------------- #
# Output
# --------------------------------------------------------------------------- #

VERDICT_COLOR = {SUPPORTED: "#0aac23", LIMITED: "#fbb315",
                 OVERCONFIDENT: "#dc3c3d", CANNOT: "#888780"}
TEXT_INK, MUTED_INK, GRID, BASELINE = "#0b0b0b", "#5c5c5c", "#e7e7e7", "#c2c2c2"


def plot_ancestry_dependence(genes: dict, path: Path) -> Path | None:
    """Carrier risk across populations, for the genes whose verdict depends on it."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return None
    shown = [g for g in genes.values() if g["call_is_confident"] and g["populations"]]
    if not shown:
        return None
    shown.sort(key=lambda g: (-max(p["carrier_risk"] for p in g["populations"]), g["gene"]))
    shown = shown[:4]

    fig, axes = plt.subplots(len(shown), 1, figsize=(8.5, 2.0 * len(shown) + 0.8),
                             dpi=150, squeeze=False)
    for ax, g in zip(axes[:, 0], shown):
        pops = sorted(g["populations"], key=lambda p: (-p["carrier_risk"], p["population"]))
        names = [p["population"][:28] for p in pops]
        vals = [p["carrier_risk"] * 100 for p in pops]
        colors = [VERDICT_COLOR[p["verdict"]] for p in pops]
        ax.barh(range(len(pops)), vals, height=0.6, color=colors,
                edgecolor="white", linewidth=2)
        ax.set_yticks(range(len(pops)))
        ax.set_yticklabels(names, fontsize=7.5, color=TEXT_INK)
        ax.invert_yaxis()
        ax.set_xlim(0, max(max(vals) * 1.25, 5))
        ax.tick_params(axis="x", labelsize=7.5, colors=MUTED_INK)
        ax.tick_params(axis="y", length=0)
        ax.grid(axis="x", color=GRID, linewidth=0.8)
        ax.set_axisbelow(True)
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
        ax.spines["bottom"].set_color(BASELINE)
        ax.set_title(f"{g['gene']}  ·  reported as {g['phenotype']}",
                     fontsize=9, color=TEXT_INK, loc="left")
    axes[-1, 0].set_xlabel(
        "Share of people expected to carry an allele this panel cannot detect (%)",
        fontsize=8, color=MUTED_INK)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path)
    plt.close(fig)
    return path


def _esc(s) -> str:
    return str(s).replace("|", "\\|").replace("\n", " ")


def build_report(gated: dict, source: str, figures: list[str]) -> str:
    c = gated["counts"]
    chosen = gated["ancestry_applied"]
    lines = [
        "# Applicability Gate Report",
        "",
        f"**Source report**: `{source}`",
        f"**Ancestry applied**: {chosen or 'none given — every group reported'}",
        f"**Genes assessed**: {c['genes_assessed']}  ·  "
        f"**ancestry-dependent**: {c['genes_ancestry_dependent']}  ·  "
        f"**overconfident somewhere**: {c['genes_overconfident']}",
        f"**Drug recommendations assessed**: {c['drugs_assessed']}  ·  "
        f"**flagged**: {c['drugs_flagged']}",
        "",
        "This gate does not dispute any genotype. It asks whether each call rests on",
        "evidence the panel was able to gather at all.",
        "",
    ]

    flagged = [d for d in gated["drugs"] if d["flagged"]]
    if flagged:
        lines += [
            "## Flagged: told to proceed as normal, on a basis never gathered",
            "",
            "These carry a standard-dose recommendation from a confident call that",
            "rests on alleles the panel does not test.",
            "",
            "| Drug | Gene | Reporter said | Gate |", "|---|---|---|---|",
        ]
        for d in flagged[:30]:
            lines.append(f"| {_esc(d['drug'])} | {d['gene']} | "
                         f"{d['reporter_classification']} | **{d['gate_verdict']}** |")
        if len(flagged) > 30:
            lines.append(f"\n{len(flagged) - 30} more in `tables/drug_verdicts.tsv`.")
        lines.append("")
    else:
        lines += ["## No flagged recommendations", "",
                  "No standard-dose recommendation rests on an overconfident call"
                  + (f" for {chosen}." if chosen else " in any population group."), ""]

    lines += ["## Gene calls", "",
              "| Gene | Diplotype | Reported phenotype | Best case | Worst case | Ancestry-dependent |",
              "|---|---|---|---|---|---|"]
    for g in sorted(gated["genes"].values(), key=lambda g: (-_RANK[g["verdict_worst_case"]], g["gene"])):
        lines.append(f"| {g['gene']} | `{_esc(g['diplotype'])}` | {_esc(g['phenotype'])} | "
                     f"{g['verdict_best_case']} | {g['verdict_worst_case']} | "
                     f"{'yes' if g['ancestry_dependent'] else 'no'} |")

    for fig in figures:
        lines += ["", f"![{Path(fig).stem}]({fig})"]

    for g in sorted(gated["genes"].values(), key=lambda g: (-_RANK[g["verdict_worst_case"]], g["gene"])):
        if g["verdict_worst_case"] in (SUPPORTED,):
            continue
        lines += ["", f"## {g['gene']} — reported as {_esc(g['phenotype'])}", ""]
        if not g["call_is_confident"]:
            lines.append("The reporter declined to call this gene. The gate agrees: "
                         "no dosing conclusion should be drawn.")
            continue
        if g["call_is_reference_only"]:
            lines.append("This call was reached by finding **none** of the tested "
                         "variants, so its reliability rests entirely on how much the "
                         "panel can see.")
        lines += ["", "| Population group | Covered | Unseen | Carriers affected | Verdict |",
                  "|---|---|---|---|---|"]
        for p in sorted(g["populations"], key=lambda p: (-p["carrier_risk"], p["population"])):
            covered = f"{p['covered']:.1%}" if p["covered"] is not None else "n/a"
            mark = " **<<**" if chosen and p["population"] == chosen else ""
            lines.append(f"| {_esc(p['population'])}{mark} | {covered} | {p['unseen']:.4f} | "
                         f"{p['carrier_risk']:.1%} | {p['verdict']} |")

        worst_pop = max(g["populations"], key=lambda p: (p["carrier_risk"], p["population"]))
        target = next((p for p in g["populations"] if p["population"] == chosen),
                      worst_pop) if chosen else worst_pop
        if target["invisible_alleles"]:
            lines += ["", f"**What this panel cannot see in {_esc(target['population'])}**", "",
                      "| Allele | Function | Frequency | What would detect it |",
                      "|---|---|---|---|"]
            for a in target["invisible_alleles"]:
                fix = (f"add {', '.join(a['missing_rsids'][:3])}"
                       if a["remedy"] == "add_probe" else
                       "copy-number or indel assay; no SNP panel reaches it")
                lines.append(f"| {_esc(a['allele'])} | {_esc(a['function'])} | "
                             f"{a['frequency']:.5f} | {_esc(fix)} |")

    lines += [
        "", "## How to read this", "",
        f"- **{SUPPORTED}** — the panel covers the variation that matters here.",
        f"- **{LIMITED}** — partly covered. A carrier would be flagged, but detail is missing.",
        f"- **{OVERCONFIDENT}** — a confident call resting on alleles never genotyped.",
        f"- **{CANNOT}** — not enough data. The reporter already said so; the gate agrees.",
        "",
        "Verdicts use the most generous reading of what the panel can detect, so nothing",
        "is flagged merely for lacking haplotype resolution. Frequencies are CPIC weighted",
        "averages describing biogeographic groups, not individuals; someone of mixed",
        "ancestry is not well described by any single row.",
        "", DISCLAIMER, "",
    ]
    return "\n".join(lines)


def write_tables(gated: dict, out: Path) -> list[Path]:
    tdir = out / "tables"
    tdir.mkdir(parents=True, exist_ok=True)
    written = []

    p = tdir / "gene_verdicts.tsv"
    with open(p, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["gene", "population", "diplotype", "phenotype", "covered",
                    "unseen", "carrier_risk", "verdict"])
        for g in gated["genes"].values():
            for pop in g["populations"]:
                w.writerow([g["gene"], pop["population"], g["diplotype"], g["phenotype"],
                            pop["covered"], pop["unseen"], pop["carrier_risk"],
                            pop["verdict"]])
    written.append(p)

    p = tdir / "drug_verdicts.tsv"
    with open(p, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["drug", "gene", "reporter_classification", "gate_verdict", "flagged"])
        for d in gated["drugs"]:
            w.writerow([d["drug"], d["gene"], d["reporter_classification"],
                        d["gate_verdict"], d["flagged"]])
    written.append(p)

    p = tdir / "invisible_alleles.tsv"
    with open(p, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["gene", "population", "allele", "function", "frequency",
                    "remedy", "missing_rsids"])
        for g in gated["genes"].values():
            for pop in g["populations"]:
                for a in pop["invisible_alleles"]:
                    w.writerow([g["gene"], pop["population"], a["allele"], a["function"],
                                a["frequency"], a["remedy"], ",".join(a["missing_rsids"])])
    written.append(p)
    return written


def write_outputs(gated: dict, out: Path, source: str, argv: list[str]) -> Path:
    out.mkdir(parents=True, exist_ok=True)
    written: list[Path] = []
    figures = []
    fig = plot_ancestry_dependence(gated["genes"], out / "figures" / "ancestry_dependence.png")
    if fig:
        figures.append("figures/ancestry_dependence.png")
        written.append(fig)
    written += write_tables(gated, out)

    report = out / "report.md"
    report.write_text(build_report(gated, source, figures), encoding="utf-8")
    written.append(report)

    summary = {"ancestry_applied": gated["ancestry_applied"], **gated["counts"]}
    payload = {"genes": gated["genes"], "drugs": gated["drugs"]}
    try:
        from clawbio.common.report import write_result_json
        res = write_result_json(out, SKILL_NAME, VERSION, summary, payload,
                                status="ok", ok=True)
    except ImportError:
        res = out / "result.json"
        res.write_text(json.dumps({"status": "ok", "ok": True, "skill": SKILL_NAME,
                                   "version": VERSION,
                                   "completed_at": datetime.now(timezone.utc).isoformat(),
                                   "summary": summary, "data": payload}, indent=2))
    written.append(res)

    repro = out / "reproducibility"
    repro.mkdir(parents=True, exist_ok=True)
    cmd = " ".join(["python", "skills/pgx-applicability-gate/pgx_applicability_gate.py", *argv])
    try:
        from clawbio.common.reproducibility import (write_checksums, write_commands_sh,
                                                    write_environment_yml)
        write_commands_sh(out, cmd)
        write_environment_yml(out, "clawbio-pgx-applicability-gate",
                              pip_deps=["matplotlib>=3.8"])
        write_checksums(written, out, anchor=out)
    except ImportError:
        import hashlib
        (repro / "commands.sh").write_text("#!/usr/bin/env bash\n" + cmd + "\n")
        (repro / "checksums.sha256").write_text("\n".join(
            f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(out).as_posix()}"
            for p in written if p.exists()) + "\n")
    return report


def main(argv: list[str] | None = None) -> int:
    raw = list(sys.argv[1:] if argv is None else argv)
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", help="pharmgx-reporter result.json")
    ap.add_argument("--output", required=True, help="Report output folder")
    ap.add_argument("--ancestry", help="Foreground one CPIC biogeographic group")
    ap.add_argument("--demo", action="store_true", help="Run on the bundled synthetic report")
    ap.add_argument("--strict", action="store_true",
                    help="Exit 1 if any recommendation is flagged (for CI)")
    args = ap.parse_args(raw)

    if args.demo:
        src = DEMO_RESULT
        if not src.is_file():
            raise SystemExit(f"Demo input missing: {src}")
    elif args.input:
        src = Path(args.input)
        if not src.is_file():
            raise SystemExit(f"Input not found: {src}")
    else:
        raise SystemExit("Give --input or --demo.")

    try:
        result = json.loads(src.read_text(encoding="utf-8"))
    except json.JSONDecodeError as e:
        raise SystemExit(f"{src.name} is not valid JSON: {e}")

    _, allele_rows = load_coverage()
    gated = gate_report(result, allele_rows, args.ancestry)
    report = write_outputs(gated, Path(args.output), src.name, raw)

    c = gated["counts"]
    print(f"Genes assessed: {c['genes_assessed']}  "
          f"(overconfident somewhere: {c['genes_overconfident']}, "
          f"ancestry-dependent: {c['genes_ancestry_dependent']})")
    print(f"Drug recommendations flagged: {c['drugs_flagged']}/{c['drugs_assessed']}")
    for d in [d for d in gated["drugs"] if d["flagged"]][:5]:
        print(f"  - {d['drug']} ({d['gene']}): reporter said "
              f"{d['reporter_classification']}, gate says {d['gate_verdict']}")
    print(f"Report: {report}")
    if args.strict and c["drugs_flagged"]:
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
