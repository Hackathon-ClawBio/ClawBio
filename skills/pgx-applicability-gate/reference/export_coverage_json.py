#!/usr/bin/env python3
"""Export the panel-coverage analysis as a single JSON asset for a web client.

    python skills/pgx-applicability-gate/reference/export_coverage_json.py
    python .../export_coverage_json.py --out ../../../web/src/data/coverage.json

Build-time only. The web client imports the result and never calls the CPIC API,
so there is no network dependency at page load and no CDN to fail during a demo.
Regenerating is a deliberate act: re-run the two fetch scripts, then this.

The output carries its own provenance (source URLs, retrieval timestamps,
SHA-256 of each input), so a reviewer can trace any figure on screen back to the
CPIC request that produced it.

Shape:
    meta         generated, inputs + checksums, thresholds, caveats
    genes        gene symbols, panel rsIDs, CPIC allele counts
    populations  CPIC biogeographic group names
    coverage     one row per gene x population: covered range, unseen, verdict
    alleles      one row per gene x population x function-altering allele
    topMisses    the largest undetectable alleles, with the remedy for each

Standard library only.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import coverage_report as cov

HERE = Path(__file__).resolve().parent
DEFAULT_OUT = HERE / "coverage.json"

REMEDY = {
    cov.STRICT: None,
    cov.LENIENT: None,
    cov.NONE: "add_probe",
    cov.UNTYPEABLE: "different_assay",
}


def sha256(path: Path) -> str | None:
    return hashlib.sha256(path.read_bytes()).hexdigest() if path.is_file() else None


def provenance() -> dict:
    """Carry the fetch scripts' provenance through, so the asset is self-describing."""
    out = {}
    for name in ("PROVENANCE.json", "PROVENANCE_allele_variants.json"):
        p = HERE / name
        if p.is_file():
            try:
                d = json.loads(p.read_text(encoding="utf-8"))
                out[name] = {k: d[k] for k in ("source", "api_base", "retrieved_at", "genes")
                             if k in d}
            except json.JSONDecodeError:
                out[name] = {"error": "unreadable"}
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=str(DEFAULT_OUT), help="Output path")
    ap.add_argument("--top-misses", type=int, default=40,
                    help="How many ranked blind spots to include (default 40)")
    ap.add_argument("--indent", type=int, default=None,
                    help="Pretty-print with this indent; default is compact")
    args = ap.parse_args(argv)

    panel = cov.read_panel(cov.REPORTER)

    function: dict[str, dict[str, str]] = {}
    for r in cov.load("alleles.tsv"):
        function.setdefault(r["genesymbol"], {})[r["name"]] = \
            (r.get("clinicalfunctionalstatus") or "").strip().lower()

    grid: dict[str, dict[str, dict[str, str]]] = {}
    for r in cov.load("allele_variants.tsv"):
        grid.setdefault(r["genesymbol"], {}).setdefault(r["allele"], {})[r["dbsnpid"]] = \
            r.get("variantallele", "")
    defining = {gene: {a: cov.discriminating(defs, a) for a in defs}
                for gene, defs in grid.items()}

    rows = cov.build_allele_rows(panel, function, defining, cov.load("frequencies.tsv"))
    summary = cov.summarise(rows, panel, function)

    populations = sorted({r["population_group"] for r in rows})

    genes = []
    for gene in cov.GENES:
        known = function.get(gene, {})
        genes.append({
            "gene": gene,
            "panelRsids": sorted(panel.get(gene, set())),
            "cpicAlleles": len(known),
            "functionAlteringAlleles": sum(1 for s in known.values() if s in cov.ALTERED),
        })

    coverage = [{
        "gene": r["gene"],
        "population": r["population_group"],
        "coveredMin": r["covered_min"],
        "coveredMax": r["covered_max"],
        "unseen": r["unseen_min"],
        "carrierRisk": r["carrier_risk_unseen"],
        "alteredFreqTotal": r["altered_freq_total"],
        "verdict": r["verdict"],
    } for r in summary]

    alleles = [{
        "gene": r["gene"],
        "population": r["population_group"],
        "allele": r["allele"],
        "function": r["function"],
        "frequency": round(r["frequency"], 6),
        "subjectCount": int(r["subjectcount"]) if str(r["subjectcount"]).isdigit() else None,
        "detectable": r["detectable"],
        "definingRsids": [] if r["defining_rsids"].startswith("(")
                         else r["defining_rsids"].split(","),
        "missingRsids": [] if r["missing_rsids"] in ("-",) or r["missing_rsids"].startswith("(")
                        else r["missing_rsids"].split(","),
        "remedy": REMEDY[r["detectable"]],
    } for r in sorted(rows, key=lambda r: (r["gene"], r["population_group"], -r["frequency"]))]

    top = [a for a in sorted(alleles, key=lambda a: -a["frequency"])
           if a["remedy"] is not None][:args.top_misses]

    payload = {
        "meta": {
            "generated": datetime.now(timezone.utc).isoformat(),
            "source": "CPIC (Clinical Pharmacogenetics Implementation Consortium)",
            "panelSource": "ClawBio pharmgx-reporter PGX_SNPS",
            "provenance": provenance(),
            "inputChecksums": {
                name: sha256(HERE / name)
                for name in ("alleles.tsv", "frequencies.tsv", "allele_variants.tsv")
            },
            "thresholds": {
                "overconfidentAt": cov.OVERCONFIDENT_AT,
                "limitedAt": cov.LIMITED_AT,
                "note": "Chosen, not derived. Applied to 'unseen', the most "
                        "generous reading for the panel.",
            },
            "definitions": {
                "functionAltering": "CPIC clinical function of 'No function' or "
                                    "'Decreased function'. Uncertain and Unknown are excluded.",
                "coveredMin": "strict: every discriminating variant is genotyped",
                "coveredMax": "lenient: at least one discriminating variant is genotyped",
                "unseen": "share of function-altering allele frequency the panel cannot detect",
                "carrierRisk": "1-(1-unseen)^2, assuming Hardy-Weinberg. A population "
                               "estimate, not an individual probability.",
                "detectable": {
                    "strict": "exact allele identifiable",
                    "lenient": "carrier flagged, allele ambiguous",
                    "none": "has rsIDs, none on the panel",
                    "untypeable": "no rsID-based definition; needs copy-number or indel assay",
                },
                "remedy": {"add_probe": "genotyping these rsIDs would close the gap",
                           "different_assay": "no SNP panel can detect this allele"},
            },
            "caveats": [
                "Population averages from published studies; they describe CPIC "
                "biogeographic groups, not individuals.",
                "CPIC's curation draws on a literature that under-samples several of "
                "these groups, so these figures are a conservative floor.",
                "CYP2D6 gene duplications are not modelled; the deletion *5 is counted "
                "as untypeable.",
                "CPIC presents its biogeographic groups as a tool for representing broad "
                "differences in variant frequency, not a classification of human diversity.",
            ],
            "disclaimer": "Research tool. Not a medical device, and not clinical advice.",
        },
        "genes": genes,
        "populations": populations,
        "coverage": coverage,
        "alleles": alleles,
        "topMisses": top,
    }

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(payload, indent=args.indent,
                              separators=(",", ":") if args.indent is None else None) + "\n",
                   encoding="utf-8")
    kb = out.stat().st_size / 1024
    print(f"Wrote {out} ({kb:.0f} KB)")
    print(f"  {len(genes)} genes, {len(populations)} populations, "
          f"{len(coverage)} coverage rows, {len(alleles)} allele rows, "
          f"{len(top)} ranked misses")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
