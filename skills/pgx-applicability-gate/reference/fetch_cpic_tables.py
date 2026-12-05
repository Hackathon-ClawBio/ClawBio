#!/usr/bin/env python3
"""Download CPIC allele definitions and population allele frequencies, with provenance.

Run once, commit the output. The gate then works offline, which matters if the
hackathon venue has no network.

    python skills/pgx-applicability-gate/reference/fetch_cpic_tables.py

Writes, next to this script:
    alleles.tsv       gene, allele, clinical function  (what alleles exist at all)
    frequencies.tsv   gene, allele, population group, frequency, subject count
    PROVENANCE.json   every URL called, when, row counts and SHA-256 of each file

Standard library only. The CPIC API is public and needs no key.
"""

from __future__ import annotations

import csv
import hashlib
import json
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

API = "https://api.cpicpgx.org/v1"
GENES = ["CYP2C9", "CYP2C19", "CYP2D6", "DPYD", "SLCO1B1", "TPMT"]
HERE = Path(__file__).resolve().parent
TIMEOUT = 60


def get(endpoint: str, params: dict) -> tuple[list[dict], str]:
    """GET one endpoint, returning (rows, the exact URL called)."""
    url = f"{API}/{endpoint}?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/122.0.0.0 Safari/537.36"})
    with urllib.request.urlopen(req, timeout=TIMEOUT) as resp:
        return json.loads(resp.read().decode("utf-8")), url


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_tsv(path: Path, fieldnames: list[str], rows: list[dict]) -> None:
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t",
                           extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for r in sorted(rows, key=lambda r: (r.get(fieldnames[0]) or "",
                                             r.get(fieldnames[1]) or "",
                                             str(r.get(fieldnames[2]) or ""))):
            w.writerow(r)


def main() -> int:
    calls: list[dict] = []
    allele_rows: list[dict] = []
    freq_rows: list[dict] = []

    for gene in GENES:
        rows, url = get("allele", {
            "genesymbol": f"eq.{gene}",
            "select": "genesymbol,name,clinicalfunctionalstatus",
        })
        calls.append({"url": url, "rows": len(rows)})
        allele_rows += rows
        print(f"{gene:8s} alleles      {len(rows):5d}")

        rows, url = get("population_frequency_view", {
            "genesymbol": f"eq.{gene}",
            "select": "genesymbol,name,population_group,freq_weighted_avg,subjectcount",
        })
        calls.append({"url": url, "rows": len(rows)})
        freq_rows += rows
        print(f"{gene:8s} frequencies  {len(rows):5d}")

    alleles = HERE / "alleles.tsv"
    freqs = HERE / "frequencies.tsv"
    write_tsv(alleles, ["genesymbol", "name", "clinicalfunctionalstatus"], allele_rows)
    write_tsv(freqs, ["genesymbol", "name", "population_group",
                      "freq_weighted_avg", "subjectcount"], freq_rows)

    provenance = {
        "source": "CPIC API (Clinical Pharmacogenetics Implementation Consortium)",
        "api_base": API,
        "retrieved_at": datetime.now(timezone.utc).isoformat(),
        "genes": GENES,
        "calls": calls,
        "files": {
            "alleles.tsv": {"sha256": sha256(alleles), "rows": len(allele_rows)},
            "frequencies.tsv": {"sha256": sha256(freqs), "rows": len(freq_rows)},
        },
        "note": "Regenerate with fetch_cpic_tables.py. Never hand-edit these files.",
    }
    (HERE / "PROVENANCE.json").write_text(json.dumps(provenance, indent=2) + "\n")

    print(f"\nWrote {alleles.name} ({len(allele_rows)} rows) and "
          f"{freqs.name} ({len(freq_rows)} rows) + PROVENANCE.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
