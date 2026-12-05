#!/usr/bin/env python3
"""Fetch which variants (rsIDs) define each CPIC allele.

Run after fetch_cpic_tables.py:
    python skills/pgx-applicability-gate/reference/fetch_allele_variants.py

Writes allele_variants.tsv: genesymbol, allele, dbsnpid, variantallele

Why this matters: a SNP panel genotypes rsIDs, not star-allele labels. A star
allele is a combination of variants, so an allele is detectable when the panel
covers the variants that define it. Matching on labels alone wrongly scores
TPMT *3A as invisible even though the panel carries both of its variants.

Standard library only.
"""

from __future__ import annotations

import csv
import json
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

API = "https://api.cpicpgx.org/v1"
GENES = ["CYP2C9", "CYP2C19", "CYP2D6", "DPYD", "SLCO1B1", "TPMT"]
HERE = Path(__file__).resolve().parent
TIMEOUT = 90

HEADERS = {
    # The CDN in front of the API rejects the default Python-urllib User-Agent.
    "User-Agent": ("Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) "
                   "AppleWebKit/537.36 (KHTML, like Gecko) "
                   "Chrome/122.0.0.0 Safari/537.36"),
    "Accept": "application/json",
}

SELECT = "name,genesymbol,allele_location_value(variantallele,sequence_location(dbsnpid))"


def get(gene: str) -> tuple[list[dict], str]:
    url = f"{API}/allele_definition?" + urllib.parse.urlencode(
        {"genesymbol": f"eq.{gene}", "select": SELECT})
    for attempt in range(1, 4):
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=TIMEOUT) as resp:
                return json.loads(resp.read().decode("utf-8")), url
        except urllib.error.HTTPError as e:
            body = e.read().decode("utf-8", "replace")[:400]
            if e.code in (429, 500, 502, 503, 504) and attempt < 3:
                time.sleep(2 * attempt)
                continue
            print(f"HTTP {e.code} {e.reason}\n{url}\n{body}", file=sys.stderr)
            raise SystemExit(1)
        except urllib.error.URLError as e:
            if attempt < 3:
                time.sleep(2 * attempt)
                continue
            print(f"Could not connect: {e.reason}", file=sys.stderr)
            raise SystemExit(1)
    raise SystemExit(1)


def main() -> int:
    rows: list[dict] = []
    calls: list[dict] = []
    for gene in GENES:
        data, url = get(gene)
        n = 0
        for allele in data:
            for alv in allele.get("allele_location_value") or []:
                loc = alv.get("sequence_location") or {}
                rsid = loc.get("dbsnpid")
                if not rsid:
                    continue  # indels and structural variants carry no rsID here
                rows.append({
                    "genesymbol": allele.get("genesymbol") or gene,
                    "allele": allele.get("name"),
                    "dbsnpid": rsid,
                    "variantallele": alv.get("variantallele") or "",
                })
                n += 1
        calls.append({"url": url, "alleles": len(data), "variant_rows": n})
        print(f"{gene:8s} alleles {len(data):4d}  allele-variant rows {n:5d}")

    out = HERE / "allele_variants.tsv"
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["genesymbol", "allele", "dbsnpid", "variantallele"],
                           delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in sorted(rows, key=lambda r: (r["genesymbol"], r["allele"], r["dbsnpid"])):
            w.writerow(r)

    prov = HERE / "PROVENANCE_allele_variants.json"
    prov.write_text(json.dumps({
        "source": "CPIC API allele_definition joined to sequence_location",
        "api_base": API,
        "retrieved_at": datetime.now(timezone.utc).isoformat(),
        "genes": GENES,
        "calls": calls,
        "rows": len(rows),
        "note": "Variants with no dbSNP id (indels, structural variants) are omitted.",
    }, indent=2) + "\n")

    print(f"\nWrote {out.name} ({len(rows)} rows) + {prov.name}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
