#!/usr/bin/env python3
"""Download CPIC allele definitions and population allele frequencies, with provenance.

Run once, commit the output. The gate then works offline, which matters if the
hackathon venue has no network.

    python skills/pgx-applicability-gate/reference/fetch_cpic_tables.py --probe
    python skills/pgx-applicability-gate/reference/fetch_cpic_tables.py

Writes, next to this script:
    alleles.tsv       gene, allele, clinical function  (what alleles exist at all)
    frequencies.tsv   gene, allele, population group, frequency, subject count
    PROVENANCE.json   every URL called, when, row counts and SHA-256 of each file

Standard library only. The CPIC API is a public PostgREST server and needs no key.

Note on 403: the API sits behind a CDN that rejects the default urllib
User-Agent. This script sends a browser User-Agent for that reason. If you still
get 403, run --probe and send the printed body; it distinguishes a CDN bot block
(HTML body) from a PostgREST permission error (JSON body).
"""

from __future__ import annotations

import argparse
import csv
import hashlib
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
TIMEOUT = 60
RETRIES = 3

HEADERS = {
    # urllib's default User-Agent is rejected by the CDN in front of the API.
    "User-Agent": ("Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) "
                   "AppleWebKit/537.36 (KHTML, like Gecko) "
                   "Chrome/122.0.0.0 Safari/537.36"),
    "Accept": "application/json",
    "Accept-Encoding": "identity",
}


def get(endpoint: str, params: dict) -> tuple[list[dict], str]:
    """GET one endpoint, returning (rows, the exact URL called). Retries on 429/5xx."""
    url = f"{API}/{endpoint}?" + urllib.parse.urlencode(params)
    last = None
    for attempt in range(1, RETRIES + 1):
        req = urllib.request.Request(url, headers=HEADERS)
        try:
            with urllib.request.urlopen(req, timeout=TIMEOUT) as resp:
                return json.loads(resp.read().decode("utf-8")), url
        except urllib.error.HTTPError as e:
            body = ""
            try:
                body = e.read().decode("utf-8", "replace")[:500]
            except Exception:
                pass
            last = (e.code, e.reason, body)
            if e.code in (429, 500, 502, 503, 504) and attempt < RETRIES:
                time.sleep(2 * attempt)
                continue
            break
        except urllib.error.URLError as e:
            last = (None, str(e.reason), "")
            if attempt < RETRIES:
                time.sleep(2 * attempt)
                continue
            break

    code, reason, body = last
    print(f"\nRequest failed: HTTP {code} {reason}", file=sys.stderr)
    print(f"URL: {url}", file=sys.stderr)
    if body:
        print(f"Body (first 500 chars):\n{body}", file=sys.stderr)
        if "<html" in body.lower() or "cloudflare" in body.lower():
            print("\nThe body is HTML, so a CDN blocked the request rather than the API "
                  "refusing it. Try again from a different network, or use --probe to "
                  "confirm with curl.", file=sys.stderr)
    raise SystemExit(1)


def probe() -> int:
    """One small request, printing exactly what comes back."""
    url = f"{API}/gene?symbol=eq.CYP2C9&select=symbol,name"
    print(f"GET {url}")
    req = urllib.request.Request(url, headers=HEADERS)
    try:
        with urllib.request.urlopen(req, timeout=TIMEOUT) as resp:
            print(f"HTTP {resp.status}")
            print(resp.read().decode("utf-8")[:500])
            print("\nOK - the API is reachable. Run without --probe to fetch everything.")
            return 0
    except urllib.error.HTTPError as e:
        body = e.read().decode("utf-8", "replace")[:1000]
        print(f"HTTP {e.code} {e.reason}\n{body}", file=sys.stderr)
        print("\nEquivalent curl, to check whether it is this script or the network:",
              file=sys.stderr)
        print(f"  curl -sS -D- -o/dev/null -A '{HEADERS['User-Agent'][:40]}...' '{url}'",
              file=sys.stderr)
        return 1
    except urllib.error.URLError as e:
        print(f"Could not connect: {e.reason}", file=sys.stderr)
        print("Check a proxy or VPN is not intercepting HTTPS.", file=sys.stderr)
        return 1


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_tsv(path: Path, fieldnames: list[str], rows: list[dict]) -> None:
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t",
                           extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for r in sorted(rows, key=lambda r: tuple(str(r.get(f) or "") for f in fieldnames[:3])):
            w.writerow(r)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--probe", action="store_true",
                    help="Make one small request and print the raw response, then stop")
    args = ap.parse_args(argv)
    if args.probe:
        return probe()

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
