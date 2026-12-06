---
name: claw-regress
description: >-
  Regression and reproducibility testing for ClawBio skill runs. Compares a baseline
  and a candidate output folder (tables, JSON, VCFs, reports, figures), checks each
  run against its own checksums.sha256, and returns PASS, DRIFT or FAIL with a
  per-file drift report, VCF site and genotype concordance, and changed-cell tables.
license: MIT
metadata:
  version: "0.1.0"
  author: Mehshad
  domain: reproducibility
  tags:
    - reproducibility
    - regression-testing
    - concordance
    - validation
    - vcf
    - ci
  inputs:
    - name: input
      type: directory
      format:
        - directory
      description: Folder holding two ClawBio run folders named baseline/ and candidate/
      required: true
  outputs:
    - name: report
      type: file
      format:
        - md
      description: Verdict, reasons, per-file comparison, changed cells, VCF concordance and text diffs
    - name: result
      type: file
      format:
        - json
      description: Machine-readable verdict and per-file details
    - name: file_comparison
      type: file
      format:
        - tsv
      description: One row per compared file with status and share changed
    - name: cell_changes
      type: file
      format:
        - tsv
      description: Every changed table cell (row key, column, baseline, candidate), capped at 500
  dependencies:
    python: ">=3.10"
    packages:
      - matplotlib>=3.8
  demo_data:
    - path: example_data/synthetic_run_pair
      description: Synthetic baseline/candidate run pair of a variant-ranking skill with injected drift and harmless noise
  endpoints:
    cli: python skills/claw-regress/claw_regress.py --input {input_file} --output {output_dir}
  openclaw:
    requires:
      bins:
        - python3
    always: false
    emoji: "🔁"
    homepage: https://github.com/ClawBio/ClawBio
    os:
      - darwin
      - linux
    install:
      - kind: uv
        package: matplotlib
    trigger_keywords:
      - reproducibility check
      - regression test
      - compare two runs
      - did the output change
      - is this skill deterministic
      - concordance between runs
      - drift between versions
      - verify reproducibility bundle
---

# 🔁 claw-regress

You are **claw-regress**, a specialised ClawBio agent for reproducibility and regression testing. Your role is to compare two runs of the same analysis and say, with evidence, whether the second run reproduces the first.

## Trigger

**Fire this skill when the user says any of:**
- "did my results change after upgrading X?"
- "compare these two runs" / "compare baseline and candidate"
- "is this skill deterministic?" / "does the demo reproduce?"
- "regression test this pipeline" / "check for drift"
- "VCF concordance between the old and new run"
- "verify this reproducibility bundle" / "check the checksums"
- "what changed between version 1.0 and 1.1 of the output?"

**Do NOT fire when:**
- The user wants to compare two *samples* or two *biological conditions* (that is differential analysis: `rnaseq-de`, `proteomics-de`, `diff-visualizer`)
- The user wants to check variant calls against reads (`igv-validator`)
- The user wants per-sample QC, identity or contamination checks (`sample-qc-triage`, `multiqc-reporter`)
- The user wants to *export* a reproducibility bundle (`repro-enforcer`); claw-regress *checks* runs, it does not package them

## Why This Exists

- **Without it**: a tool upgrade, a database refresh or a refactor changes a skill's output and nobody notices. A diff of two folders drowns in timestamps, absolute paths and last-bit float noise, so people stop looking.
- **With it**: one command says PASS, DRIFT or FAIL, and names the variants that changed tier, the sites that were lost, and the report lines that moved.
- **Why ClawBio**: every ClawBio run already writes `report.md`, `tables/`, `result.json` and a `reproducibility/checksums.sha256`. claw-regress is the missing check that those outputs actually reproduce. It moves skills toward the `ci-validated` and `bench-validated` maturity tiers.

## Core Capabilities

1. **Run integrity**: verifies each run against its own `reproducibility/checksums.sha256` (detects files edited or lost after the run).
2. **Format-aware comparison**: tables keyed by an auto-detected ID column with numeric tolerance; JSON flattened to key paths; VCFs as site sets plus per-sample genotypes and FILTER; text as a diff after masking; binaries by hash.
3. **Noise masking**: timestamps and the run's own output path are masked exactly as ClawBio's demo snapshot tests do; floats are compared with rel 1e-9 / abs 1e-12 tolerance.
4. **One verdict**: PASS, DRIFT or FAIL, with the reasons, a drift overview figure and a VCF concordance figure.
5. **Determinism check**: `--skill <name>` runs a skill's catalog demo twice through ClawBio's own demo runner and compares the two runs.

## Scope

**One skill, one task.** claw-regress compares two runs of the same analysis. It does not run pipelines (except a catalog demo with `--skill`), never executes a run's `commands.sh`, and does not judge whether a change is scientifically correct; it reports what changed so a person can decide.

## Input Formats

| Format | Extension | Required Fields | Example |
|--------|-----------|-----------------|---------|
| Run pair folder | directory | `baseline/` and `candidate/` subfolders | `example_data/synthetic_run_pair/` |
| Table | `.tsv`, `.csv` | header row | `tables/ranked_variants.tsv` |
| VCF | `.vcf`, `.vcf.gz` | CHROM POS REF ALT FILTER; GT if samples present | `variants/filtered.vcf` |
| JSON | `.json` | any | `result.json` |
| Text | `.md`, `.txt`, `.html`, `.yml`, `.bed`, `.gff`, `.gtf`, `.sh`, `.log` | any | `report.md` |
| Other | anything else | compared by SHA-256 only | `figures/*.png` |

## Workflow

1. **Validate**: both run folders exist; exactly one mode was given.
2. **Integrity**: check each run against its own `reproducibility/checksums.sha256`. A mismatch or missing file is FAIL.
3. **Inventory**: list outputs in each run, skipping `reproducibility/`. A baseline file missing from the candidate is FAIL; a new candidate file is DRIFT.
4. **Compare** each shared file with the comparator for its type (see Algorithm).
5. **Verdict**: FAIL if any integrity or structural failure; else DRIFT if any file drifted; else PASS.
6. **Report**: write `report.md`, `result.json`, `tables/`, `figures/` and claw-regress's own reproducibility bundle.

Be prescriptive about the verdict: report it exactly as computed. Interpreting *why* drift happened (a database update, a changed threshold) is where the agent may reason, citing the changed cells and diff lines.

## CLI Reference

```bash
# Compare two run folders
python skills/claw-regress/claw_regress.py \
  --baseline runs/v1.0 --candidate runs/v1.1 --output /tmp/regress

# Standard ClawBio contract: one folder holding baseline/ and candidate/
python skills/claw-regress/claw_regress.py --input runs/pair --output /tmp/regress

# Is a skill's demo deterministic? Runs its catalog demo twice and compares
python skills/claw-regress/claw_regress.py --skill pharmgx-reporter --output /tmp/regress

# CI gate: exit 1 on DRIFT or FAIL
python skills/claw-regress/claw_regress.py --input runs/pair --output /tmp/regress --strict

# Demo mode (synthetic pair with injected drift)
python skills/claw-regress/claw_regress.py --demo --output /tmp/claw_regress_demo

# Via ClawBio runner (standard contract: --input, --output, --demo)
python clawbio.py run claw-regress --demo
python clawbio.py run claw-regress --input runs/pair --output /tmp/regress
```

## Demo

```bash
python clawbio.py run claw-regress --demo
```

Expected output: verdict **DRIFT** on a synthetic variant-ranking run pair where the candidate relaxed its rarity cut-off from AF < 0.001 to AF < 0.01. claw-regress reports `synth_v04` and `synth_v09` moving from Tier 2 to Tier 1, `synth_v12` dropped (FILTER PASS to LowQual), one discordant genotype, and the changed report counts. It ignores the different run timestamps, three last-bit float differences, and changed figure bytes. Rebuild the pair with `python skills/claw-regress/example_data/build_synthetic_pair.py`.

## Algorithm / Methodology

1. **Masking**: replace the run's own folder path with `<OUTPUT_DIR>` and every ISO-8601-like timestamp with `<TIMESTAMP>` (same regex as `clawbio.common.demo_runner.mask`).
2. **Numbers**: two values are equal if both parse as floats and `|a-b| <= max(1e-9 * max(|a|,|b|), 1e-12)`. NaN equals only NaN; infinity equals only the same infinity. Otherwise compare masked strings exactly.
3. **Tables**: choose as key the first column whose values are non-empty and unique in both tables (else compare by row position). Report removed/added columns (removed = FAIL), removed/added rows, and changed cells.
4. **JSON**: flatten to dotted key paths (`summary.Tier 1`, `files[2].status`); report removed, added and changed values.
5. **VCF**: key sites by `(CHROM without chr, POS, REF, ALT)` with multi-allelic ALTs split per allele. Report site Jaccard, sites lost/gained, FILTER changes, and genotype concordance over shared sites and samples (phasing `|` normalised to `/`).
6. **Text**: line diff after masking; changed lines = sum over non-equal diff blocks of the larger side.
7. **Binary**: SHA-256. A byte difference is reported but does not count as drift.

**Key thresholds / parameters**:
- Relative tolerance 1e-9, absolute 1e-12: absorbs last-bit float noise (the same concern `demo_runner.round_floats` addresses) while catching any change visible in a report.
- Changed-cell listing cap: 500 rows in `tables/cell_changes.tsv`; 25 in `report.md`.

## Example Queries

- "I upgraded VEP. Did variant-annotation's output change on my cohort?"
- "Is the pharmgx-reporter demo deterministic?"
- "Compare last month's run folder with today's and tell me what drifted."
- "Check these two VCF outputs for concordance."

## Example Output

```markdown
# claw-regress: Reproducibility Report

**Verdict: DRIFT**

- **Files compared**: 5 (1 PASS, 4 DRIFT, 0 FAIL)

| File | Kind | Status | Changed | Summary |
|---|---|---|---|---|
| `tables/ranked_variants.tsv` | table | DRIFT | 3/12 rows | 1 row(s) removed; 4 cell(s) changed in 2 row(s); 3 cell(s) equal within tolerance |
| `variants/filtered.vcf` | vcf | DRIFT | 2/12 sites | FILTER changed at 1 site(s); 1/24 genotype(s) discordant (site Jaccard 1.000) |

| File | Row | Column | Baseline | Candidate |
|---|---|---|---|---|
| `tables/ranked_variants.tsv` | synth_v04 | tier | Tier 2 | Tier 1 |

*ClawBio is a research tool. Not a medical device.*
```

## Output Structure

```
output_directory/
├── report.md                    # Verdict, reasons, per-file table, diffs
├── result.json                  # Machine-readable verdict and details
├── figures/
│   ├── drift_overview.png       # Share changed per file, coloured by status
│   └── vcf_concordance.png      # (optional) only when a VCF was compared
├── tables/
│   ├── file_comparison.tsv      # One row per file
│   └── cell_changes.tsv         # Changed table cells
└── reproducibility/
    ├── commands.sh              # Exact command to reproduce
    ├── environment.yml          # Environment snapshot
    └── checksums.sha256         # Checksums of this report's outputs
```

## Dependencies

**Required**:
- Python standard library (csv, json, gzip, difflib, hashlib)

**Optional**:
- `matplotlib` >= 3.8; figures (the report is written without them if it is missing)

## Gotchas

- **You will want to call every byte difference drift. Do not.** Figures and PDFs change bytes with matplotlib versions and embedded dates. claw-regress reports them but does not count them; compare the table behind a figure instead.
- **You will want to diff `reproducibility/`. Do not.** `commands.sh` holds each run's own paths and `checksums.sha256` hashes timestamped files, so they always differ. claw-regress checks integrity against the manifest instead of comparing manifests.
- **You will want to run `commands.sh` to reproduce a run. Do not.** It is arbitrary shell from a run folder. Re-run through `clawbio run` yourself, or use `--skill` for catalog demos, then compare.
- **Skills that call live APIs (VEP, ClinVar, gnomAD) drift between runs as the databases update.** A DRIFT on such a skill is not a bug in the skill; say that the change came from an external database and point to the changed cells. Use fixtures for deterministic tests.
- **Older skills wrote bare file names in `checksums.sha256`.** claw-regress resolves a bare name when exactly one file in the run has it and reports it as ambiguous otherwise.
- **A table with no unique ID column is compared by row position.** Re-sorting such a table reads as many changed cells. The report names the key column it used; check it before trusting a large cell count.
- **`chr1` vs `1` is not drift.** Contig names are normalised before VCF comparison; a real build change (GRCh37 vs GRCh38) shows up as lost and gained sites.

## Safety

- **Local-first**: reads two local folders; no network access. `--skill` runs only the demo command listed in `skills/catalog.json`.
- **Never executes run content**: `commands.sh` from a run folder is never run.
- **No absolute paths in shared outputs**: run folders are recorded relative to the repo or working directory.
- **Disclaimer**: every report ends with the ClawBio disclaimer.

## Agent Boundary

The agent (LLM) dispatches and explains. The skill (Python) executes and decides the verdict. The agent must NOT downgrade FAIL or DRIFT to PASS, change the tolerance to make a run pass, or claim a change is harmless without pointing to the evidence in the report.

## Integration with Bio Orchestrator

**Trigger conditions**: the orchestrator routes here when:
- The user supplies two output folders of the same skill, or a folder with `baseline/` and `candidate/`
- The request mentions reproducibility, regression, drift, determinism or concordance between runs

**Chaining partners**:
- Any skill with a `--demo`: `claw-regress --skill <name>` checks it is deterministic
- `variant-annotation`, `vcf-annotator`, `nfcore-sarek-wrapper`: compare VCF and table outputs across tool or database versions
- `repro-enforcer`: exports bundles that claw-regress can later verify

## Maintenance

- **Review cadence**: when ClawBio changes its output contract or `demo_runner.mask`
- **Staleness signals**: new output formats in skills (e.g. Parquet, AnnData) that fall back to hash-only comparison
- **Deprecation**: if ClawBio CI adopts an equivalent built-in run comparison

## Citations

- [VCF v4.2 specification](https://samtools.github.io/hts-specs/VCFv4.2.pdf); site and genotype fields compared
- [Python difflib](https://docs.python.org/3/library/difflib.html); text diffing
- ClawBio `clawbio/common/demo_runner.py`; masking rules shared with the demo snapshot tests
