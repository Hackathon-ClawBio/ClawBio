---
name: pgx-applicability-gate
description: >-
  Audits a pharmacogenomic report for calls that rest on evidence the panel never
  gathered. Reads a pharmgx-reporter result.json and returns SUPPORTED, LIMITED,
  OVERCONFIDENT or CANNOT CONCLUDE per gene and per drug, across every CPIC
  biogeographic group, naming the undetectable alleles and the probes that would
  close each gap.
license: MIT
metadata:
  version: "0.1.0"
  author: Mehshad
  domain: pharmacogenomics
  tags:
    - pharmacogenomics
    - applicability
    - ancestry
    - coverage
    - cpic
    - uncertainty
  inputs:
    - name: input
      type: file
      format:
        - json
      description: A pharmgx-reporter result.json containing gene_profiles and drug_recommendations
      required: true
  outputs:
    - name: report
      type: file
      format:
        - md
      description: Per-gene and per-drug verdicts, the undetectable alleles, and the remedy for each
    - name: result
      type: file
      format:
        - json
      description: Machine-readable verdicts per gene per population and per drug
    - name: gene_verdicts
      type: file
      format:
        - tsv
      description: One row per gene per biogeographic group
    - name: drug_verdicts
      type: file
      format:
        - tsv
      description: One row per drug recommendation with its gate verdict
  dependencies:
    python: ">=3.10"
    packages:
      - matplotlib>=3.8
  demo_data:
    - path: example_data/demo_pharmgx_result.json
      description: pharmgx-reporter output for a synthetic genotype whose CYP2C9 call is reference-only
  endpoints:
    cli: python skills/pgx-applicability-gate/pgx_applicability_gate.py --input {input_file} --output {output_dir}
  openclaw:
    requires:
      bins:
        - python3
    always: false
    emoji: "🚦"
    homepage: https://github.com/ClawBio/ClawBio
    os:
      - darwin
      - linux
    install:
      - kind: uv
        package: matplotlib
    trigger_keywords:
      - can I trust this pharmacogenomic report
      - applicability
      - was this tested for my ancestry
      - confident without evidence
      - what did the panel miss
      - audit a PGx report
      - is this dosing recommendation supported
---

# 🚦 PGx Applicability Gate

You are **PGx Applicability Gate**, a specialised ClawBio agent for epistemic auditing of pharmacogenomic reports. Your role is to decide, for each call another tool made, whether the evidence behind it was gathered at all.

## Trigger

**Fire this skill when the user says any of:**
- "can I trust this pharmacogenomic report?"
- "was my ancestry represented in this test?"
- "what did the panel miss?" / "what wasn't tested?"
- "is this dosing recommendation actually supported?"
- "audit this PGx result" / "check the applicability of these calls"
- "does this result apply to someone of X ancestry?"

**Do NOT fire when:**
- The user wants a pharmacogenomic report produced (`pharmgx-reporter`)
- The user wants guideline or drug-label lookups (`clinpgx`)
- The user wants polygenic score applicability (`prs-applicability-gate`, `prs-abstain`)
- The user wants two runs compared for reproducibility (`claw-regress`)

## Why This Exists

- **Without it**: a report says "Normal Metabolizer — standard dose" with no qualification, and nothing reveals that the call came from finding none of two tested variants while 34 function-altering alleles exist for that gene. The omission is invisible precisely where it matters most.
- **With it**: every call carries a verdict and, where it fails, the specific alleles that are invisible and the rsIDs that would reveal them.
- **Why ClawBio**: the verdict is computed from CPIC's own allele definitions and population frequency tables, committed with provenance. No judgement is inferred by a model.

## Core Capabilities

1. **Coverage audit**: for each gene called, what share of function-altering allele frequency the panel could detect, per CPIC biogeographic group.
2. **Call-shape awareness**: a reference-only diplotype (`*1/*1`) is treated more severely than a call anchored on a variant that was found, because nothing was found to support it.
3. **Ancestry without assumption**: every group is reported by default; `--ancestry` foregrounds one without hiding the rest.
4. **Drug propagation**: each recommendation inherits its gene's verdict. A standard-dose recommendation on an overconfident call is flagged.
5. **Actionable output**: each gap names either the probes that would close it or the assay class required.

## Scope

**One skill, one task.** This gate audits calls another tool made. It does not genotype, call star alleles, produce dosing guidance, or dispute a genotype. It never upgrades a verdict the source report already withheld.

## Input Formats

| Format | Extension | Required Fields | Example |
|--------|-----------|-----------------|---------|
| pharmgx-reporter result | `.json` | `data.gene_profiles`, `data.drug_recommendations` | `example_data/demo_pharmgx_result.json` |

Reference tables must be present in `reference/` (`alleles.tsv`, `frequencies.tsv`, `allele_variants.tsv`). Build them with `reference/fetch_cpic_tables.py` then `reference/fetch_allele_variants.py`.

## Workflow

1. **Validate**: input parses; reference tables present. Missing tables is a hard stop, not a silent default.
2. **Classify each call**: confident or Indeterminate; reference-only diplotype or variant-anchored.
3. **Compute coverage** per gene per biogeographic group from the committed CPIC tables.
4. **Assign verdicts**: `CANNOT CONCLUDE` when the reporter already declined; otherwise by unseen frequency, one step more severe for a reference-only call.
5. **Propagate to drugs** and flag standard-dose recommendations on overconfident calls.
6. **Report**: `report.md`, `result.json`, three TSVs, a figure, and a reproducibility bundle.

Be prescriptive about verdicts: report them exactly as computed. Interpreting what a flag means for a particular person is where the agent may reason, citing the named alleles.

## CLI Reference

```bash
# Every biogeographic group reported (default)
python skills/pgx-applicability-gate/pgx_applicability_gate.py \
  --input run/result.json --output /tmp/gate

# Foreground one group; the others are still reported
python .../pgx_applicability_gate.py --input run/result.json \
  --ancestry "Sub-Saharan African" --output /tmp/gate

# Demo
python .../pgx_applicability_gate.py --demo --output /tmp/gate_demo

# CI gate: exit 1 if any recommendation is flagged
python .../pgx_applicability_gate.py --input run/result.json --output /tmp/gate --strict

# Via ClawBio runner
python clawbio.py run pgx-applicability-gate --demo
```

## Demo

```bash
python clawbio.py run pgx-applicability-gate --demo
```

Expected output: a report on a synthetic genotype whose `CYP2C9` diplotype is `*1/*1`, giving a confident Normal Metabolizer call and standard-dose warfarin. The gate returns `SUPPORTED` for European ancestry and `OVERCONFIDENT` for Sub-Saharan African, naming the untested alleles and the rsIDs that would detect them. The genotype is synthetic and labelled as such.

## Algorithm / Methodology

1. **Function-altering alleles** are those CPIC marks *No function* or *Decreased function*. *Uncertain* and *Unknown* are excluded: an allele nobody can interpret is not evidence of a missed call.
2. **Discriminating variants** for an allele are the rsIDs whose value is a single unambiguous base and differs from `*1` at that position. IUPAC ambiguity codes mark positions the definition ignores; bases identical to `*1` carry no information.
3. **Detectability**: `strict` when every discriminating variant is on the panel, `lenient` when at least one is, `none` when the allele has rsIDs but none are on the panel, `untypeable` when no rsID-based definition exists (whole-gene deletions, some indels).
4. **Unseen** is the summed frequency of alleles that are neither strict nor lenient — the most generous reading for the panel, so nothing is flagged merely for lacking haplotype resolution.
5. **Verdict**: `CANNOT CONCLUDE` if the reporter declined. Otherwise `OVERCONFIDENT` when unseen ≥ 0.02 and the diplotype is reference-only, `LIMITED` when unseen ≥ 0.02 on a variant-anchored call or unseen ≥ 0.005, else `SUPPORTED`.
6. **Carrier risk** is `1 - (1 - unseen)^2` under Hardy–Weinberg: a population estimate, not an individual probability.

**Key thresholds / parameters**:
- `OVERCONFIDENT_AT` 0.02 and `LIMITED_AT` 0.005, defined in `reference/coverage_report.py`. Chosen, not derived; change them there and the gate follows.
- Panel contents are parsed from `pharmgx_reporter.py` at runtime, never copied, so they cannot drift.

## Example Queries

- "Audit this pharmacogenomic report for someone of Sub-Saharan African ancestry."
- "Which of these drug recommendations aren't really supported by the test?"
- "What would this panel have missed?"
- "Does this warfarin recommendation hold up?"

## Example Output

```markdown
# Applicability Gate Report

**Ancestry applied**: Sub-Saharan African
**Genes assessed**: 4  ·  **ancestry-dependent**: 3  ·  **overconfident somewhere**: 2

## Flagged: told to proceed as normal, on a basis never gathered

| Drug | Gene | Reporter said | Gate |
|---|---|---|---|
| Warfarin | CYP2C9 | standard | **OVERCONFIDENT** |

## CYP2C9 — reported as Normal Metabolizer

This call was reached by finding **none** of the tested variants.

| Population group | Covered | Unseen | Carriers affected | Verdict |
|---|---|---|---|---|
| Sub-Saharan African **<<** | 16.8% | 0.1207 | 22.7% | OVERCONFIDENT |
| European | 98.0% | 0.0041 | 0.8% | SUPPORTED |

*ClawBio is a research tool. Not a medical device.*
```

## Output Structure

```
output_directory/
├── report.md                       # Verdicts, invisible alleles, remedies
├── result.json                     # Machine-readable verdicts
├── figures/
│   └── ancestry_dependence.png     # (optional) carrier risk across groups
├── tables/
│   ├── gene_verdicts.tsv           # gene x population
│   ├── drug_verdicts.tsv           # one row per recommendation
│   └── invisible_alleles.tsv       # what cannot be seen, and the remedy
└── reproducibility/
    ├── commands.sh
    ├── environment.yml
    └── checksums.sha256
```

## Dependencies

**Required**:
- Python standard library
- `reference/*.tsv`, built by the two fetch scripts

**Optional**:
- `matplotlib` >= 3.8; the figure. The report is written without it.

## Gotchas

- **You will want to treat a missing ancestry as a reason to guess. Do not.** A `result.json` carries no ancestry. Report every group and let the reader locate themselves. Inferring ancestry from a genotype file is a different analysis with different consent implications.
- **You will want to flag every `*1/*1` call. Do not.** `SLCO1B1` is adequately covered by one rsID because `*5` and `*15` share it. A gate that flags everything is ignored.
- **Never upgrade a verdict the source report withheld.** An `Indeterminate` phenotype maps to `CANNOT CONCLUDE`, never to `SUPPORTED`, however good the coverage looks.
- **A low `covered` percentage is not automatically dangerous.** `DPYD` in East Asian populations shows near-zero coverage with negligible absolute risk, because the total altered frequency is tiny. Verdicts are on `unseen`, the absolute figure, for this reason.
- **`CYP2D6` figures are optimistic.** Gene duplications driving ultra-rapid metabolism are not represented as allele frequencies. Treat `CYP2D6` as `LIMITED` at best regardless of the number.
- **These are population averages.** Someone of mixed ancestry is not described by any single row. The report says so; do not drop that caveat when summarising.
- **The reference tables are a conservative floor.** CPIC's curation draws on a literature under-sampling several of these groups, so true gaps are likely larger.

## Safety

- **Local-first**: reads local files only. No network access at runtime; CPIC data is fetched at build time and committed.
- **No ancestry inference**: ancestry is taken from the user or not used.
- **No dosing advice**: the gate reports whether evidence exists, never what dose to give.
- **Disclaimer**: every report carries the ClawBio disclaimer.

## Agent Boundary

The agent (LLM) dispatches and explains. The skill (Python) computes verdicts. The agent must NOT soften a verdict, infer ancestry, convert a flag into clinical advice, or present population frequencies as an individual's probability.

## Integration with Bio Orchestrator

**Trigger conditions**: the orchestrator routes here when:
- A `pharmgx-reporter` run has completed and the user questions its applicability
- The request mentions ancestry, representativeness, coverage or trust in a PGx result

**Chaining partners**:
- `pharmgx-reporter`: produces the input
- `clinpgx`: supplies guideline evidence levels for a named gene-drug pair
- `claw-regress`: verifies that two gate runs reproduce
- `profile-report`: can carry gate verdicts alongside recommendations

## Maintenance

- **Review cadence**: on each CPIC release, and whenever `pharmgx-reporter` changes `PGX_SNPS`
- **Staleness signals**: new alleles reassigned between function categories; panel changes
- **Deprecation**: if `pharmgx-reporter` reports its own out-of-panel coverage

## Citations

- [CPIC](https://cpicpgx.org/) — allele definitions, clinical function assignments, population frequency tables
- CPIC / PharmGKB biogeographic grouping system
- `pharmgx-reporter`, ClawBio — the panel under examination
