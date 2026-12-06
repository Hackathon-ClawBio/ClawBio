#!/usr/bin/env python3
"""Build the synthetic baseline/candidate run pair used by `claw_regress.py --demo`.

Every record here is synthetic: variant IDs are `synth_vNN`, genes are `SYNTH_GENE_*`,
and positions are invented. Nothing resolves to a real rsID, gene or ClinVar record.

The pair imitates two runs of a variant-ranking skill. The candidate simulates a
database/threshold update (rarity cut-off relaxed from AF < 0.001 to AF < 0.01)
plus harmless noise that claw-regress must NOT flag:

    intended drift (claw-regress must report it)
      - synth_v04 and synth_v09 move from Tier 2 to Tier 1, scores rise
      - synth_v12 is filtered out: row removed, FILTER PASS -> LowQual in the VCF
      - one genotype call changes (synth_v07, SAMPLE_2: 0/1 -> 1/1)
      - report.md summary counts change
    harmless noise (claw-regress must ignore it)
      - different run timestamps in report.md and result.json
      - gnomad_af differs in the 16th significant digit for three variants
      - figure bytes differ

Run from the repo root:  python skills/claw-regress/example_data/build_synthetic_pair.py
"""

from __future__ import annotations

import hashlib
import json
import shutil
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAIR = HERE / "synthetic_run_pair"

VARIANTS = [
    # id, chrom, pos, ref, alt, gene, consequence, gnomad_af, gt1, gt2
    ("synth_v01", "1", 1001200, "G", "A", "SYNTH_GENE_A", "stop_gained", 0.00002, "0/1", "0/0"),
    ("synth_v02", "1", 1004410, "C", "T", "SYNTH_GENE_A", "missense_variant", 0.00041, "0/1", "0/1"),
    ("synth_v03", "2", 2203050, "T", "C", "SYNTH_GENE_B", "splice_donor_variant", 0.00009, "1/1", "0/1"),
    ("synth_v04", "2", 2207781, "A", "G", "SYNTH_GENE_B", "missense_variant", 0.0042, "0/1", "0/0"),
    ("synth_v05", "3", 3300012, "G", "T", "SYNTH_GENE_C", "synonymous_variant", 0.12, "0/1", "1/1"),
    ("synth_v06", "4", 4401999, "C", "G", "SYNTH_GENE_D", "frameshift_variant", 0.00001, "0/1", "0/0"),
    ("synth_v07", "5", 5500300, "T", "A", "SYNTH_GENE_E", "missense_variant", 0.00071, "0/1", "0/1"),
    ("synth_v08", "7", 7700777, "G", "C", "SYNTH_GENE_F", "intron_variant", 0.31, "1/1", "1/1"),
    ("synth_v09", "9", 9901001, "A", "T", "SYNTH_GENE_G", "missense_variant", 0.0067, "0/1", "0/1"),
    ("synth_v10", "11", 1110110, "C", "A", "SYNTH_GENE_H", "stop_gained", 0.00003, "0/0", "0/1"),
    ("synth_v11", "13", 1313131, "G", "A", "SYNTH_GENE_I", "missense_variant", 0.045, "0/1", "0/0"),
    ("synth_v12", "17", 1717171, "T", "G", "SYNTH_GENE_J", "missense_variant", 0.00055, "0/1", "0/1"),
]
HIGH = {"stop_gained", "frameshift_variant", "splice_donor_variant"}


def tier(consequence: str, af: float, rare_cut: float) -> tuple[str, int]:
    rare = af < rare_cut
    if consequence in HIGH and rare:
        return "Tier 1", 95
    if consequence == "missense_variant" and rare:
        return "Tier 1", 80
    if consequence == "missense_variant" and af < 0.01:
        return "Tier 2", 55
    if consequence in HIGH:
        return "Tier 2", 60
    return "Tier 3", 10


def build_run(out: Path, *, candidate: bool) -> None:
    if out.exists():
        shutil.rmtree(out)
    (out / "tables").mkdir(parents=True)
    (out / "variants").mkdir()
    (out / "figures").mkdir()
    (out / "reproducibility").mkdir()

    rare_cut = 0.01 if candidate else 0.001
    stamp = "2026-12-05T08:14:02Z" if candidate else "2026-11-28T16:40:55Z"
    rows, vcf_rows = [], []
    for vid, chrom, pos, ref, alt, gene, csq, af, gt1, gt2 in VARIANTS:
        if candidate and vid in {"synth_v01", "synth_v05", "synth_v08"}:
            af = af * (1 + 4e-16)  # last-bit float noise from a library upgrade
        if candidate and vid == "synth_v07":
            gt2 = "1/1"
        filt = "LowQual" if candidate and vid == "synth_v12" else "PASS"
        t, score = tier(csq, af, rare_cut)
        vcf_rows.append(f"{chrom}\t{pos}\t{vid}\t{ref}\t{alt}\t50\t{filt}\tGENE={gene};CSQ={csq}\tGT\t{gt1}\t{gt2}")
        if filt != "PASS":
            continue
        rows.append((vid, chrom, pos, ref, alt, gene, csq, repr(af), t, score))

    with open(out / "tables" / "ranked_variants.tsv", "w", encoding="utf-8") as fh:
        fh.write("variant_id\tchrom\tpos\tref\talt\tgene\tconsequence\tgnomad_af\ttier\tscore\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")

    header = [
        "##fileformat=VCFv4.2",
        "##source=synthetic claw-regress demo (not real data)",
        '##FILTER=<ID=LowQual,Description="Synthetic low-quality flag">',
        '##INFO=<ID=GENE,Number=1,Type=String,Description="Synthetic gene label">',
        '##INFO=<ID=CSQ,Number=1,Type=String,Description="Consequence">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE_1\tSAMPLE_2",
    ]
    (out / "variants" / "filtered.vcf").write_text("\n".join(header + vcf_rows) + "\n", encoding="utf-8")

    tiers = {f"Tier {i}": sum(1 for r in rows if r[8] == f"Tier {i}") for i in (1, 2, 3)}
    report = [
        "# Synthetic Variant Ranking Report",
        "",
        f"**Run completed**: {stamp}",
        f"**Rarity threshold**: gnomAD AF < {rare_cut}",
        "",
        f"- Variants passing filters: {len(rows)}",
        f"- Tier 1: {tiers['Tier 1']}",
        f"- Tier 2: {tiers['Tier 2']}",
        f"- Tier 3: {tiers['Tier 3']}",
        "",
        "Synthetic demo data for claw-regress. Not real variants.",
        "",
        "*ClawBio is a research tool. Not a medical device.*",
    ]
    (out / "report.md").write_text("\n".join(report) + "\n", encoding="utf-8")
    result = {"skill": "synthetic-variant-ranker", "ranker_release": "r2" if candidate else "r1",
              "completed_at": stamp, "summary": {"variants_passing": len(rows), **tiers},
              "parameters": {"rare_af_cutoff": rare_cut}}
    (out / "result.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")

    # A tiny figure whose bytes differ between runs (embedded run label), as real PNGs do.
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(3, 2), dpi=60)
    ax.bar(list(tiers), list(tiers.values()), color="#2a6fdb")
    ax.set_title(f"Tier counts ({'candidate' if candidate else 'baseline'})", fontsize=8)
    fig.tight_layout()
    fig.savefig(out / "figures" / "tier_counts.png", metadata={"Software": None})
    plt.close(fig)

    (out / "reproducibility" / "commands.sh").write_text(
        "#!/usr/bin/env bash\n# synthetic run; nothing to replay\n", encoding="utf-8")
    lines = []
    for p in sorted(out.rglob("*")):
        if p.is_file() and p.parent.name != "reproducibility":
            lines.append(f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(out).as_posix()}")
    (out / "reproducibility" / "checksums.sha256").write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    build_run(PAIR / "baseline", candidate=False)
    build_run(PAIR / "candidate", candidate=True)
    print(f"Wrote {PAIR.relative_to(HERE.parent.parent.parent)}")
