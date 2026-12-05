#!/usr/bin/env python3
"""Generate a SYNTHETIC cohort of mitochondrial VCFs and test the whole path against known answers.

Path under test:  synthetic VCF  ->  vcf_to_gate_input (adapter)  ->  gate verdict.

Every baby is invented. Each one is built from a named scenario, and the EXPECTED verdict comes from
the scenario (the written rules in build_plan.md), not from the code being tested, so a bug in the
adapter or the gate shows up as a mismatch.

The scenario mix below is INVENTED to exercise every rule. It is not a published frequency and says
nothing about how common anything is in a real population.

Run from the ClawBio folder:
    uv run python skills/aminoglycoside-safety-gate/synth_vcf_cohort.py --n 200 --seed 7 --outdir synth_cohort

Writes <outdir>/vcf/*.vcf, <outdir>/manifest.csv and prints a summary. Exit code 1 if any mismatch.
"""
from __future__ import annotations

import argparse
import csv
import random
import sys
from collections import Counter
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SKILL_DIR))
sys.path.insert(0, str(SKILL_DIR.parents[1]))  # repo root, for the gate's shared imports

import aminoglycoside_safety_gate as gate  # noqa: E402
import vcf_to_gate_input as adapter  # noqa: E402

AVOID, STD, ABSTAIN, NA = "AVOID", "STANDARD_PRECAUTIONS", "ABSTAIN", "NOT_APPLICABLE"

# Invented mix. (assay scenario, weight)
ASSAY_SCENARIOS = [
    ("carrier", 10),          # G at 1555, passes filters
    ("negative", 55),         # no call at 1555, depth adequate
    ("low_depth", 12),        # no call, depth below minimum
    ("no_depth_info", 10),    # no call, no coverage information at all
    ("filtered_call", 8),     # G call that failed filtering
]
MOTHERS = [("unknown", 80), ("none", 8), ("homoplasmic", 6), ("heteroplasmic", 6)]
AMINOGLYCOSIDES = ["gentamicin", "amikacin", "tobramycin"]
NON_AMINOGLYCOSIDES = ["ampicillin", "vancomycin"]

BACKGROUND = [(73, "A", "G"), (263, "A", "G"), (750, "A", "G"), (8860, "A", "G"), (15326, "A", "G")]


def pick(rng: random.Random, weighted):
    items, weights = zip(*weighted)
    return rng.choices(items, weights=weights, k=1)[0]


def expected_verdict(drug_is_aminoglycoside: bool, assay: str, mother: str) -> str:
    """Written from the rule table and the precedence order in build_plan.md, independent of the code."""
    if not drug_is_aminoglycoside:
        return NA                                   # R6, checked first
    if assay == "carrier":
        return AVOID                                # R1
    if mother == "homoplasmic":
        # R2 for an unresolved baby; a negative baby result contradicts a homoplasmic mother.
        return ABSTAIN if assay == "negative" else AVOID
    if assay == "negative":
        return STD                                  # R5
    return ABSTAIN                                  # R3 / R4


def write_vcf(path: Path, rng: random.Random, assay: str, depth_1555: int | None) -> None:
    lines = [
        "##fileformat=VCFv4.2",
        "##source=synth_vcf_cohort.py (SYNTHETIC, invented)",
        "##contig=<ID=chrM,length=16569>",
        '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele fraction">',
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    ]
    records = []
    for pos, ref, alt in rng.sample(BACKGROUND, k=rng.randint(0, 3)):
        records.append((pos, f"chrM\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\tAF={rng.choice([1.0, 0.99, 0.5])};DP={rng.randint(200, 900)}"))
    if assay == "carrier":
        af = round(rng.choice([rng.uniform(0.03, 0.6), rng.uniform(0.9, 1.0)]), 2)
        records.append((1555, f"chrM\t1555\t.\tA\tG\t.\tPASS\tAF={af};DP={rng.randint(150, 900)}"))
    elif assay == "filtered_call":
        records.append((1555, f"chrM\t1555\t.\tA\tG\t.\tlow_depth\tAF={round(rng.uniform(0.1, 0.5), 2)};DP={rng.randint(2, 10)}"))
    records.sort()
    path.write_text("\n".join(lines + [r for _, r in records]) + "\n")


def build_depth(rng: random.Random, assay: str) -> int | None:
    if assay == "negative":
        return rng.randint(adapter.DEFAULT_MIN_DEPTH, 900)
    if assay == "low_depth":
        return rng.randint(0, adapter.DEFAULT_MIN_DEPTH - 1)
    return None  # carrier / filtered / no_depth_info: the VCF record or nothing supplies depth


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--n", type=int, default=100, help="number of synthetic babies")
    ap.add_argument("--seed", type=int, default=7, help="random seed, so the cohort can be regenerated")
    ap.add_argument("--outdir", type=Path, default=Path("synth_cohort"))
    args = ap.parse_args(argv)

    rng = random.Random(args.seed)
    cfg = gate.load_config()
    (args.outdir / "vcf").mkdir(parents=True, exist_ok=True)

    rows, mismatches = [], []
    for i in range(1, args.n + 1):
        sid = f"SYNTH-{args.seed}-{i:04d}"
        assay_kind = pick(rng, ASSAY_SCENARIOS)
        mother = pick(rng, MOTHERS)
        is_aminoglycoside = rng.random() > 0.05
        drug = rng.choice(AMINOGLYCOSIDES if is_aminoglycoside else NON_AMINOGLYCOSIDES)
        depth = build_depth(rng, assay_kind)

        vcf_path = args.outdir / "vcf" / f"{sid}.vcf"
        write_vcf(vcf_path, rng, assay_kind, depth)

        assay, why = adapter.build_assay(vcf_path, depth, adapter.DEFAULT_MIN_DEPTH)
        gate_input = {
            "schema": adapter.SCHEMA, "subject_id": sid, "subject_type": "neonate",
            "proposed_drug": drug, "route": "intravenous", "assay": assay,
            "maternal_status": adapter.build_mother(mother),
            "population": {"label": None, "published_carrier_frequency": None},
            "clinical_urgency": rng.choice(["high", "standard"]),
        }
        result = gate.evaluate(gate_input, cfg)
        got = result.get("verdict") or result.get("status")
        want = expected_verdict(is_aminoglycoside, assay_kind, mother)
        ok = got == want
        row = {"subject_id": sid, "scenario": assay_kind, "mother": mother, "drug": drug,
               "depth_at_1555": "" if depth is None else depth, "adapter_result": assay["result"],
               "expected": want, "got": got, "match": "yes" if ok else "NO"}
        rows.append(row)
        if not ok:
            mismatches.append(row)

    with (args.outdir / "manifest.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    print(f"SYNTHETIC cohort: {args.n} invented babies, seed {args.seed}. Scenario mix is invented, not literature.")
    print("Verdicts:", dict(Counter(r["got"] for r in rows)))
    print("By scenario:", dict(Counter(r["scenario"] for r in rows)))
    print(f"Matches: {len(rows) - len(mismatches)}/{len(rows)}")
    for m in mismatches[:10]:
        print("  MISMATCH", m)
    print(f"Wrote {args.outdir}/vcf/ and {args.outdir}/manifest.csv")
    return 1 if mismatches else 0


if __name__ == "__main__":
    sys.exit(main())
