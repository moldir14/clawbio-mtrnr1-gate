#!/usr/bin/env python3
"""Clinician intake: answer a few numbered questions, get the verdict card. No JSON typing.

This is the demo front end. It asks the questions a NICU clinician can answer, builds the gate input
(using vcf_to_gate_input.py when a sequencing VCF exists), runs the gate and prints the card.
It adds no clinical logic of its own: the verdict comes from aminoglycoside_safety_gate.py.

Run from the ClawBio folder:
    uv run python skills/aminoglycoside-safety-gate/clinician_intake.py --output intake_out

All data is SYNTHETIC. Never enter a real patient identifier.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SKILL_DIR))
sys.path.insert(0, str(SKILL_DIR.parents[1]))

import aminoglycoside_safety_gate as gate  # noqa: E402
import vcf_to_gate_input as adapter  # noqa: E402

DRUGS = ["gentamicin", "amikacin", "tobramycin", "ampicillin", "other (type it)"]
ROUTES = ["intravenous", "intramuscular", "inhaled", "topical", "enteral"]
TEST_STATUS = ["sequencing result available (VCF file)", "test sent, result not back yet", "no test done"]
MOTHER = ["unknown", "tested, no m.1555A>G", "m.1555A>G in all cells (homoplasmic)",
          "m.1555A>G in some cells (heteroplasmic)"]
MOTHER_CODES = ["unknown", "none", "homoplasmic", "heteroplasmic"]
URGENCY = ["high (suspected sepsis now)", "standard"]


def choose(question: str, options: list[str], ask=input) -> int:
    print(f"\n{question}")
    for i, opt in enumerate(options, 1):
        print(f"  {i}. {opt}")
    while True:
        raw = ask("Choose a number: ").strip()
        if raw.isdigit() and 1 <= int(raw) <= len(options):
            return int(raw) - 1
        print(f"  Please type a number from 1 to {len(options)}.")


def assay_for(status: int, vcf: str | None, depth: float | None) -> tuple[dict, str]:
    if status == 0:
        return adapter.build_assay(Path(vcf), depth, adapter.DEFAULT_MIN_DEPTH)
    if status == 1:
        return ({"performed": True, "platform": "mtDNA_sequencing", "variants_covered": [adapter.VARIANT],
                 "result": "not_returned", "variants_detected": [], "heteroplasmy_level": None},
                "result not back yet")
    return ({"performed": False, "platform": None, "variants_covered": [], "result": None,
             "variants_detected": [], "heteroplasmy_level": None}, "no test done")


def build_gate_input(subject_id: str, drug: str, route: str, assay: dict, mother: str, urgency: str,
                     why: str) -> dict:
    return {
        "schema": adapter.SCHEMA, "subject_id": subject_id, "subject_type": "neonate",
        "proposed_drug": drug, "route": route, "assay": assay,
        "maternal_status": adapter.build_mother(mother),
        "population": {"label": None, "published_carrier_frequency": None},
        "clinical_urgency": urgency,
        "notes": f"TEST DATA, not a real patient (synthetic or public). Entered through clinician_intake.py: {why}.",
    }


def main(argv: list[str] | None = None, ask=input) -> int:
    ap = argparse.ArgumentParser(description="Clinician intake for the aminoglycoside-safety-gate (SYNTHETIC data only)")
    ap.add_argument("--output", type=Path, required=True, help="folder for the gate input and the card")
    args = ap.parse_args(argv)
    print("Newborn aminoglycoside check (MT-RNR1 m.1555A>G). SYNTHETIC data only.")
    print("Decision support for a qualified clinician, not a prescribing decision.")
    subject_id = ask("\nSynthetic baby ID (e.g. SYNTH-DEMO-1): ").strip() or "SYNTH-DEMO-1"

    d = choose("Which drug is proposed?", DRUGS, ask)
    drug = ask("Type the drug name: ").strip() if d == len(DRUGS) - 1 else DRUGS[d]
    route = ROUTES[choose("Route?", ROUTES, ask)]
    status = choose("Baby's MT-RNR1 test?", TEST_STATUS, ask)
    vcf, depth = None, None
    if status == 0:
        vcf = ask("Path to the VCF file: ").strip()
        raw = ask("Read depth at chrM:1555 (press Enter if unknown): ").strip()
        depth = float(raw) if raw else None
    mother = MOTHER_CODES[choose("Mother's m.1555A>G status?", MOTHER, ask)]
    urgency = "high" if choose("Urgency?", URGENCY, ask) == 0 else "standard"

    try:
        assay, why = assay_for(status, vcf, depth)
    except adapter.VcfError as exc:
        print(f"\nCannot use that VCF: {exc}")
        return 2

    gi = build_gate_input(subject_id, drug, route, assay, mother, urgency, why)
    out = args.output / subject_id
    out.mkdir(parents=True, exist_ok=True)
    (out / "gate_input.json").write_text(json.dumps(gi, indent=2) + "\n")
    gate.main(["--input", str(out / "gate_input.json"), "--output", str(out)])

    decision = json.loads((out / "result.json").read_text())["data"]["decisions"][0]
    print("\n" + "=" * 60)
    print(f"VERDICT: {decision['verdict']}  ({', '.join(decision.get('reason_codes', []))})")
    print(f"Sequencing evidence: {why}")
    print(f"Full card: {out / 'report.md'}")
    print("=" * 60)
    return 0


if __name__ == "__main__":
    sys.exit(main())
