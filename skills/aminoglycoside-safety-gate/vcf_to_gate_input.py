#!/usr/bin/env python3
"""Turn a mitochondrial VCF into a gate_input.json for the aminoglycoside-safety-gate.

Clinicians should not write JSON. This adapter reads the sequencing result (a VCF) plus a few
answers a clinician can give from dropdowns (drug, route, urgency, mother's status) and writes the
gate input. It makes NO clinical decision: it only translates evidence into the gate's schema.
The verdict is still made by aminoglycoside_safety_gate.py.

What it decides, and why it matters:

* A VCF lists variants. It does not say which positions were actually looked at. "No variant at
  1555" is only a NEGATIVE if position 1555 was covered by enough reads. So the adapter needs a
  depth at 1555: the DP in the variant record, or --depth (e.g. from `samtools depth`). Without
  adequate depth the result is `failed`, never `negative`, and the gate abstains.
* A variant call that did not PASS filtering is unresolved, so it is reported as `failed`. Some real
  VCFs do not use PASS (the 1000 Genomes mitochondrial callset marks every call `fa`). Those filter
  values can be accepted explicitly with --accept-filter; PASS and "." are always accepted, any other
  value stays unresolved, and the notes record which non-PASS filter was accepted.
* Heteroplasmy is passed along as a percentage for the report. The gate never uses it to decide.

ASSUMPTION: --min-depth defaults to 20 reads. That number is a placeholder, not a sourced
threshold. Replace it with a value from the sequencing protocol or a citation before real use.

Standard library only; runs on Python >= 3.9.

Usage:
    python vcf_to_gate_input.py --vcf examples/vcf/synthetic_V1_variant.vcf \
        --subject-id SYNTH-V1 --drug gentamicin --route intravenous \
        --urgency high --mother unknown --output gate_input.json
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

SCHEMA = "aminoglycoside-safety-gate.input.v1"
VARIANT = "m.1555A>G"
POSITION = 1555
REF_BASE = "A"
ALT_BASE = "G"
MITO_CONTIGS = {"MT", "M", "CHRM", "CHRMT"}
DEFAULT_MIN_DEPTH = 20  # ASSUMPTION, see module docstring
ROUTES = ("intravenous", "intramuscular", "intraperitoneal", "inhaled", "topical", "enteral")
MOTHER_CHOICES = ("unknown", "none", "homoplasmic", "heteroplasmic")
ALWAYS_ACCEPTED_FILTERS = ("PASS", ".")


class VcfError(Exception):
    """The VCF cannot be used safely. Raised instead of guessing."""


def _parse_info(info: str) -> dict:
    out = {}
    for item in info.split(";"):
        if not item or item == ".":
            continue
        key, _, val = item.partition("=")
        out[key] = val
    return out


def _number(text: str):
    try:
        return float(text)
    except (TypeError, ValueError):
        return None


def read_position(vcf: Path) -> dict | None:
    """Return the record at chrM:1555 as a dict, or None if the VCF has no record there."""
    if not vcf.is_file():
        raise VcfError(f"VCF not found: {vcf}")
    found = None
    saw_header = False
    with vcf.open() as fh:
        for raw in fh:
            line = raw.rstrip("\n")
            if not line:
                continue
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                saw_header = True
                continue
            cols = line.split("\t")
            if len(cols) < 8:
                raise VcfError(f"malformed VCF line (fewer than 8 columns): {line[:60]!r}")
            chrom, pos = cols[0], cols[1]
            if chrom.upper() not in MITO_CONTIGS or not pos.isdigit() or int(pos) != POSITION:
                continue
            ref, alts, flt, info = cols[3], cols[4].split(","), cols[6], _parse_info(cols[7])
            if ref.upper() != REF_BASE:
                raise VcfError(
                    f"REF at {chrom}:{POSITION} is {ref!r}, expected {REF_BASE!r}. "
                    "The VCF may use a different reference than rCRS (NC_012920.1)."
                )
            af_list = [_number(x) for x in info.get("AF", "").split(",")] if info.get("AF") else []
            record = {"alts": [a.upper() for a in alts], "filter": flt, "dp": _number(info.get("DP")),
                      "af": af_list}
            if found is not None:
                raise VcfError(f"more than one record at {chrom}:{POSITION}; split multi-allelic sites first")
            found = record
    if not saw_header:
        raise VcfError("no #CHROM header line: this does not look like a VCF")
    return found


def build_assay(vcf: Path, depth: float | None, min_depth: int,
                accept_filters: tuple[str, ...] = ALWAYS_ACCEPTED_FILTERS) -> tuple[dict, str]:
    """Translate the VCF evidence into the gate's `assay` block and a one-line explanation.

    accept_filters: FILTER values that count as a passed call. PASS and "." are always accepted.
    """
    accepted = set(ALWAYS_ACCEPTED_FILTERS) | set(accept_filters)
    rec = read_position(vcf)
    covered = [VARIANT]  # a whole-mtDNA sequencing assay can see m.1555A>G
    assay = {"performed": True, "platform": "mtDNA_sequencing_vcf", "variants_covered": covered,
             "variants_detected": [], "heteroplasmy_level": None}

    if rec is not None and ALT_BASE in rec["alts"]:
        passed = rec["filter"] in accepted
        if not passed:
            assay["result"] = "failed"
            return assay, f"a G call at 1555 did not pass filters ({rec['filter']}); unresolved, not a negative"
        idx = rec["alts"].index(ALT_BASE)
        af = rec["af"][idx] if idx < len(rec["af"]) else None
        assay["result"] = "variant_detected"
        assay["variants_detected"] = [VARIANT]
        if af is not None and 0.0 <= af <= 1.0:
            assay["heteroplasmy_level"] = round(af * 100, 1)
        if rec["filter"] in ALWAYS_ACCEPTED_FILTERS:
            return assay, "m.1555A>G called and passed filters"
        return assay, f"m.1555A>G called; FILTER {rec['filter']!r} accepted by --accept-filter"

    # No G call. That is only a negative if position 1555 was actually covered.
    seen = depth if depth is not None else (rec["dp"] if rec is not None else None)
    if seen is not None and not math.isfinite(seen):
        seen = None  # NaN or infinity is not evidence of coverage (NaN < 20 is False, so it must be caught here)
    if seen is None:
        assay["result"] = "failed"
        return assay, "no G call and no read depth at 1555 supplied, so absence of a call proves nothing"
    if seen < min_depth:
        assay["result"] = "failed"
        return assay, f"depth {seen:g} at 1555 is below the minimum {min_depth}; not enough to call it negative"
    assay["result"] = "negative"
    return assay, f"no G call and depth {seen:g} at 1555 (minimum {min_depth})"


def build_mother(choice: str) -> dict:
    if choice == "unknown":
        return {"known": False, "variant": None, "heteroplasmy": None}
    if choice == "none":
        return {"known": True, "variant": None, "heteroplasmy": None}
    return {"known": True, "variant": VARIANT, "heteroplasmy": choice}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--vcf", type=Path, required=True, help="mitochondrial VCF (synthetic for the hackathon)")
    ap.add_argument("--subject-id", required=True, help="e.g. SYNTH-V1; never a real patient identifier")
    ap.add_argument("--drug", required=True, help="proposed drug, e.g. gentamicin")
    ap.add_argument("--route", required=True, choices=ROUTES)
    ap.add_argument("--urgency", choices=("high", "standard"), default="standard")
    ap.add_argument("--mother", choices=MOTHER_CHOICES, default="unknown",
                    help="mother's m.1555A>G status (default: unknown = no maternal information)")
    ap.add_argument("--depth", type=float, help="read depth at chrM:1555, e.g. from `samtools depth -r chrM:1555-1555`")
    ap.add_argument("--min-depth", type=int, default=DEFAULT_MIN_DEPTH,
                    help=f"minimum depth to call a negative (ASSUMPTION, default {DEFAULT_MIN_DEPTH})")
    ap.add_argument("--accept-filter", action="append", default=[], metavar="VALUE",
                    help="treat this VCF FILTER value as a passed call (repeat, or comma-separate). PASS and . are "
                         "always accepted. Example: --accept-filter fa for the 1000 Genomes mitochondrial callset")
    ap.add_argument("--population-label", default=None)
    ap.add_argument("--output", type=Path, required=True, help="where to write gate_input.json")
    args = ap.parse_args(argv)

    try:
        accept = tuple(v.strip() for item in args.accept_filter for v in item.split(",") if v.strip())
        assay, why = build_assay(args.vcf, args.depth, args.min_depth, ALWAYS_ACCEPTED_FILTERS + accept)
    except VcfError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2

    gate_input = {
        "schema": SCHEMA,
        "subject_id": args.subject_id,
        "subject_type": "neonate",
        "proposed_drug": args.drug,
        "route": args.route,
        "assay": assay,
        "maternal_status": build_mother(args.mother),
        "population": {"label": args.population_label, "published_carrier_frequency": None},
        "clinical_urgency": args.urgency,
        "notes": f"TEST DATA, not a real patient (synthetic or public). Built by vcf_to_gate_input.py from {args.vcf.name}: {why}.",
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(gate_input, indent=2) + "\n")
    print(f"assay.result = {assay['result']}  ({why})")
    print(f"wrote {args.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
