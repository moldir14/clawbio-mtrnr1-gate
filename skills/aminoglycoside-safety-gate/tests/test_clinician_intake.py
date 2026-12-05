"""Tests for clinician_intake.py: numbered answers in, verdict out, no JSON typed by a person.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

SKILL_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SKILL_DIR))
sys.path.insert(0, str(SKILL_DIR.parents[1]))

import aminoglycoside_safety_gate as gate  # noqa: E402
import synth_vcf_cohort as cohort  # noqa: E402
import vcf_to_gate_input as adapter  # noqa: E402

HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"


def vcf(tmp_path: Path, *records: str, header: str = HEADER) -> Path:
    p = tmp_path / "s.vcf"
    p.write_text(header + "".join(r + "\n" for r in records))
    return p


def verdict(tmp_path: Path, vcf_path: Path, depth=None, mother="unknown", drug="gentamicin") -> str:
    out = tmp_path / "gi.json"
    args = ["--vcf", str(vcf_path), "--subject-id", "SYNTH-T", "--drug", drug, "--route", "intravenous",
            "--mother", mother, "--output", str(out)]
    if depth is not None:
        args += ["--depth", str(depth)]
    assert adapter.main(args) == 0
    return gate.evaluate(json.loads(out.read_text()), gate.load_config())["verdict"]


# --- clinician intake ---------------------------------------------------------------------------

def _run_intake(tmp_path, answers):
    import clinician_intake
    it = iter(answers)
    assert clinician_intake.main(["--output", str(tmp_path / "intake_out")], ask=lambda _prompt: next(it)) == 0
    out = tmp_path / "intake_out" / answers[0]
    return json.loads((out / "result.json").read_text())["data"]["decisions"][0]["verdict"]


def test_intake_vcf_carrier_avoid(tmp_path):
    v = SKILL_DIR / "examples" / "vcf" / "synthetic_V1_variant_detected.vcf"
    assert _run_intake(tmp_path, ["SYNTH-I1", "1", "1", "1", str(v), "412", "1", "1"]) == "AVOID"


def test_intake_result_not_back_abstain(tmp_path):
    assert _run_intake(tmp_path, ["SYNTH-I2", "1", "1", "2", "1", "1"]) == "ABSTAIN"


def test_intake_no_test_mother_homoplasmic_avoid(tmp_path):
    assert _run_intake(tmp_path, ["SYNTH-I3", "1", "1", "3", "3", "1"]) == "AVOID"


def test_intake_reasks_on_bad_number(tmp_path):
    assert _run_intake(tmp_path, ["SYNTH-I4", "9", "x", "1", "1", "2", "1", "1"]) == "ABSTAIN"
