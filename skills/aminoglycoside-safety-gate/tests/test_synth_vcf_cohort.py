"""Tests for synth_vcf_cohort.py: the synthetic cohort agrees with the written rules, can fail, and is reproducible.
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


# --- synthetic cohort ---------------------------------------------------------------------------

def test_cohort_matches_known_answers(tmp_path):
    assert cohort.main(["--n", "300", "--seed", "11", "--outdir", str(tmp_path / "c")]) == 0


def test_cohort_catches_a_broken_adapter(tmp_path, monkeypatch):
    """The cohort test must be able to fail: raise the depth bar and negatives turn into mismatches."""
    real = adapter.build_assay
    monkeypatch.setattr(adapter, "build_assay", lambda v, d, m: real(v, d, 10_000))
    assert cohort.main(["--n", "200", "--seed", "11", "--outdir", str(tmp_path / "c")]) == 1


def test_cohort_is_reproducible(tmp_path):
    cohort.main(["--n", "50", "--seed", "3", "--outdir", str(tmp_path / "a")])
    cohort.main(["--n", "50", "--seed", "3", "--outdir", str(tmp_path / "b")])
    assert (tmp_path / "a" / "manifest.csv").read_text() == (tmp_path / "b" / "manifest.csv").read_text()


