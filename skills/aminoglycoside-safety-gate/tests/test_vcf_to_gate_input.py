"""Tests for vcf_to_gate_input.py: synthetic VCF -> gate input, plus end to end through the gate.

The adapter makes no clinical decision. These tests pin the one thing it must get right: a missing
call at chrM:1555 is only a negative when the position was covered by enough reads. Expected
verdicts come from the rule table in build_plan.md (CERSI-PGx 2026; CPIC 2022), not from the code
under test. All data is SYNTHETIC.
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


# --- adapter result -----------------------------------------------------------------------------

def test_pass_call_is_detected_with_percentage(tmp_path):
    assay, _ = adapter.build_assay(vcf(tmp_path, "chrM\t1555\t.\tA\tG\t.\tPASS\tAF=0.75;DP=412"), None, 20)
    assert assay["result"] == "variant_detected"
    assert assay["variants_detected"] == ["m.1555A>G"]
    assert assay["heteroplasmy_level"] == 75.0


@pytest.mark.parametrize("contig", ["chrM", "MT", "M", "chrMT"])
def test_mito_contig_names(tmp_path, contig):
    assay, _ = adapter.build_assay(vcf(tmp_path, f"{contig}\t1555\t.\tA\tG\t.\tPASS\tAF=1.0"), None, 20)
    assert assay["result"] == "variant_detected"


def test_no_call_with_enough_depth_is_negative(tmp_path):
    assay, _ = adapter.build_assay(vcf(tmp_path, "chrM\t8860\t.\tA\tG\t.\tPASS\tAF=1.0"), 300, 20)
    assert assay["result"] == "negative"
    assert assay["heteroplasmy_level"] is None


@pytest.mark.parametrize("depth", [None, 0, 19])
def test_no_call_without_enough_depth_is_never_negative(tmp_path, depth):
    assay, _ = adapter.build_assay(vcf(tmp_path), depth, 20)
    assert assay["result"] == "failed"


def test_depth_exactly_at_minimum_is_negative(tmp_path):
    assay, _ = adapter.build_assay(vcf(tmp_path), 20, 20)
    assert assay["result"] == "negative"


def test_filtered_call_is_unresolved(tmp_path):
    assay, _ = adapter.build_assay(vcf(tmp_path, "chrM\t1555\t.\tA\tG\t.\tlow_depth\tAF=0.4;DP=6"), 500, 20)
    assert assay["result"] == "failed"
    assert assay["variants_detected"] == []


def test_multiallelic_takes_af_of_g(tmp_path):
    assay, _ = adapter.build_assay(vcf(tmp_path, "chrM\t1555\t.\tA\tC,G\t.\tPASS\tAF=0.1,0.6"), None, 20)
    assert assay["result"] == "variant_detected"
    assert assay["heteroplasmy_level"] == 60.0


def test_other_alt_at_1555_is_not_m1555(tmp_path):
    assay, _ = adapter.build_assay(vcf(tmp_path, "chrM\t1555\t.\tA\tC\t.\tPASS\tAF=0.9;DP=300"), None, 20)
    assert assay["result"] == "negative"  # depth taken from the record's DP


def test_wrong_reference_base_is_refused(tmp_path):
    with pytest.raises(adapter.VcfError, match="REF"):
        adapter.build_assay(vcf(tmp_path, "chrM\t1555\t.\tC\tG\t.\tPASS\tAF=1.0"), None, 20)


def test_not_a_vcf_is_refused(tmp_path):
    p = tmp_path / "x.vcf"
    p.write_text("hello\n")
    with pytest.raises(adapter.VcfError):
        adapter.build_assay(p, None, 20)


def test_missing_file_exits_nonzero(tmp_path):
    rc = adapter.main(["--vcf", str(tmp_path / "nope.vcf"), "--subject-id", "S", "--drug", "gentamicin",
                       "--route", "intravenous", "--output", str(tmp_path / "o.json")])
    assert rc == 2


# --- end to end: VCF -> adapter -> gate ---------------------------------------------------------

def test_e2e_carrier_avoid(tmp_path):
    assert verdict(tmp_path, vcf(tmp_path, "chrM\t1555\t.\tA\tG\t.\tPASS\tAF=0.75")) == "AVOID"


def test_e2e_negative_standard_precautions(tmp_path):
    assert verdict(tmp_path, vcf(tmp_path), depth=300) == "STANDARD_PRECAUTIONS"


def test_e2e_no_depth_abstain(tmp_path):
    assert verdict(tmp_path, vcf(tmp_path)) == "ABSTAIN"


def test_e2e_mother_homoplasmic_unresolved_baby_avoid(tmp_path):
    assert verdict(tmp_path, vcf(tmp_path), mother="homoplasmic") == "AVOID"


def test_e2e_mother_homoplasmic_negative_baby_is_inconsistent(tmp_path):
    assert verdict(tmp_path, vcf(tmp_path), depth=300, mother="homoplasmic") == "ABSTAIN"


def test_e2e_non_aminoglycoside_not_applicable(tmp_path):
    assert verdict(tmp_path, vcf(tmp_path), depth=300, drug="ampicillin") == "NOT_APPLICABLE"


def test_gate_input_never_says_safe(tmp_path):
    out = tmp_path / "gi.json"
    adapter.main(["--vcf", str(vcf(tmp_path)), "--subject-id", "S", "--drug", "gentamicin",
                  "--route", "intravenous", "--depth", "300", "--output", str(out)])
    import re
    text = out.read_text().lower()
    assert not re.search(r"\bsafe\b|\bcleared\b", text)  # "safety" in the schema name is fine




# --- properties (Hypothesis) --------------------------------------------------------------------

from hypothesis import example, given, settings  # noqa: E402
from hypothesis import strategies as st  # noqa: E402

_background = st.lists(
    st.tuples(st.integers(1, 16569).filter(lambda p: p != 1555), st.sampled_from("ACGT"), st.sampled_from("ACGT")),
    max_size=5,
)


def _write(tmp_dir: Path, records) -> Path:
    p = tmp_dir / "p.vcf"
    p.write_text(HEADER + "".join(f"chrM\t{pos}\t.\t{r}\t{a}\t.\tPASS\tAF=1.0\n" for pos, r, a in records))
    return p


@settings(deadline=None, max_examples=60)
@given(bg=_background, depth=st.none() | st.floats(0, 19.999) | st.just(float("nan")))
@example(bg=[], depth=float("nan"))  # found by Hypothesis: NaN depth was read as a negative
def test_property_no_call_without_adequate_depth_is_never_negative(tmp_path_factory, bg, depth):
    """Absence of a call is never read as a negative unless depth at 1555 meets the minimum."""
    assay, _ = adapter.build_assay(_write(tmp_path_factory.mktemp("v"), bg), depth, 20)
    assert assay["result"] == "failed"


@settings(deadline=None, max_examples=60)
@given(bg=_background, af=st.floats(0, 1), depth=st.none() | st.floats(0, 1000) | st.just(float("nan")))
def test_property_pass_g_call_is_always_detected(tmp_path_factory, bg, af, depth):
    """A PASS A>G call at 1555 is detected whatever the depth or allele fraction (no safe threshold)."""
    records = bg + [(1555, "A", "G")]
    p = tmp_path_factory.mktemp("v") / "p.vcf"
    p.write_text(HEADER + "".join(
        f"chrM\t{pos}\t.\t{r}\t{a}\t.\tPASS\tAF={af if pos == 1555 else 1.0}\n" for pos, r, a in records))
    assay, _ = adapter.build_assay(p, depth, 20)
    assert assay["result"] == "variant_detected"


# --- accepted FILTER values ---------------------------------------------------------------------
# Some real VCFs do not use PASS. The 1000 Genomes mitochondrial callset (callMom) marks every call
# FILTER=fa ("genotypes called from fasta file"). A genuine G call there must not become "unresolved".

FA_CALL = "MT\t1555\t.\tA\tG\t100\tfa\tVT=S;AC=1"


def test_default_still_treats_non_pass_filter_as_unresolved(tmp_path):
    assay, _ = adapter.build_assay(vcf(tmp_path, FA_CALL), 300, 20)
    assert assay["result"] == "failed"


def test_accepted_filter_makes_the_call_detected(tmp_path):
    assay, why = adapter.build_assay(vcf(tmp_path, FA_CALL), 300, 20, accept_filters=("PASS", ".", "fa"))
    assert assay["result"] == "variant_detected"
    assert assay["variants_detected"] == ["m.1555A>G"]
    assert "fa" in why  # the notes must say a non-PASS filter was accepted


def test_a_different_filter_is_still_unresolved_when_only_fa_is_accepted(tmp_path):
    rec = "MT\t1555\t.\tA\tG\t100\tlow_depth\tAF=0.4;DP=6"
    assay, _ = adapter.build_assay(vcf(tmp_path, rec), 300, 20, accept_filters=("PASS", ".", "fa"))
    assert assay["result"] == "failed"


def test_cli_accept_filter_flag_end_to_end(tmp_path):
    args = ["--vcf", str(vcf(tmp_path, FA_CALL)), "--subject-id", "SYNTH-F", "--drug", "gentamicin",
            "--route", "intravenous", "--accept-filter", "fa", "--output", str(tmp_path / "gi.json")]
    assert adapter.main(args) == 0
    gi = json.loads((tmp_path / "gi.json").read_text())
    assert gi["assay"]["result"] == "variant_detected"
    assert "fa" in gi["notes"]
    verdict_ = gate.evaluate(gi, gate.load_config())["verdict"]
    assert verdict_ == "AVOID"


def test_cli_accept_filter_accepts_comma_list_and_repeats(tmp_path):
    args = ["--vcf", str(vcf(tmp_path, "MT\t1555\t.\tA\tG\t100\tfa2\tVT=S")), "--subject-id", "SYNTH-F",
            "--drug", "gentamicin", "--route", "intravenous", "--accept-filter", "fa,other",
            "--accept-filter", "fa2", "--output", str(tmp_path / "gi.json")]
    assert adapter.main(args) == 0
    assert json.loads((tmp_path / "gi.json").read_text())["assay"]["result"] == "variant_detected"


def test_pass_filter_always_accepted_even_with_custom_list(tmp_path):
    rec = "chrM\t1555\t.\tA\tG\t.\tPASS\tAF=1.0"
    assay, _ = adapter.build_assay(vcf(tmp_path, rec), None, 20, accept_filters=("fa",))
    assert assay["result"] == "variant_detected"


def test_notes_do_not_claim_every_input_is_synthetic(tmp_path):
    """A public VCF is not synthetic: the notes must say test data / not a patient, never just SYNTHETIC."""
    out = tmp_path / "gi.json"
    adapter.main(["--vcf", str(vcf(tmp_path)), "--subject-id", "PUBLIC-1", "--drug", "gentamicin",
                  "--route", "intravenous", "--depth", "300", "--output", str(out)])
    notes = json.loads(out.read_text())["notes"]
    assert "not a real patient" in notes and not notes.startswith("SYNTHETIC")
