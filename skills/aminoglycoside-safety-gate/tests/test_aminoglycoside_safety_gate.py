"""Tests for aminoglycoside-safety-gate.

The gate is a pure, deterministic function of (gate input, calibration). These tests cover every rule
outcome and reason code, the four invariants the skill is built on, fail-closed handling of malformed
input, the config guards, determinism, the CLI and output contract, the synthetic demo, and the
ClawBio runner boundary (the shipped calibration cannot be swapped through `clawbio.py run ag-gate`).

Known-answer tests take their expected verdict from the guidelines, not from this code:

  [1] McDermott JH, et al. MT-RNR1 genotype testing for preventing aminoglycoside-mediated ototoxicity:
      a guideline developed by the UK CERSI-PGx. Br J Clin Pharmacol. 2026. doi:10.1002/bcp.70712
  [2] McDermott JH, et al. CPIC guideline for the use of aminoglycosides based on MT-RNR1 genotype.
      Clin Pharmacol Ther. 2022;111(2):366-372. PMID 34032273
"""

from __future__ import annotations

import copy
import importlib.util
import json
import random
import subprocess
import sys
from pathlib import Path

import pytest
import yaml
from hypothesis import HealthCheck, assume, given, settings
from hypothesis import strategies as st
from inline_snapshot import snapshot

from clawbio.common import demo_runner

SKILL = Path(__file__).resolve().parents[1]
REPO_ROOT = SKILL.parents[1]
SCRIPT = SKILL / "aminoglycoside_safety_gate.py"
EXAMPLES = SKILL / "examples"
SHIPPED_CONFIG = SKILL / "config" / "calibration.yaml"

spec = importlib.util.spec_from_file_location("_ag_gate_under_test", SCRIPT)
gate = importlib.util.module_from_spec(spec)
sys.modules["_ag_gate_under_test"] = gate
spec.loader.exec_module(gate)
CFG = gate.load_config()

DEMO_EXPECTED = {
    "synthetic_A_variant_detected.gate_input.json": ("AVOID", ["VARIANT_DETECTED"]),
    "synthetic_B_poc_negative.gate_input.json": ("STANDARD_PRECAUTIONS", ["NOT_ASSESSED_OTHER_VARIANTS"]),
    "synthetic_C_assay_failed.gate_input.json": ("ABSTAIN", ["ASSAY_FAILED"]),
    "synthetic_D_maternal_homoplasmic.gate_input.json": ("AVOID", ["MATERNAL_HOMOPLASMIC_VARIANT",
                                                                   "NO_TEST_AVAILABLE"]),
    # A homoplasmic maternal variant is inherited by the child [1 §11], so an infant m.1555A>G
    # negative contradicts it: the gate must not pick a side (build_plan R2 consistency check).
    "synthetic_E_inconsistent_maternal.gate_input.json": ("ABSTAIN", ["INCONSISTENT_MATERNAL_RESULT"]),
}


def base_input() -> dict:
    """A negative point-of-care test: the commonest real input, and the STANDARD_PRECAUTIONS case."""
    return {
        "schema": gate.INPUT_SCHEMA,
        "subject_id": "SYNTH-TEST",
        "subject_type": "neonate",
        "proposed_drug": "gentamicin",
        "route": "intravenous",
        "assay": {"performed": True, "platform": "point_of_care", "variants_covered": ["m.1555A>G"],
                  "result": "negative", "variants_detected": [], "heteroplasmy_level": None},
        "maternal_status": {"known": False, "variant": None, "heteroplasmy": None},
        "population": {"label": "Qatari", "published_carrier_frequency": None},
        "clinical_urgency": "high",
    }


def verdict_of(gi: dict) -> str:
    return gate.evaluate(gi, CFG)["verdict"]


def rule(decision: dict, rule_id: str) -> dict:
    return next(r for r in decision["rule_trace"] if r["rule"] == rule_id)


# ---------------------------------------------------------------------------
# Known-answer tests: the verdict each guideline implies
# ---------------------------------------------------------------------------


def test_negative_result_is_standard_precautions_not_abstain():
    """Both guidelines recommend standard dosing, shortest course and monitoring when no variant is
    found [1][2]. A negative single-variant test is therefore a reportability state, not an
    abstention - the draft design that abstained here contradicted the guideline."""
    decision = gate.evaluate(base_input(), CFG)
    assert decision["verdict"] == "STANDARD_PRECAUTIONS"
    assert decision["reason_codes"][0] == "NOT_ASSESSED_OTHER_VARIANTS"
    assert decision["allowed_claims"]["m1555ag_assayed_and_not_detected"] is True


def test_negative_result_is_never_a_clearance():
    """Absence of a variant does not eliminate the risk of aminoglycoside-induced hearing loss [1]."""
    decision = gate.evaluate(base_input(), CFG)
    assert decision["allowed_claims"]["carrier_status_excluded"] is False
    assert decision["not_assessed"] == ["m.1494C>T", "m.1095T>C"]
    assert gate.NOT_A_CLEARANCE in gate.render_report(decision)


def test_detected_variant_avoids_at_any_level():
    """Avoidance is recommended at any detectable variant level; no safe heteroplasmy threshold
    exists [1][2]. 0.5% heteroplasmy and an unreported level must both give AVOID."""
    for level in (None, 0.5, 1, 49.9, 100):
        gi = base_input()
        gi["assay"].update(result="variant_detected", variants_detected=["m.1555A>G"],
                           heteroplasmy_level=level)
        decision = gate.evaluate(gi, CFG)
        assert decision["verdict"] == "AVOID", level
        assert decision["reason_codes"] == ["VARIANT_DETECTED"]
        assert decision["allowed_claims"]["aminoglycoside_avoidance_indicated"] is True


def test_maternal_homoplasmic_avoids_without_an_infant_test():
    """A homoplasmic maternal variant is inherited by the child, so no confirmatory infant testing is
    needed to act [1 section 11]."""
    gi = base_input()
    gi["assay"] = {"performed": False, "platform": None, "variants_covered": [], "result": None,
                   "variants_detected": [], "heteroplasmy_level": None}
    gi["maternal_status"] = {"known": True, "variant": "m.1555A>G", "heteroplasmy": "homoplasmic"}
    decision = gate.evaluate(gi, CFG)
    assert decision["verdict"] == "AVOID"
    assert decision["primary_reason"]["code"] == "MATERNAL_HOMOPLASMIC_VARIANT"
    assert rule(decision, "A4")["outcome"] == "fail"


def test_maternal_heteroplasmic_with_unresolved_infant_abstains():
    """A heteroplasmic mother's child may or may not carry the variant: testing the infant can be
    considered [1]. With no infant result the gate abstains and says to test, not to delay."""
    gi = base_input()
    gi["assay"] = {"performed": False, "platform": None, "variants_covered": [], "result": None,
                   "variants_detected": [], "heteroplasmy_level": None}
    gi["maternal_status"] = {"known": True, "variant": "m.1555A>G", "heteroplasmy": "heteroplasmic"}
    decision = gate.evaluate(gi, CFG)
    assert decision["verdict"] == "ABSTAIN"
    assert "MATERNAL_HETEROPLASMIC_TEST_INFANT" in decision["reason_codes"]
    assert decision["do_not_delay_treatment"] is True


def test_maternal_heteroplasmic_with_a_resolved_infant_result_defers_to_the_infant():
    gi = base_input()
    gi["maternal_status"] = {"known": True, "variant": "m.1555A>G", "heteroplasmy": "heteroplasmic"}
    decision = gate.evaluate(gi, CFG)
    assert decision["verdict"] == "STANDARD_PRECAUTIONS"
    assert rule(decision, "A4")["outcome"] == "note"


# ---------------------------------------------------------------------------
# Rule-by-rule coverage
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("result,code", [("failed", "ASSAY_FAILED"), ("not_returned", "RESULT_NOT_RETURNED")])
def test_unresolved_assay_abstains(result, code):
    gi = base_input()
    gi["assay"]["result"] = result
    decision = gate.evaluate(gi, CFG)
    assert decision["verdict"] == "ABSTAIN"
    assert decision["primary_reason"]["code"] == code
    assert decision["do_not_delay_treatment"] is True


def test_no_test_performed_abstains():
    gi = base_input()
    gi["assay"] = {"performed": False, "platform": None, "variants_covered": [], "result": None,
                   "variants_detected": [], "heteroplasmy_level": None}
    decision = gate.evaluate(gi, CFG)
    assert decision["verdict"] == "ABSTAIN"
    assert decision["primary_reason"]["code"] == "NO_TEST_AVAILABLE"


def test_coverage_is_not_inferred_from_the_result():
    """An assay that never looked at m.1555A>G reports a negative for the variants it does cover.
    Reading coverage off the reported variants would turn that into a negative m.1555A>G result."""
    gi = base_input()
    gi["assay"]["variants_covered"] = ["m.1494C>T"]
    decision = gate.evaluate(gi, CFG)
    assert decision["verdict"] == "ABSTAIN"
    assert decision["primary_reason"]["code"] == "ASSAY_DOES_NOT_COVER_M1555"


def test_non_aminoglycoside_is_not_applicable():
    gi = base_input()
    gi["proposed_drug"] = "benzylpenicillin"
    decision = gate.evaluate(gi, CFG)
    assert decision["verdict"] == "NOT_APPLICABLE"
    assert decision["reason_codes"] == ["DRUG_NOT_AMINOGLYCOSIDE"]
    assert [r["outcome"] for r in decision["rule_trace"][2:]] == ["not_applicable"] * 4


def test_unrecognised_drug_abstains_rather_than_guessing():
    """A name on neither list must not be silently treated as out of scope: an aminoglycoside the
    config has never heard of would then be reported as not applicable."""
    gi = base_input()
    gi["proposed_drug"] = "isepamicin"
    decision = gate.evaluate(gi, CFG)
    assert decision["verdict"] == "ABSTAIN"
    assert decision["reason_codes"] == ["DRUG_UNRECOGNISED"]


def test_a_definite_out_of_scope_fact_outranks_an_unknown_name():
    gi = base_input()
    gi["proposed_drug"] = "isepamicin"
    gi["route"] = "topical"
    decision = gate.evaluate(gi, CFG)
    assert decision["verdict"] == "NOT_APPLICABLE"
    assert decision["reason_codes"] == ["ROUTE_OUT_OF_SCOPE", "DRUG_UNRECOGNISED"]


@pytest.mark.parametrize("route", ["topical", "enteral"])
def test_out_of_scope_route_is_not_applicable(route):
    gi = base_input()
    gi["route"] = route
    assert verdict_of(gi) == "NOT_APPLICABLE"


def test_drug_alias_is_normalised():
    gi = base_input()
    gi["proposed_drug"] = "  Gentamycin "
    decision = gate.evaluate(gi, CFG)
    assert decision["verdict"] == "STANDARD_PRECAUTIONS"
    assert rule(decision, "A2")["outcome"] == "pass"


def test_non_neonate_is_not_applicable():
    gi = base_input()
    gi["subject_type"] = "adult"
    decision = gate.evaluate(gi, CFG)
    assert decision["verdict"] == "NOT_APPLICABLE"
    assert "SUBJECT_OUT_OF_SCOPE" in decision["reason_codes"]


def test_scope_outranks_a_detected_variant():
    """A detected variant does not make topical neomycin an in-scope question; the report still shows
    the detection in the A2 detail and the trace."""
    gi = base_input()
    gi["proposed_drug"] = "neomycin"
    gi["route"] = "topical"
    gi["assay"].update(result="variant_detected", variants_detected=["m.1555A>G"])
    assert verdict_of(gi) == "NOT_APPLICABLE"


def test_population_frequency_is_annotation_only():
    gi = base_input()
    without = gate.evaluate(gi, CFG)
    assert without["annotation_codes"] == ["NO_LOCAL_FREQUENCY"]
    gi["population"]["published_carrier_frequency"] = {"value": 0.00142,
                                                       "citation": "CERSI-PGx 2026 Table 1, Near Eastern"}
    with_freq = gate.evaluate(gi, CFG)
    assert with_freq["verdict"] == without["verdict"]
    assert rule(with_freq, "A6")["outcome"] == "pass"
    assert rule(with_freq, "A6")["effect"] is None


def test_a_bare_frequency_without_a_citation_is_refused():
    gi = base_input()
    gi["population"]["published_carrier_frequency"] = 0.00142
    decision = gate.evaluate(gi, CFG)
    assert decision["verdict"] == "ABSTAIN"
    assert decision["reason_codes"] == ["INVALID_GATE_INPUT"]


def test_inconsistent_maternal_result_abstains():
    """A homoplasmic maternal variant is inherited, so an infant negative alongside it means one of
    the two results is wrong. The gate refuses both readings."""
    gi = base_input()
    gi["maternal_status"] = {"known": True, "variant": "m.1555A>G", "heteroplasmy": "homoplasmic"}
    decision = gate.evaluate(gi, CFG)
    assert decision["verdict"] == "ABSTAIN"
    assert decision["reason_codes"] == ["INCONSISTENT_MATERNAL_RESULT"]


def test_unknown_maternal_heteroplasmy_is_missing_evidence_not_an_assumption():
    """homoplasmic and heteroplasmic lead to different verdicts (AVOID vs ABSTAIN), so a null level
    beside a known maternal variant is an input error, not a default."""
    gi = base_input()
    gi["maternal_status"] = {"known": True, "variant": "m.1555A>G", "heteroplasmy": None}
    assert verdict_of(gi) == "ABSTAIN"


# ---------------------------------------------------------------------------
# The four invariants
# ---------------------------------------------------------------------------

DRUGS = ["gentamicin", "amikacin", "benzylpenicillin", "isepamicin", "", "GENTAMYCIN"]
ROUTES = ["intravenous", "intramuscular", "inhaled", "topical", "enteral", "oral", None]
RESULTS = [None] + list(gate.ASSAY_RESULTS) + ["pending"]


@st.composite
def gate_inputs(draw) -> dict:
    """Inputs across the whole domain, valid and invalid, including contradictory combinations."""
    performed = draw(st.booleans())
    covered = draw(st.lists(st.sampled_from(["m.1555A>G", "m.1494C>T", "m.1095T>C"]), max_size=3,
                            unique=True))
    detected = draw(st.lists(st.sampled_from(["m.1555A>G", "m.1494C>T"]), max_size=2, unique=True))
    return {
        "schema": draw(st.sampled_from([gate.INPUT_SCHEMA, "wrong.schema.v9"])),
        "subject_id": draw(st.sampled_from(["SYNTH-X", "", None])),
        "subject_type": draw(st.sampled_from(["neonate", "adult", None])),
        "proposed_drug": draw(st.sampled_from(DRUGS)),
        "route": draw(st.sampled_from(ROUTES)),
        "assay": {"performed": performed, "platform": draw(st.sampled_from(["point_of_care", "lab", None])),
                  "variants_covered": covered, "result": draw(st.sampled_from(RESULTS)),
                  "variants_detected": detected,
                  "heteroplasmy_level": draw(st.none() | st.floats(0, 100) | st.just(float("nan"))
                                             | st.just(-1.0) | st.just(101.0))},
        "maternal_status": {"known": draw(st.booleans()),
                            "variant": draw(st.sampled_from([None, "m.1555A>G", "m.1494C>T"])),
                            "heteroplasmy": draw(st.sampled_from([None, "homoplasmic", "heteroplasmic",
                                                                  "unknown"]))},
        "population": {"label": draw(st.sampled_from(["Qatari", None, ""])),
                       "published_carrier_frequency": draw(st.none() | st.just(0.001)
                                                           | st.just({"value": 0.001, "citation": "x"})
                                                           | st.just({"value": 2.0, "citation": "x"}))},
        "clinical_urgency": draw(st.sampled_from(["high", "standard", None, "very high"])),
    }


@settings(max_examples=250, deadline=None, suppress_health_check=[HealthCheck.too_slow])
@given(gate_inputs())
def test_invariants_hold_for_every_input(gi):
    """Four invariants, over the whole input domain:
    1. the verdict is always one of the four, 2. the gate never recommends delay,
    3. carrier status is never excluded and no risk is quantified, 4. it never raises."""
    decision = gate.evaluate(gi, CFG)
    assert decision["verdict"] in gate.VERDICTS
    assert decision["do_not_delay_treatment"] is True
    assert decision["allowed_claims"]["carrier_status_excluded"] is False
    assert decision["allowed_claims"]["quantified_risk"] is False
    assert all(c in gate.REASON_CODES for c in decision["reason_codes"] + decision["annotation_codes"])
    gate.render_report(decision)  # rendering must not raise either


@settings(max_examples=200, deadline=None)
@given(gate_inputs(), st.sampled_from(["high", "standard", None]))
def test_urgency_never_changes_the_verdict(gi, urgency):
    """clinical_urgency is recorded and reported, never an input to the decision [1]: a result must
    not become reportable because the clinician is in a hurry, or less so because they are not."""
    assume(gi["clinical_urgency"] in ("high", "standard", None))
    other = copy.deepcopy(gi)
    other["clinical_urgency"] = urgency
    assert verdict_of(gi) == verdict_of(other)


@settings(max_examples=100, deadline=None)
@given(gate_inputs())
def test_the_verdict_does_not_depend_on_key_order(gi):
    shuffled_keys = list(gi)
    random.Random(0).shuffle(shuffled_keys)
    assert verdict_of(gi) == verdict_of({k: gi[k] for k in shuffled_keys})


@settings(max_examples=100, deadline=None)
@given(gate_inputs())
def test_the_decision_is_deterministic(gi):
    first = gate.evaluate(copy.deepcopy(gi), CFG)
    second = gate.evaluate(copy.deepcopy(gi), CFG)
    assert json.dumps(first, sort_keys=True, default=str) == json.dumps(second, sort_keys=True, default=str)


@pytest.mark.parametrize("bad", [None, [], "text", 42, {}, {"schema": gate.INPUT_SCHEMA}])
def test_malformed_input_fails_closed(bad):
    decision = gate.evaluate(bad, CFG)
    assert decision["verdict"] == "ABSTAIN"
    assert decision["reason_codes"] == ["INVALID_GATE_INPUT"]
    assert decision["do_not_delay_treatment"] is True


def test_nan_heteroplasmy_is_rejected():
    """NaN compares false against every bound, so a range check written the other way round would
    let it through as a detected variant with an unknown level."""
    gi = base_input()
    gi["assay"].update(result="variant_detected", variants_detected=["m.1555A>G"],
                       heteroplasmy_level=float("nan"))
    assert verdict_of(gi) == "ABSTAIN"


def test_input_digest_changes_with_the_input():
    a = gate.evaluate(base_input(), CFG)["provenance"]["input_digest"]
    gi = base_input()
    gi["subject_id"] = "SYNTH-OTHER"
    assert a != gate.evaluate(gi, CFG)["provenance"]["input_digest"]


# ---------------------------------------------------------------------------
# Config guards
# ---------------------------------------------------------------------------


def write_config(tmp_path: Path, **overrides) -> Path:
    cfg = yaml.safe_load(SHIPPED_CONFIG.read_text())
    for dotted, value in overrides.items():
        section, _, key = dotted.partition(".")
        cfg[section][key] = value
    path = tmp_path / "calibration.yaml"
    path.write_text(yaml.safe_dump(cfg))
    return path


@pytest.mark.parametrize("override,needle", [
    ({"heteroplasmy.threshold": 20}, "no safe heteroplasmy threshold"),
    ({"population_reference.quote_frequency_in_verdict": True}, "never an input to the verdict"),
    ({"urgency.may_weaken_verdict": True}, "never weakens a verdict"),
    ({"scope.variant": "m.1494C>T"}, "this gate's evidence is specific to it"),
    ({"scope.aminoglycosides": []}, "non-empty list"),
])
def test_config_refuses_to_enable_what_the_guideline_forbids(tmp_path, override, needle):
    """These are not tunables. A config that would let the gate threshold on heteroplasmy, feed a
    frequency into the verdict, or weaken a verdict on urgency must not load at all."""
    with pytest.raises(ValueError, match=needle):
        gate.load_config(write_config(tmp_path, **override))


def test_a_drug_on_both_lists_is_refused(tmp_path):
    cfg = yaml.safe_load(SHIPPED_CONFIG.read_text())
    cfg["scope"]["non_aminoglycosides"].append("gentamicin")
    path = tmp_path / "calibration.yaml"
    path.write_text(yaml.safe_dump(cfg))
    with pytest.raises(ValueError, match="both drug lists"):
        gate.load_config(path)


def test_the_shipped_config_is_canonical():
    assert gate.load_config()["_canonical"] is True


def test_an_alternative_config_is_labelled_non_canonical(tmp_path):
    cfg = yaml.safe_load(SHIPPED_CONFIG.read_text())
    cfg["calibration_version"] = "test-only"
    path = tmp_path / "calibration.yaml"
    path.write_text(yaml.safe_dump(cfg))
    loaded = gate.load_config(path)
    assert loaded["_canonical"] is False
    decision = gate.evaluate(base_input(), loaded)
    assert decision["provenance"]["config_canonical"] is False
    assert gate.NON_CANONICAL_NOTE in gate.render_report(decision)


# ---------------------------------------------------------------------------
# Demo, CLI and output contract
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("name,expected", sorted(DEMO_EXPECTED.items()))
def test_demo_fixtures_give_the_documented_verdicts(name, expected):
    decision = gate.read_gate_input(EXAMPLES / name, CFG)
    assert (decision["verdict"], decision["reason_codes"]) == expected


def test_every_demo_fixture_is_labelled_synthetic():
    for path in sorted(EXAMPLES.glob("*.gate_input.json")):
        assert "SYNTHETIC" in json.loads(path.read_text())["notes"], path.name


def run_cli(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(SCRIPT), *args], capture_output=True, text=True,
                          cwd=REPO_ROOT)


def test_cli_demo_writes_the_full_bundle(tmp_path):
    proc = run_cli("--demo", "--output", str(tmp_path))
    assert proc.returncode == 0, proc.stderr
    for name in ("report.md", "result.json", "reproducibility/commands.sh",
                 "reproducibility/environment.yml", "reproducibility/checksums.sha256"):
        assert (tmp_path / name).is_file(), name
    result = json.loads((tmp_path / "result.json").read_text())
    assert result["summary"]["verdict_counts"] == {"AVOID": 2, "STANDARD_PRECAUTIONS": 1, "ABSTAIN": 2,
                                                  "NOT_APPLICABLE": 0}
    assert result["summary"]["synthetic_demo"] is True
    assert result["summary"]["variant_assessed"] == "m.1555A>G"
    report = (tmp_path / "report.md").read_text()
    assert "m.1494C>T" in report and "m.1095T>C" in report
    assert "do_not_delay_treatment` is true in every decision" in report


def test_cli_runs_are_byte_identical(tmp_path):
    first, second = tmp_path / "a", tmp_path / "b"
    assert run_cli("--demo", "--output", str(first)).returncode == 0
    assert run_cli("--demo", "--output", str(second)).returncode == 0
    for name in ("report.md", "result.json"):
        assert (first / name).read_bytes() == (second / name).read_bytes(), name


def test_cli_abstain_still_exits_zero(tmp_path):
    bad = tmp_path / "bad.json"
    bad.write_text("{not json")
    proc = run_cli("--input", str(bad), "--output", str(tmp_path / "out"))
    assert proc.returncode == 0, proc.stderr
    assert "ABSTAIN" in proc.stdout
    decisions = json.loads((tmp_path / "out" / "result.json").read_text())["data"]["decisions"]
    assert decisions[0]["reason_codes"] == ["INVALID_GATE_INPUT"]


def test_cli_usage_errors_exit_two(tmp_path):
    assert run_cli("--output", str(tmp_path)).returncode == 2            # neither --input nor --demo
    assert run_cli("--input", str(tmp_path / "missing.json"), "--output", str(tmp_path)).returncode == 2


def test_the_disclaimer_is_on_every_report(tmp_path):
    assert run_cli("--demo", "--output", str(tmp_path)).returncode == 0
    report = (tmp_path / "report.md").read_text()
    assert "not a medical device" in report
    assert "Consult a healthcare professional" in report       # the ClawBio disclaimer
    assert "never reports a neonate as safe" in report


def test_the_runner_cannot_swap_the_calibration(tmp_path):
    """`clawbio.py run ag-gate` must not forward --config (INT-001 drops flags outside
    allowed_extra_flags), so a run through the runner always uses the shipped calibration and an
    agent cannot change a verdict by pointing the gate at a different one."""
    from clawbio.cli import SKILLS
    assert SKILLS["ag-gate"]["allowed_extra_flags"] == set()
    alternative = tmp_path / "other.yaml"
    cfg = yaml.safe_load(SHIPPED_CONFIG.read_text())
    cfg["calibration_version"] = "swapped-by-an-agent"
    alternative.write_text(yaml.safe_dump(cfg))
    out = tmp_path / "out"
    proc = subprocess.run([sys.executable, "clawbio.py", "run", "ag-gate", "--demo", "--output",
                           str(out), "--config", str(alternative)],
                          capture_output=True, text=True, cwd=REPO_ROOT)
    assert proc.returncode == 0, proc.stderr
    summary = json.loads((out / "result.json").read_text())["summary"]
    assert summary["calibration_version"] == CFG["calibration_version"] != "swapped-by-an-agent"
    assert summary["config_canonical"] is True


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    """Pins the demo's outputs, so a change that moves a verdict or a reason code fails CI."""
    assert demo_runner.demo_outputs("aminoglycoside-safety-gate", tmp_path) == snapshot({'report.md': """\
# Aminoglycoside Safety Gate Report

One gene, one variant: **MT-RNR1 m.1555A>G**. Not assessed: m.1494C>T, m.1095T>C.

**Mode**: demo, 5 SYNTHETIC gate inputs bundled with the skill (invented values; no real neonate, no real assay run, no patient data)
**Calibration**: `2026.12.03-1` (canonical; config sha256:bd3036cab8c293eb93841370ac410856b2c299787ec47559a38646326fd369ee) · **Gate**: 0.1.0

| Input | Subject | Drug | Verdict | Primary reason | Reason codes |
|---|---|---|---|---|---|
| synthetic_A_variant_detected.gate_input.json | SYNTH-A | gentamicin | **AVOID** | VARIANT_DETECTED | VARIANT_DETECTED |
| synthetic_B_poc_negative.gate_input.json | SYNTH-B | gentamicin | **STANDARD_PRECAUTIONS** | NOT_ASSESSED_OTHER_VARIANTS | NOT_ASSESSED_OTHER_VARIANTS |
| synthetic_C_assay_failed.gate_input.json | SYNTH-C | amikacin | **ABSTAIN** | ASSAY_FAILED | ASSAY_FAILED |
| synthetic_D_maternal_homoplasmic.gate_input.json | SYNTH-D | gentamicin | **AVOID** | MATERNAL_HOMOPLASMIC_VARIANT | MATERNAL_HOMOPLASMIC_VARIANT, NO_TEST_AVAILABLE |
| synthetic_E_inconsistent_maternal.gate_input.json | SYNTH-E | gentamicin | **ABSTAIN** | INCONSISTENT_MATERNAL_RESULT | INCONSISTENT_MATERNAL_RESULT |

**AVOID**: use a non-aminoglycoside regimen unless no effective alternative exists; do not delay treatment; **STANDARD_PRECAUTIONS**: m.1555A>G was assayed and not detected; standard dosing, shortest feasible course, drug monitoring and hearing surveillance - not a clearance; **ABSTAIN**: nothing may be concluded about m.1555A>G status; treat per local microbiology guidance and do not delay treatment; **NOT_APPLICABLE**: this gate does not apply to this subject, drug or route.

`do_not_delay_treatment` is true in every decision above. The gate has no path that recommends delaying or withholding antibiotics.

## SYNTH-A · gentamicin

**Verdict: AVOID** (VARIANT_DETECTED)

use a non-aminoglycoside regimen unless no effective alternative exists; do not delay treatment

m.1555A>G was detected in the infant. Avoidance is recommended at any detectable level.

Detail: m.1555A>G detected (level not reported); no threshold is applied

> **Clinical urgency recorded as high.** **Do not delay antibiotic treatment.** Choosing and arranging a non-aminoglycoside regimen must not hold up treatment.

### What may be reported

- m.1555A>G assayed and not detected: no
- Aminoglycoside avoidance indicated: yes

### What may NOT be reported

- That the neonate is not a carrier. `carrier_status_excluded: false`
- That the neonate is safe or cleared. The gate has no such verdict.
- Any numeric risk estimate. `quantified_risk: false`

### Not assessed

`not_assessed: [m.1494C>T, m.1095T>C]` — outside this gate's scope and never reported as absent. Absence of a variant does not eliminate the risk of aminoglycoside-induced hearing loss.

### Rule trace

| Rule | Question | Outcome | Detail |
|---|---|---|---|
| A1 INPUT_VALID | Is the gate input well-formed, in range and internally consistent? | pass | schema v1, 18 fields read |
| A2 SCOPE | Is this an in-scope subject, drug and route (a neonate, an aminoglycoside, given systemically)? | pass | gentamicin, intravenous, neonate |
| A3 VARIANT_DETECTED | Was m.1555A>G detected in the infant, at any heteroplasmy level? | fail -> AVOID | m.1555A>G detected (level not reported); no threshold is applied |
| A4 MATERNAL | Does the mother carry homoplasmic m.1555A>G? | pass | no maternal result known |
| A5 ASSAY_RESOLVED | Did a usable infant m.1555A>G result exist? | pass | result 'variant_detected' from 'point_of_care', which covers m.1555A>G |
| A6 POPULATION_REFERENCE | Is a published carrier frequency available for the stated population? | note | no published carrier frequency supplied for Qatari; the gate quotes none |

Annotations (never change the verdict): NO_LOCAL_FREQUENCY.

### What would change the result

- VARIANT_DETECTED: nothing in this gate: a detected variant is not revisited. A positive point-of-care result should be confirmed by laboratory testing, but treatment is not held for the confirmation

Variant assessed m.1555A>G; calibration 2026.12.03-1; gate 0.1.0; input sha256:9635e5214276b358034af316697ba44b08e688e361269f216221f36c958022a0

## SYNTH-B · gentamicin

**Verdict: STANDARD_PRECAUTIONS** (NOT_ASSESSED_OTHER_VARIANTS)

m.1555A>G was assayed and not detected; standard dosing, shortest feasible course, drug monitoring and hearing surveillance - not a clearance

m.1555A>G was assayed and not detected. The other predisposing MT-RNR1 variants were not assessed by this gate, and absence of a variant does not eliminate the risk of aminoglycoside-induced hearing loss.

Detail: m.1555A>G assayed and not detected

### What may be reported

- m.1555A>G assayed and not detected: yes
- Aminoglycoside avoidance indicated: no

### What may NOT be reported

- That the neonate is not a carrier. `carrier_status_excluded: false`
- That the neonate is safe or cleared. The gate has no such verdict.
- Any numeric risk estimate. `quantified_risk: false`

### Not assessed

`not_assessed: [m.1494C>T, m.1095T>C]` — outside this gate's scope and never reported as absent. Absence of a variant does not eliminate the risk of aminoglycoside-induced hearing loss.

Reaching STANDARD_PRECAUTIONS establishes only that m.1555A>G was assayed and not detected. It does not exclude m.1494C>T or m.1095T>C (not assessed by this gate), other genetic determinants, or non-genetic ototoxicity: prematurity, renal impairment, a severe inflammatory response, prolonged exposure or high drug levels. Having tolerated an aminoglycoside before does not abolish the risk from later doses.

### Rule trace

| Rule | Question | Outcome | Detail |
|---|---|---|---|
| A1 INPUT_VALID | Is the gate input well-formed, in range and internally consistent? | pass | schema v1, 18 fields read |
| A2 SCOPE | Is this an in-scope subject, drug and route (a neonate, an aminoglycoside, given systemically)? | pass | gentamicin, intravenous, neonate |
| A3 VARIANT_DETECTED | Was m.1555A>G detected in the infant, at any heteroplasmy level? | pass | m.1555A>G not among detected variants |
| A4 MATERNAL | Does the mother carry homoplasmic m.1555A>G? | pass | no maternal result known |
| A5 ASSAY_RESOLVED | Did a usable infant m.1555A>G result exist? | pass | result 'negative' from 'point_of_care', which covers m.1555A>G |
| A6 POPULATION_REFERENCE | Is a published carrier frequency available for the stated population? | note | no published carrier frequency supplied for Qatari; the gate quotes none |

Annotations (never change the verdict): NO_LOCAL_FREQUENCY.

### What would change the result

- VARIANT_DETECTED: m.1555A>G detected at any heteroplasmy level, or a homoplasmic maternal m.1555A>G result, would make this AVOID
- NOT_ASSESSED_OTHER_VARIANTS: testing m.1494C>T and m.1095T>C (outside this gate) could reveal a different risk; a negative result there would still not be a clearance

Variant assessed m.1555A>G; calibration 2026.12.03-1; gate 0.1.0; input sha256:b97079e9caca2c042697dafab25e4be531042fbc8101dcf55c3e4971f0dbf56b

## SYNTH-C · amikacin

**Verdict: ABSTAIN** (ASSAY_FAILED)

nothing may be concluded about m.1555A>G status; treat per local microbiology guidance and do not delay treatment

The m.1555A>G assay ran and returned no usable result.

Detail: platform 'point_of_care' returned no usable result

> **Clinical urgency recorded as high.** **Do not delay antibiotic treatment.** Where a result is unavailable and treatment is urgent, aminoglycoside treatment should not be delayed: follow local microbiology guidance for the antibiotic pathway.

### What may be reported

- m.1555A>G assayed and not detected: no
- Aminoglycoside avoidance indicated: no

### What may NOT be reported

- That the neonate is not a carrier. `carrier_status_excluded: false`
- That the neonate is safe or cleared. The gate has no such verdict.
- Any numeric risk estimate. `quantified_risk: false`

### Not assessed

`not_assessed: [m.1494C>T, m.1095T>C]` — outside this gate's scope and never reported as absent. Absence of a variant does not eliminate the risk of aminoglycoside-induced hearing loss.

### Rule trace

| Rule | Question | Outcome | Detail |
|---|---|---|---|
| A1 INPUT_VALID | Is the gate input well-formed, in range and internally consistent? | pass | schema v1, 18 fields read |
| A2 SCOPE | Is this an in-scope subject, drug and route (a neonate, an aminoglycoside, given systemically)? | pass | amikacin, intravenous, neonate |
| A3 VARIANT_DETECTED | Was m.1555A>G detected in the infant, at any heteroplasmy level? | pass | m.1555A>G not among detected variants |
| A4 MATERNAL | Does the mother carry homoplasmic m.1555A>G? | pass | no maternal result known |
| A5 ASSAY_RESOLVED | Did a usable infant m.1555A>G result exist? | fail -> ABSTAIN | platform 'point_of_care' returned no usable result |
| A6 POPULATION_REFERENCE | Is a published carrier frequency available for the stated population? | note | no published carrier frequency supplied for an unstated population; the gate quotes none |

Annotations (never change the verdict): NO_LOCAL_FREQUENCY.

### What would change the result

- ASSAY_FAILED: a returned m.1555A>G result from a platform that covers it. Do not delay treatment while waiting: follow local microbiology guidance, and flag the infant for a repeat test and hearing surveillance

Variant assessed m.1555A>G; calibration 2026.12.03-1; gate 0.1.0; input sha256:0735d5af5dd5a240ccec4383bfdf002fe7d9afef428f6e33ac69b6c52eecf75d

## SYNTH-D · gentamicin

**Verdict: AVOID** (MATERNAL_HOMOPLASMIC_VARIANT)

use a non-aminoglycoside regimen unless no effective alternative exists; do not delay treatment

The mother carries homoplasmic m.1555A>G, which the infant inherits; no confirmatory infant test is needed to act.

Detail: mother homoplasmic for m.1555A>G; the infant inherits it, so no confirmatory infant test is needed to act

> **Clinical urgency recorded as high.** **Do not delay antibiotic treatment.** Choosing and arranging a non-aminoglycoside regimen must not hold up treatment.

### What may be reported

- m.1555A>G assayed and not detected: no
- Aminoglycoside avoidance indicated: yes

### What may NOT be reported

- That the neonate is not a carrier. `carrier_status_excluded: false`
- That the neonate is safe or cleared. The gate has no such verdict.
- Any numeric risk estimate. `quantified_risk: false`

### Not assessed

`not_assessed: [m.1494C>T, m.1095T>C]` — outside this gate's scope and never reported as absent. Absence of a variant does not eliminate the risk of aminoglycoside-induced hearing loss.

### Rule trace

| Rule | Question | Outcome | Detail |
|---|---|---|---|
| A1 INPUT_VALID | Is the gate input well-formed, in range and internally consistent? | pass | schema v1, 18 fields read |
| A2 SCOPE | Is this an in-scope subject, drug and route (a neonate, an aminoglycoside, given systemically)? | pass | gentamicin, intravenous, neonate |
| A3 VARIANT_DETECTED | Was m.1555A>G detected in the infant, at any heteroplasmy level? | pass | m.1555A>G not among detected variants |
| A4 MATERNAL | Does the mother carry homoplasmic m.1555A>G? | fail -> AVOID | mother homoplasmic for m.1555A>G; the infant inherits it, so no confirmatory infant test is needed to act |
| A5 ASSAY_RESOLVED | Did a usable infant m.1555A>G result exist? | fail -> ABSTAIN | no m.1555A>G test was performed |
| A6 POPULATION_REFERENCE | Is a published carrier frequency available for the stated population? | note | no published carrier frequency supplied for Qatari; the gate quotes none |

Annotations (never change the verdict): NO_LOCAL_FREQUENCY.

### What would change the result

- MATERNAL_HOMOPLASMIC_VARIANT: nothing in this gate; testing maternal relatives is not required either
- NO_TEST_AVAILABLE: a returned m.1555A>G result from a platform that covers it. Do not delay treatment while waiting: follow local microbiology guidance, and flag the infant for a repeat test and hearing surveillance

Variant assessed m.1555A>G; calibration 2026.12.03-1; gate 0.1.0; input sha256:0285b684fcb152c4f2a599e497790a436eb7f6e07a338933874350da3fcb10a5

## SYNTH-E · gentamicin

**Verdict: ABSTAIN** (INCONSISTENT_MATERNAL_RESULT)

nothing may be concluded about m.1555A>G status; treat per local microbiology guidance and do not delay treatment

The infant's assay reports m.1555A>G as not detected while the mother is recorded as homoplasmic, which cannot both be true: a homoplasmic maternal variant is inherited by the child.

Detail: the infant's assay reports m.1555A>G as not detected while the mother is recorded as homoplasmic; a homoplasmic maternal variant is inherited, so one of the two results is wrong - recheck the sample identity before acting

> **Clinical urgency recorded as high.** **Do not delay antibiotic treatment.** Where a result is unavailable and treatment is urgent, aminoglycoside treatment should not be delayed: follow local microbiology guidance for the antibiotic pathway.

### What may be reported

- m.1555A>G assayed and not detected: no
- Aminoglycoside avoidance indicated: no

### What may NOT be reported

- That the neonate is not a carrier. `carrier_status_excluded: false`
- That the neonate is safe or cleared. The gate has no such verdict.
- Any numeric risk estimate. `quantified_risk: false`

### Not assessed

`not_assessed: [m.1494C>T, m.1095T>C]` — outside this gate's scope and never reported as absent. Absence of a variant does not eliminate the risk of aminoglycoside-induced hearing loss.

### Rule trace

| Rule | Question | Outcome | Detail |
|---|---|---|---|
| A1 INPUT_VALID | Is the gate input well-formed, in range and internally consistent? | fail -> ABSTAIN | the infant's assay reports m.1555A>G as not detected while the mother is recorded as homoplasmic; a homoplasmic maternal variant is inherited, so one of the two results is wrong - recheck the sample identity before acting |

### What would change the result

- INCONSISTENT_MATERNAL_RESULT: a well-formed gate input conforming to schema aminoglycoside-safety-gate.input.v1 (SKILL.md, Input Formats), built from the actual assay and maternal evidence

Variant assessed m.1555A>G; calibration 2026.12.03-1; gate 0.1.0; input sha256:563a9adf1107e6304d2d91755ed5d11d069f9bc7f8a959826f43c0ac0cc443f6

---

*Research software, not a medical device. This is decision support for a qualified clinician: not a prescribing decision, not a diagnosis, and not a substitute for the responsible clinician's judgement. STANDARD_PRECAUTIONS is a reportability state, never a clearance - it means only that m.1555A>G was assayed and not detected. The gate assesses one variant, never reports a neonate as safe, never quotes a risk figure, and never recommends delaying or withholding antibiotics. ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "skill": "aminoglycoside-safety-gate",
  "version": "0.1.0",
  "input_checksum": "",
  "datasets": {
    "synthetic_A_variant_detected.gate_input.json": "sha256:a842896ae795cd5176b39a88b57ebf848eb5a3791f9a891fc199d3d8f3170702",
    "synthetic_B_poc_negative.gate_input.json": "sha256:8697ac37c3dfa6c850da6fd2685f26e30be84de7d43c595de989002e32787437",
    "synthetic_C_assay_failed.gate_input.json": "sha256:95c4ce7eb02f062b1fe68576a8c205bf63f96741773c775b3919fbc8f7256eed",
    "synthetic_D_maternal_homoplasmic.gate_input.json": "sha256:f618b30fb3be445ab7e52191b4fca239a764037a227b0974d9ddfbba70078a3e",
    "synthetic_E_inconsistent_maternal.gate_input.json": "sha256:1d1c68352081a83b58ff43c93b487ddfaeae012beeb17613d66fd3b40980b22a"
  },
  "summary": {
    "mode": "demo",
    "synthetic_demo": true,
    "n_inputs": 5,
    "variant_assessed": "m.1555A>G",
    "not_assessed": [
      "m.1494C>T",
      "m.1095T>C"
    ],
    "verdict_counts": {
      "AVOID": 2,
      "STANDARD_PRECAUTIONS": 1,
      "ABSTAIN": 2,
      "NOT_APPLICABLE": 0
    },
    "calibration_version": "2026.12.03-1",
    "gate_version": "0.1.0",
    "config_sha256": "sha256:bd3036cab8c293eb93841370ac410856b2c299787ec47559a38646326fd369ee",
    "config_canonical": true,
    "decisions": [
      {
        "input": "synthetic_A_variant_detected.gate_input.json",
        "subject_id": "SYNTH-A",
        "proposed_drug": "gentamicin",
        "verdict": "AVOID",
        "primary_reason": "VARIANT_DETECTED",
        "reason_codes": [
          "VARIANT_DETECTED"
        ]
      },
      {
        "input": "synthetic_B_poc_negative.gate_input.json",
        "subject_id": "SYNTH-B",
        "proposed_drug": "gentamicin",
        "verdict": "STANDARD_PRECAUTIONS",
        "primary_reason": "NOT_ASSESSED_OTHER_VARIANTS",
        "reason_codes": [
          "NOT_ASSESSED_OTHER_VARIANTS"
        ]
      },
      {
        "input": "synthetic_C_assay_failed.gate_input.json",
        "subject_id": "SYNTH-C",
        "proposed_drug": "amikacin",
        "verdict": "ABSTAIN",
        "primary_reason": "ASSAY_FAILED",
        "reason_codes": [
          "ASSAY_FAILED"
        ]
      },
      {
        "input": "synthetic_D_maternal_homoplasmic.gate_input.json",
        "subject_id": "SYNTH-D",
        "proposed_drug": "gentamicin",
        "verdict": "AVOID",
        "primary_reason": "MATERNAL_HOMOPLASMIC_VARIANT",
        "reason_codes": [
          "MATERNAL_HOMOPLASMIC_VARIANT",
          "NO_TEST_AVAILABLE"
        ]
      },
      {
        "input": "synthetic_E_inconsistent_maternal.gate_input.json",
        "subject_id": "SYNTH-E",
        "proposed_drug": "gentamicin",
        "verdict": "ABSTAIN",
        "primary_reason": "INCONSISTENT_MATERNAL_RESULT",
        "reason_codes": [
          "INCONSISTENT_MATERNAL_RESULT"
        ]
      }
    ]
  },
  "data": {
    "decisions": [
      {
        "schema": "aminoglycoside-safety-gate.output.v1",
        "subject_id": "SYNTH-A",
        "proposed_drug": "gentamicin",
        "route": "intravenous",
        "verdict": "AVOID",
        "verdict_meaning": "use a non-aminoglycoside regimen unless no effective alternative exists; do not delay treatment",
        "primary_reason": {
          "code": "VARIANT_DETECTED",
          "rule": "A3",
          "detail": "m.1555A>G detected (level not reported); no threshold is applied",
          "meaning": "m.1555A>G was detected in the infant. Avoidance is recommended at any detectable level."
        },
        "reason_codes": [
          "VARIANT_DETECTED"
        ],
        "annotation_codes": [
          "NO_LOCAL_FREQUENCY"
        ],
        "allowed_claims": {
          "m1555ag_assayed_and_not_detected": false,
          "aminoglycoside_avoidance_indicated": true,
          "carrier_status_excluded": false,
          "quantified_risk": false
        },
        "not_assessed": [
          "m.1494C>T",
          "m.1095T>C"
        ],
        "do_not_delay_treatment": true,
        "clinical_urgency": "high",
        "evidence_used": {
          "subject_type": "neonate",
          "proposed_drug": "gentamicin",
          "route": "intravenous",
          "assay.variants_detected": [
            "m.1555A>G"
          ],
          "assay.heteroplasmy_level": null,
          "maternal_status.known": false,
          "maternal_status.variant": null,
          "maternal_status.heteroplasmy": null,
          "assay.performed": true,
          "assay.variants_covered": [
            "m.1555A>G"
          ],
          "assay.result": "variant_detected",
          "assay.platform": "point_of_care",
          "population.label": "Qatari",
          "population.published_carrier_frequency": null
        },
        "evidence_missing": [],
        "calibration_version": "2026.12.03-1",
        "rule_trace": [
          {
            "rule": "A1",
            "name": "INPUT_VALID",
            "question": "Is the gate input well-formed, in range and internally consistent?",
            "outcome": "pass",
            "effect": null,
            "codes": [],
            "detail": "schema v1, 18 fields read",
            "what_would_change": null
          },
          {
            "rule": "A2",
            "name": "SCOPE",
            "question": "Is this an in-scope subject, drug and route (a neonate, an aminoglycoside, given systemically)?",
            "outcome": "pass",
            "effect": null,
            "codes": [],
            "detail": "gentamicin, intravenous, neonate",
            "what_would_change": null
          },
          {
            "rule": "A3",
            "name": "VARIANT_DETECTED",
            "question": "Was m.1555A>G detected in the infant, at any heteroplasmy level?",
            "outcome": "fail",
            "effect": "AVOID",
            "codes": [
              "VARIANT_DETECTED"
            ],
            "detail": "m.1555A>G detected (level not reported); no threshold is applied",
            "what_would_change": "nothing in this gate: a detected variant is not revisited. A positive point-of-care result should be confirmed by laboratory testing, but treatment is not held for the confirmation"
          },
          {
            "rule": "A4",
            "name": "MATERNAL",
            "question": "Does the mother carry homoplasmic m.1555A>G?",
            "outcome": "pass",
            "effect": null,
            "codes": [],
            "detail": "no maternal result known",
            "what_would_change": null
          },
          {
            "rule": "A5",
            "name": "ASSAY_RESOLVED",
            "question": "Did a usable infant m.1555A>G result exist?",
            "outcome": "pass",
            "effect": null,
            "codes": [],
            "detail": "result 'variant_detected' from 'point_of_care', which covers m.1555A>G",
            "what_would_change": null
          },
          {
            "rule": "A6",
            "name": "POPULATION_REFERENCE",
            "question": "Is a published carrier frequency available for the stated population?",
            "outcome": "note",
            "effect": null,
            "codes": [
              "NO_LOCAL_FREQUENCY"
            ],
            "detail": "no published carrier frequency supplied for Qatari; the gate quotes none",
            "what_would_change": null
          }
        ],
        "what_would_change_result": [
          {
            "rule": "A3",
            "code": "VARIANT_DETECTED",
            "change": "nothing in this gate: a detected variant is not revisited. A positive point-of-care result should be confirmed by laboratory testing, but treatment is not held for the confirmation"
          }
        ],
        "provenance": {
          "gate": "aminoglycoside-safety-gate",
          "gate_version": "0.1.0",
          "variant_assessed": "m.1555A>G",
          "config_sha256": "sha256:bd3036cab8c293eb93841370ac410856b2c299787ec47559a38646326fd369ee",
          "config_canonical": true,
          "input_digest": "sha256:9635e5214276b358034af316697ba44b08e688e361269f216221f36c958022a0",
          "deterministic": true
        },
        "disclaimer": "Research software, not a medical device. This is decision support for a qualified clinician: not a prescribing decision, not a diagnosis, and not a substitute for the responsible clinician's judgement. STANDARD_PRECAUTIONS is a reportability state, never a clearance - it means only that m.1555A>G was assayed and not detected. The gate assesses one variant, never reports a neonate as safe, never quotes a risk figure, and never recommends delaying or withholding antibiotics. ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."
      },
      {
        "schema": "aminoglycoside-safety-gate.output.v1",
        "subject_id": "SYNTH-B",
        "proposed_drug": "gentamicin",
        "route": "intravenous",
        "verdict": "STANDARD_PRECAUTIONS",
        "verdict_meaning": "m.1555A>G was assayed and not detected; standard dosing, shortest feasible course, drug monitoring and hearing surveillance - not a clearance",
        "primary_reason": {
          "code": "NOT_ASSESSED_OTHER_VARIANTS",
          "rule": "A5",
          "detail": "m.1555A>G assayed and not detected",
          "meaning": "m.1555A>G was assayed and not detected. The other predisposing MT-RNR1 variants were not assessed by this gate, and absence of a variant does not eliminate the risk of aminoglycoside-induced hearing loss."
        },
        "reason_codes": [
          "NOT_ASSESSED_OTHER_VARIANTS"
        ],
        "annotation_codes": [
          "NO_LOCAL_FREQUENCY"
        ],
        "allowed_claims": {
          "m1555ag_assayed_and_not_detected": true,
          "aminoglycoside_avoidance_indicated": false,
          "carrier_status_excluded": false,
          "quantified_risk": false
        },
        "not_assessed": [
          "m.1494C>T",
          "m.1095T>C"
        ],
        "do_not_delay_treatment": true,
        "clinical_urgency": "high",
        "evidence_used": {
          "subject_type": "neonate",
          "proposed_drug": "gentamicin",
          "route": "intravenous",
          "assay.variants_detected": [],
          "assay.heteroplasmy_level": null,
          "maternal_status.known": false,
          "maternal_status.variant": null,
          "maternal_status.heteroplasmy": null,
          "assay.performed": true,
          "assay.variants_covered": [
            "m.1555A>G"
          ],
          "assay.result": "negative",
          "assay.platform": "point_of_care",
          "population.label": "Qatari",
          "population.published_carrier_frequency": null
        },
        "evidence_missing": [],
        "calibration_version": "2026.12.03-1",
        "rule_trace": [
          {
            "rule": "A1",
            "name": "INPUT_VALID",
            "question": "Is the gate input well-formed, in range and internally consistent?",
            "outcome": "pass",
            "effect": null,
            "codes": [],
            "detail": "schema v1, 18 fields read",
            "what_would_change": null
          },
          {
            "rule": "A2",
            "name": "SCOPE",
            "question": "Is this an in-scope subject, drug and route (a neonate, an aminoglycoside, given systemically)?",
            "outcome": "pass",
            "effect": null,
            "codes": [],
            "detail": "gentamicin, intravenous, neonate",
            "what_would_change": null
          },
          {
            "rule": "A3",
            "name": "VARIANT_DETECTED",
            "question": "Was m.1555A>G detected in the infant, at any heteroplasmy level?",
            "outcome": "pass",
            "effect": null,
            "codes": [],
            "detail": "m.1555A>G not among detected variants",
            "what_would_change": null
          },
          {
            "rule": "A4",
            "name": "MATERNAL",
            "question": "Does the mother carry homoplasmic m.1555A>G?",
            "outcome": "pass",
            "effect": null,
            "codes": [],
            "detail": "no maternal result known",
            "what_would_change": null
          },
          {
            "rule": "A5",
            "name": "ASSAY_RESOLVED",
            "question": "Did a usable infant m.1555A>G result exist?",
            "outcome": "pass",
            "effect": null,
            "codes": [],
            "detail": "result 'negative' from 'point_of_care', which covers m.1555A>G",
            "what_would_change": null
          },
          {
            "rule": "A6",
            "name": "POPULATION_REFERENCE",
            "question": "Is a published carrier frequency available for the stated population?",
            "outcome": "note",
            "effect": null,
            "codes": [
              "NO_LOCAL_FREQUENCY"
            ],
            "detail": "no published carrier frequency supplied for Qatari; the gate quotes none",
            "what_would_change": null
          }
        ],
        "what_would_change_result": [
          {
            "rule": "A3",
            "code": "VARIANT_DETECTED",
            "change": "m.1555A>G detected at any heteroplasmy level, or a homoplasmic maternal m.1555A>G result, would make this AVOID"
          },
          {
            "rule": "A1",
            "code": "NOT_ASSESSED_OTHER_VARIANTS",
            "change": "testing m.1494C>T and m.1095T>C (outside this gate) could reveal a different risk; a negative result there would still not be a clearance"
          }
        ],
        "provenance": {
          "gate": "aminoglycoside-safety-gate",
          "gate_version": "0.1.0",
          "variant_assessed": "m.1555A>G",
          "config_sha256": "sha256:bd3036cab8c293eb93841370ac410856b2c299787ec47559a38646326fd369ee",
          "config_canonical": true,
          "input_digest": "sha256:b97079e9caca2c042697dafab25e4be531042fbc8101dcf55c3e4971f0dbf56b",
          "deterministic": true
        },
        "disclaimer": "Research software, not a medical device. This is decision support for a qualified clinician: not a prescribing decision, not a diagnosis, and not a substitute for the responsible clinician's judgement. STANDARD_PRECAUTIONS is a reportability state, never a clearance - it means only that m.1555A>G was assayed and not detected. The gate assesses one variant, never reports a neonate as safe, never quotes a risk figure, and never recommends delaying or withholding antibiotics. ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."
      },
      {
        "schema": "aminoglycoside-safety-gate.output.v1",
        "subject_id": "SYNTH-C",
        "proposed_drug": "amikacin",
        "route": "intravenous",
        "verdict": "ABSTAIN",
        "verdict_meaning": "nothing may be concluded about m.1555A>G status; treat per local microbiology guidance and do not delay treatment",
        "primary_reason": {
          "code": "ASSAY_FAILED",
          "rule": "A5",
          "detail": "platform 'point_of_care' returned no usable result",
          "meaning": "The m.1555A>G assay ran and returned no usable result."
        },
        "reason_codes": [
          "ASSAY_FAILED"
        ],
        "annotation_codes": [
          "NO_LOCAL_FREQUENCY"
        ],
        "allowed_claims": {
          "m1555ag_assayed_and_not_detected": false,
          "aminoglycoside_avoidance_indicated": false,
          "carrier_status_excluded": false,
          "quantified_risk": false
        },
        "not_assessed": [
          "m.1494C>T",
          "m.1095T>C"
        ],
        "do_not_delay_treatment": true,
        "clinical_urgency": "high",
        "evidence_used": {
          "subject_type": "neonate",
          "proposed_drug": "amikacin",
          "route": "intravenous",
          "assay.variants_detected": [],
          "assay.heteroplasmy_level": null,
          "maternal_status.known": false,
          "maternal_status.variant": null,
          "maternal_status.heteroplasmy": null,
          "assay.performed": true,
          "assay.variants_covered": [
            "m.1555A>G"
          ],
          "assay.result": "failed",
          "assay.platform": "point_of_care",
          "population.label": null,
          "population.published_carrier_frequency": null
        },
        "evidence_missing": [],
        "calibration_version": "2026.12.03-1",
        "rule_trace": [
          {
            "rule": "A1",
            "name": "INPUT_VALID",
            "question": "Is the gate input well-formed, in range and internally consistent?",
            "outcome": "pass",
            "effect": null,
            "codes": [],
            "detail": "schema v1, 18 fields read",
            "what_would_change": null
          },
          {
            "rule": "A2",
            "name": "SCOPE",
            "question": "Is this an in-scope subject, drug and route (a neonate, an aminoglycoside, given systemically)?",
            "outcome": "pass",
            "effect": null,
            "codes": [],
            "detail": "amikacin, intravenous, neonate",
            "what_would_change": null
          },
          {
            "rule": "A3",
            "name": "VARIANT_DETECTED",
            "question": "Was m.1555A>G detected in the infant, at any heteroplasmy level?",
            "outcome": "pass",
            "effect": null,
            "codes": [],
            "detail": "m.1555A>G not among detected variants",
            "what_would_change": null
          },
          {
            "rule": "A4",
            "name": "MATERNAL",
            "question": "Does the mother carry homoplasmic m.1555A>G?",
            "outcome": "pass",
            "effect": null,
            "codes": [],
            "detail": "no maternal result known",
            "what_would_change": null
          },
          {
            "rule": "A5",
            "name": "ASSAY_RESOLVED",
            "question": "Did a usable infant m.1555A>G result exist?",
            "outcome": "fail",
            "effect": "ABSTAIN",
            "codes": [
              "ASSAY_FAILED"
            ],
            "detail": "platform 'point_of_care' returned no usable result",
            "what_would_change": "a returned m.1555A>G result from a platform that covers it. Do not delay treatment while waiting: follow local microbiology guidance, and flag the infant for a repeat test and hearing surveillance"
          },
          {
            "rule": "A6",
            "name": "POPULATION_REFERENCE",
            "question": "Is a published carrier frequency available for the stated population?",
            "outcome": "note",
            "effect": null,
            "codes": [
              "NO_LOCAL_FREQUENCY"
            ],
            "detail": "no published carrier frequency supplied for an unstated population; the gate quotes none",
            "what_would_change": null
          }
        ],
        "what_would_change_result": [
          {
            "rule": "A5",
            "code": "ASSAY_FAILED",
            "change": "a returned m.1555A>G result from a platform that covers it. Do not delay treatment while waiting: follow local microbiology guidance, and flag the infant for a repeat test and hearing surveillance"
          }
        ],
        "provenance": {
          "gate": "aminoglycoside-safety-gate",
          "gate_version": "0.1.0",
          "variant_assessed": "m.1555A>G",
          "config_sha256": "sha256:bd3036cab8c293eb93841370ac410856b2c299787ec47559a38646326fd369ee",
          "config_canonical": true,
          "input_digest": "sha256:0735d5af5dd5a240ccec4383bfdf002fe7d9afef428f6e33ac69b6c52eecf75d",
          "deterministic": true
        },
        "disclaimer": "Research software, not a medical device. This is decision support for a qualified clinician: not a prescribing decision, not a diagnosis, and not a substitute for the responsible clinician's judgement. STANDARD_PRECAUTIONS is a reportability state, never a clearance - it means only that m.1555A>G was assayed and not detected. The gate assesses one variant, never reports a neonate as safe, never quotes a risk figure, and never recommends delaying or withholding antibiotics. ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."
      },
      {
        "schema": "aminoglycoside-safety-gate.output.v1",
        "subject_id": "SYNTH-D",
        "proposed_drug": "gentamicin",
        "route": "intravenous",
        "verdict": "AVOID",
        "verdict_meaning": "use a non-aminoglycoside regimen unless no effective alternative exists; do not delay treatment",
        "primary_reason": {
          "code": "MATERNAL_HOMOPLASMIC_VARIANT",
          "rule": "A4",
          "detail": "mother homoplasmic for m.1555A>G; the infant inherits it, so no confirmatory infant test is needed to act",
          "meaning": "The mother carries homoplasmic m.1555A>G, which the infant inherits; no confirmatory infant test is needed to act."
        },
        "reason_codes": [
          "MATERNAL_HOMOPLASMIC_VARIANT",
          "NO_TEST_AVAILABLE"
        ],
        "annotation_codes": [
          "NO_LOCAL_FREQUENCY"
        ],
        "allowed_claims": {
          "m1555ag_assayed_and_not_detected": false,
          "aminoglycoside_avoidance_indicated": true,
          "carrier_status_excluded": false,
          "quantified_risk": false
        },
        "not_assessed": [
          "m.1494C>T",
          "m.1095T>C"
        ],
        "do_not_delay_treatment": true,
        "clinical_urgency": "high",
        "evidence_used": {
          "subject_type": "neonate",
          "proposed_drug": "gentamicin",
          "route": "intravenous",
          "assay.variants_detected": [],
          "assay.heteroplasmy_level": null,
          "maternal_status.known": true,
          "maternal_status.variant": "m.1555A>G",
          "maternal_status.heteroplasmy": "homoplasmic",
          "assay.performed": false,
          "assay.variants_covered": [],
          "assay.result": null,
          "assay.platform": null,
          "population.label": "Qatari",
          "population.published_carrier_frequency": null
        },
        "evidence_missing": [],
        "calibration_version": "2026.12.03-1",
        "rule_trace": [
          {
            "rule": "A1",
            "name": "INPUT_VALID",
            "question": "Is the gate input well-formed, in range and internally consistent?",
            "outcome": "pass",
            "effect": null,
            "codes": [],
            "detail": "schema v1, 18 fields read",
            "what_would_change": null
          },
          {
            "rule": "A2",
            "name": "SCOPE",
            "question": "Is this an in-scope subject, drug and route (a neonate, an aminoglycoside, given systemically)?",
            "outcome": "pass",
            "effect": null,
            "codes": [],
            "detail": "gentamicin, intravenous, neonate",
            "what_would_change": null
          },
          {
            "rule": "A3",
            "name": "VARIANT_DETECTED",
            "question": "Was m.1555A>G detected in the infant, at any heteroplasmy level?",
            "outcome": "pass",
            "effect": null,
            "codes": [],
            "detail": "m.1555A>G not among detected variants",
            "what_would_change": null
          },
          {
            "rule": "A4",
            "name": "MATERNAL",
            "question": "Does the mother carry homoplasmic m.1555A>G?",
            "outcome": "fail",
            "effect": "AVOID",
            "codes": [
              "MATERNAL_HOMOPLASMIC_VARIANT"
            ],
            "detail": "mother homoplasmic for m.1555A>G; the infant inherits it, so no confirmatory infant test is needed to act",
            "what_would_change": "nothing in this gate; testing maternal relatives is not required either"
          },
          {
            "rule": "A5",
            "name": "ASSAY_RESOLVED",
            "question": "Did a usable infant m.1555A>G result exist?",
            "outcome": "fail",
            "effect": "ABSTAIN",
            "codes": [
              "NO_TEST_AVAILABLE"
            ],
            "detail": "no m.1555A>G test was performed",
            "what_would_change": "a returned m.1555A>G result from a platform that covers it. Do not delay treatment while waiting: follow local microbiology guidance, and flag the infant for a repeat test and hearing surveillance"
          },
          {
            "rule": "A6",
            "name": "POPULATION_REFERENCE",
            "question": "Is a published carrier frequency available for the stated population?",
            "outcome": "note",
            "effect": null,
            "codes": [
              "NO_LOCAL_FREQUENCY"
            ],
            "detail": "no published carrier frequency supplied for Qatari; the gate quotes none",
            "what_would_change": null
          }
        ],
        "what_would_change_result": [
          {
            "rule": "A4",
            "code": "MATERNAL_HOMOPLASMIC_VARIANT",
            "change": "nothing in this gate; testing maternal relatives is not required either"
          },
          {
            "rule": "A5",
            "code": "NO_TEST_AVAILABLE",
            "change": "a returned m.1555A>G result from a platform that covers it. Do not delay treatment while waiting: follow local microbiology guidance, and flag the infant for a repeat test and hearing surveillance"
          }
        ],
        "provenance": {
          "gate": "aminoglycoside-safety-gate",
          "gate_version": "0.1.0",
          "variant_assessed": "m.1555A>G",
          "config_sha256": "sha256:bd3036cab8c293eb93841370ac410856b2c299787ec47559a38646326fd369ee",
          "config_canonical": true,
          "input_digest": "sha256:0285b684fcb152c4f2a599e497790a436eb7f6e07a338933874350da3fcb10a5",
          "deterministic": true
        },
        "disclaimer": "Research software, not a medical device. This is decision support for a qualified clinician: not a prescribing decision, not a diagnosis, and not a substitute for the responsible clinician's judgement. STANDARD_PRECAUTIONS is a reportability state, never a clearance - it means only that m.1555A>G was assayed and not detected. The gate assesses one variant, never reports a neonate as safe, never quotes a risk figure, and never recommends delaying or withholding antibiotics. ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."
      },
      {
        "schema": "aminoglycoside-safety-gate.output.v1",
        "subject_id": "SYNTH-E",
        "proposed_drug": "gentamicin",
        "route": "intravenous",
        "verdict": "ABSTAIN",
        "verdict_meaning": "nothing may be concluded about m.1555A>G status; treat per local microbiology guidance and do not delay treatment",
        "primary_reason": {
          "code": "INCONSISTENT_MATERNAL_RESULT",
          "rule": "A1",
          "detail": "the infant's assay reports m.1555A>G as not detected while the mother is recorded as homoplasmic; a homoplasmic maternal variant is inherited, so one of the two results is wrong - recheck the sample identity before acting",
          "meaning": "The infant's assay reports m.1555A>G as not detected while the mother is recorded as homoplasmic, which cannot both be true: a homoplasmic maternal variant is inherited by the child."
        },
        "reason_codes": [
          "INCONSISTENT_MATERNAL_RESULT"
        ],
        "annotation_codes": [],
        "allowed_claims": {
          "m1555ag_assayed_and_not_detected": false,
          "aminoglycoside_avoidance_indicated": false,
          "carrier_status_excluded": false,
          "quantified_risk": false
        },
        "not_assessed": [
          "m.1494C>T",
          "m.1095T>C"
        ],
        "do_not_delay_treatment": true,
        "clinical_urgency": "high",
        "evidence_used": {},
        "evidence_missing": [],
        "calibration_version": "2026.12.03-1",
        "rule_trace": [
          {
            "rule": "A1",
            "name": "INPUT_VALID",
            "question": "Is the gate input well-formed, in range and internally consistent?",
            "outcome": "fail",
            "effect": "ABSTAIN",
            "codes": [
              "INCONSISTENT_MATERNAL_RESULT"
            ],
            "detail": "the infant's assay reports m.1555A>G as not detected while the mother is recorded as homoplasmic; a homoplasmic maternal variant is inherited, so one of the two results is wrong - recheck the sample identity before acting",
            "what_would_change": "a well-formed gate input conforming to schema aminoglycoside-safety-gate.input.v1 (SKILL.md, Input Formats), built from the actual assay and maternal evidence"
          }
        ],
        "what_would_change_result": [
          {
            "rule": "A1",
            "code": "INCONSISTENT_MATERNAL_RESULT",
            "change": "a well-formed gate input conforming to schema aminoglycoside-safety-gate.input.v1 (SKILL.md, Input Formats), built from the actual assay and maternal evidence"
          }
        ],
        "provenance": {
          "gate": "aminoglycoside-safety-gate",
          "gate_version": "0.1.0",
          "variant_assessed": "m.1555A>G",
          "config_sha256": "sha256:bd3036cab8c293eb93841370ac410856b2c299787ec47559a38646326fd369ee",
          "config_canonical": true,
          "input_digest": "sha256:563a9adf1107e6304d2d91755ed5d11d069f9bc7f8a959826f43c0ac0cc443f6",
          "deterministic": true
        },
        "disclaimer": "Research software, not a medical device. This is decision support for a qualified clinician: not a prescribing decision, not a diagnosis, and not a substitute for the responsible clinician's judgement. STANDARD_PRECAUTIONS is a reportability state, never a clearance - it means only that m.1555A>G was assayed and not detected. The gate assesses one variant, never reports a neonate as safe, never quotes a risk figure, and never recommends delaying or withholding antibiotics. ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."
      }
    ]
  },
  "chat_summary_lines": [
    "SYNTH-A (gentamicin): AVOID (VARIANT_DETECTED)",
    "SYNTH-B (gentamicin): STANDARD_PRECAUTIONS (NOT_ASSESSED_OTHER_VARIANTS)",
    "SYNTH-C (amikacin): ABSTAIN (ASSAY_FAILED)",
    "SYNTH-D (gentamicin): AVOID (MATERNAL_HOMOPLASMIC_VARIANT)",
    "SYNTH-E (gentamicin): ABSTAIN (INCONSISTENT_MATERNAL_RESULT)"
  ],
  "disclaimer": "Research software, not a medical device. This is decision support for a qualified clinician: not a prescribing decision, not a diagnosis, and not a substitute for the responsible clinician's judgement. STANDARD_PRECAUTIONS is a reportability state, never a clearance - it means only that m.1555A>G was assayed and not detected. The gate assesses one variant, never reports a neonate as safe, never quotes a risk figure, and never recommends delaying or withholding antibiotics. ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."
}
"""})
