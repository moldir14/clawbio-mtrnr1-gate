#!/usr/bin/env python3
"""aminoglycoside-safety-gate: may this neonate receive this aminoglycoside, on this evidence?

Input: ONE neonate's MT-RNR1 **m.1555A>G** evidence and ONE proposed drug (schema
``aminoglycoside-safety-gate.input.v1``, documented in SKILL.md). Output: AVOID /
STANDARD_PRECAUTIONS / ABSTAIN / NOT_APPLICABLE with reason codes, a full rule trace, the evidence
used and missing, and what would change the result.

The gate is deliberately narrow. It covers one variant. It does not call variants, read raw assay
output, retrieve guidelines, choose or dose an alternative antibiotic, or estimate absolute risk.
It is a pure, deterministic function of (input, calibration config): no network, no LLM, no clock.

Two things it will never do, enforced by tests:
  * say a neonate is safe or cleared  (``allowed_claims.carrier_status_excluded`` is always false)
  * recommend delaying antibiotics    (``do_not_delay_treatment`` is true in every decision)

    python aminoglycoside_safety_gate.py --input gate_input.json --output out_dir
    python aminoglycoside_safety_gate.py --demo --output /tmp/ag_gate_demo
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from collections.abc import Callable
from pathlib import Path
from typing import Any

import yaml

SKILL_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SKILL_DIR.parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from clawbio.common.report import DISCLAIMER as CLAWBIO_DISCLAIMER  # noqa: E402
from clawbio.common.reproducibility import (  # noqa: E402
    ReproCommand,
    ReproPath,
    write_checksums,
    write_environment_yml,
    write_portable_commands_sh,
)

SKILL_NAME = "aminoglycoside-safety-gate"
GATE_VERSION = "0.1.0"
INPUT_SCHEMA = "aminoglycoside-safety-gate.input.v1"
OUTPUT_SCHEMA = "aminoglycoside-safety-gate.output.v1"
DEFAULT_CONFIG = SKILL_DIR / "config" / "calibration.yaml"
DEMO_DIR = SKILL_DIR / "examples"

AVOID = "AVOID"
STANDARD_PRECAUTIONS = "STANDARD_PRECAUTIONS"
ABSTAIN = "ABSTAIN"
NOT_APPLICABLE = "NOT_APPLICABLE"
VERDICTS = (AVOID, STANDARD_PRECAUTIONS, ABSTAIN, NOT_APPLICABLE)

ASSAY_RESULTS = ("negative", "variant_detected", "failed", "not_returned")
HETEROPLASMY_STATES = ("homoplasmic", "heteroplasmic")
URGENCY = ("high", "standard")

REASON_CODES = {
    "INVALID_GATE_INPUT": "The gate input is missing required fields, has wrong types or enum values, or is "
                          "internally inconsistent.",
    "INCONSISTENT_MATERNAL_RESULT": "The infant's assay reports m.1555A>G as not detected while the mother is "
                                    "recorded as homoplasmic, which cannot both be true: a homoplasmic maternal "
                                    "variant is inherited by the child.",
    "SUBJECT_OUT_OF_SCOPE": "The subject is not a neonate; this gate's citations and framing are neonatal.",
    "DRUG_NOT_AMINOGLYCOSIDE": "The proposed drug is a known non-aminoglycoside, so MT-RNR1 status does not bear "
                               "on it.",
    "DRUG_UNRECOGNISED": "The proposed drug is on neither the aminoglycoside nor the non-aminoglycoside list, so "
                         "the gate cannot establish whether it is in scope.",
    "ROUTE_OUT_OF_SCOPE": "The route is topical or enteral, where systemic bioavailability is under 1%.",
    "VARIANT_DETECTED": "m.1555A>G was detected in the infant. Avoidance is recommended at any detectable level.",
    "MATERNAL_HOMOPLASMIC_VARIANT": "The mother carries homoplasmic m.1555A>G, which the infant inherits; no "
                                    "confirmatory infant test is needed to act.",
    "MATERNAL_HETEROPLASMIC_TEST_INFANT": "The mother carries heteroplasmic m.1555A>G, so the infant may or may "
                                          "not carry it, and the infant's own result is unresolved.",
    "ASSAY_FAILED": "The m.1555A>G assay ran and returned no usable result.",
    "RESULT_NOT_RETURNED": "The m.1555A>G assay result has not come back.",
    "NO_TEST_AVAILABLE": "No m.1555A>G test was performed.",
    "ASSAY_DOES_NOT_COVER_M1555": "The assay platform does not detect m.1555A>G, so its result says nothing "
                                  "about this variant.",
    "NOT_ASSESSED_OTHER_VARIANTS": "m.1555A>G was assayed and not detected. The other predisposing MT-RNR1 "
                                   "variants were not assessed by this gate, and absence of a variant does not "
                                   "eliminate the risk of aminoglycoside-induced hearing loss.",
    "NO_LOCAL_FREQUENCY": "No published carrier frequency was supplied for the stated population, so the gate "
                          "quotes no frequency. Annotation only; it never changes the verdict.",
}

VERDICT_MEANING = {
    AVOID: "use a non-aminoglycoside regimen unless no effective alternative exists; do not delay treatment",
    STANDARD_PRECAUTIONS: "m.1555A>G was assayed and not detected; standard dosing, shortest feasible course, "
                          "drug monitoring and hearing surveillance - not a clearance",
    ABSTAIN: "nothing may be concluded about m.1555A>G status; treat per local microbiology guidance and do not "
             "delay treatment",
    NOT_APPLICABLE: "this gate does not apply to this subject, drug or route",
}

DISCLAIMER = (
    "Research software, not a medical device. This is decision support for a qualified clinician: not a "
    "prescribing decision, not a diagnosis, and not a substitute for the responsible clinician's judgement. "
    "STANDARD_PRECAUTIONS is a reportability state, never a clearance - it means only that m.1555A>G was "
    "assayed and not detected. The gate assesses one variant, never reports a neonate as safe, never quotes a "
    "risk figure, and never recommends delaying or withholding antibiotics. " + CLAWBIO_DISCLAIMER
)


# ---------------------------------------------------------------------------
# Config
# ---------------------------------------------------------------------------


def _sha256_bytes(data: bytes) -> str:
    return "sha256:" + hashlib.sha256(data).hexdigest()


def canonical_digest(obj: Any) -> str:
    return _sha256_bytes(json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True,
                                    default=str).encode())


def _name_list(cfg_scope: dict, key: str, problems: list[str]) -> list[str]:
    """A non-empty list of lowercase, non-blank names, or a recorded problem."""
    v = cfg_scope.get(key)
    if not isinstance(v, list) or not v or not all(isinstance(x, str) and x.strip() == x.lower().strip() != ""
                                                   for x in v):
        problems.append(f"scope.{key} must be a non-empty list of lowercase names, got {v!r}")
        return []
    return [x.strip().lower() for x in v]


def load_config(path: Path = DEFAULT_CONFIG) -> dict:
    """Load and validate the calibration. The gate refuses to run on a config that would let it
    threshold on heteroplasmy, quote a frequency as a verdict input, or weaken a verdict on urgency."""
    raw = Path(path).read_bytes()
    cfg = yaml.safe_load(raw)
    if not isinstance(cfg, dict) or not isinstance(cfg.get("calibration_version"), str):
        raise ValueError("config: calibration_version missing")
    problems: list[str] = []
    scope = cfg.get("scope")
    if not isinstance(scope, dict):
        raise ValueError("config: scope section missing")

    # The target variant is fixed. Every citation in this skill is specific to m.1555A>G, so a config
    # that renamed it would silently relabel evidence that does not apply.
    if scope.get("variant") != "m.1555A>G":
        problems.append(f"scope.variant must be 'm.1555A>G' (this gate's evidence is specific to it), "
                        f"got {scope.get('variant')!r}")
    not_assessed = scope.get("not_assessed")
    if not isinstance(not_assessed, list) or not all(isinstance(x, str) and x for x in not_assessed):
        problems.append("scope.not_assessed must be a list of variant names")
    for key in ("aminoglycosides", "non_aminoglycosides", "systemic_routes", "out_of_scope_routes",
                "subject_types"):
        _name_list(scope, key, problems)
    aliases = scope.get("drug_aliases") or {}
    if not isinstance(aliases, dict) or not all(isinstance(k, str) and isinstance(v, str) for k, v in
                                                aliases.items()):
        problems.append("scope.drug_aliases must be a mapping of name to name")
    known = set(_name_list(scope, "aminoglycosides", []) + _name_list(scope, "non_aminoglycosides", []))
    overlap = sorted(set(_name_list(scope, "aminoglycosides", [])) & set(_name_list(scope,
                                                                                   "non_aminoglycosides", [])))
    if overlap:
        problems.append(f"scope: {', '.join(overlap)} appear on both drug lists")
    stray = sorted(v for v in (aliases.values() if isinstance(aliases, dict) else []) if v.lower() not in known)
    if stray:
        problems.append(f"scope.drug_aliases point at unlisted drugs: {', '.join(stray)}")
    route_overlap = sorted(set(_name_list(scope, "systemic_routes", [])) &
                           set(_name_list(scope, "out_of_scope_routes", [])))
    if route_overlap:
        problems.append(f"scope: {', '.join(route_overlap)} appear on both route lists")

    # The three invariants. Each exists because the guideline forbids the thing the parameter would
    # enable, so none of them is a tunable: they are asserted, not read.
    if (cfg.get("heteroplasmy") or {}).get("threshold", "absent") is not None:
        problems.append("heteroplasmy.threshold must be null: no safe heteroplasmy threshold exists and "
                        "avoidance is recommended at any detectable level")
    if (cfg.get("population_reference") or {}).get("quote_frequency_in_verdict") is not False:
        problems.append("population_reference.quote_frequency_in_verdict must be false: a population frequency "
                        "is an annotation, never an input to the verdict")
    if (cfg.get("urgency") or {}).get("may_weaken_verdict") is not False:
        problems.append("urgency.may_weaken_verdict must be false: clinical urgency never weakens a verdict")

    if problems:
        raise ValueError("config invalid: " + "; ".join(problems))
    cfg["_sha256"] = _sha256_bytes(raw)
    cfg["_canonical"] = cfg["_sha256"] == _sha256_bytes(DEFAULT_CONFIG.read_bytes())
    return cfg


def target_variant(cfg: dict) -> str:
    return cfg["scope"]["variant"]


# ---------------------------------------------------------------------------
# Input validation
# ---------------------------------------------------------------------------


def _finite_number(v: Any) -> bool:
    if isinstance(v, bool) or not isinstance(v, (int, float)):
        return False
    return isinstance(v, int) or math.isfinite(v)


def _number_in(v: Any, lo: float, hi: float) -> bool:
    return _finite_number(v) and lo <= v <= hi


def _nonempty_str(v: Any) -> bool:
    return isinstance(v, str) and v.strip() != ""


def _str_list(v: Any) -> bool:
    return isinstance(v, list) and all(isinstance(x, str) for x in v)


def normalise_drug(name: Any, cfg: dict) -> str | None:
    """Lowercase, collapse whitespace, then apply the alias map. None if not a usable name."""
    if not _nonempty_str(name):
        return None
    key = " ".join(str(name).split()).lower()
    return (cfg["scope"].get("drug_aliases") or {}).get(key, key)


def validate_input(gi: Any, cfg: dict) -> list[str]:
    """Every problem with this input, as plain sentences. Empty list means usable."""
    p: list[str] = []
    if not isinstance(gi, dict):
        return ["input is not a JSON object"]
    if gi.get("schema") != INPUT_SCHEMA:
        p.append(f"schema is {gi.get('schema')!r}, expected {INPUT_SCHEMA}")
    for block in ("assay", "maternal_status", "population"):
        if not isinstance(gi.get(block), dict):
            p.append(f"{block}: missing or not an object")
    if p:
        return p
    assay, mother, pop = gi["assay"], gi["maternal_status"], gi["population"]
    variant = target_variant(cfg)

    if not _nonempty_str(gi.get("subject_id")):
        p.append("subject_id must be a non-empty string")
    if not _nonempty_str(gi.get("subject_type")):
        p.append("subject_type must be a non-empty string")
    if not _nonempty_str(gi.get("proposed_drug")):
        p.append("proposed_drug must be a non-empty string")
    routes = list(cfg["scope"]["systemic_routes"]) + list(cfg["scope"]["out_of_scope_routes"])
    if gi.get("route") not in routes:
        p.append(f"route must be one of {', '.join(sorted(routes))}, got {gi.get('route')!r}")
    if gi.get("clinical_urgency") not in URGENCY + (None,):
        p.append(f"clinical_urgency must be one of {', '.join(URGENCY)} or null, got {gi.get('clinical_urgency')!r}")

    # --- assay ---------------------------------------------------------------------------------
    performed = assay.get("performed")
    if not isinstance(performed, bool):
        p.append(f"assay.performed must be true or false, got {performed!r}")
    covered = assay.get("variants_covered")
    detected = assay.get("variants_detected")
    if not _str_list(covered):
        p.append("assay.variants_covered must be a list of variant names")
    if not _str_list(detected):
        p.append("assay.variants_detected must be a list of variant names")
    hl = assay.get("heteroplasmy_level")
    if hl is not None and not _number_in(hl, 0.0, 100.0):
        p.append(f"assay.heteroplasmy_level must be null or a percentage in [0, 100], got {hl!r}")
    if performed is True:
        if assay.get("result") not in ASSAY_RESULTS:
            p.append(f"assay.result must be one of {', '.join(ASSAY_RESULTS)} when the assay was performed, "
                     f"got {assay.get('result')!r}")
        if not _nonempty_str(assay.get("platform")):
            p.append("assay.platform must be named when the assay was performed")
        # Coverage must come from the platform, never be inferred from what was reported.
        if _str_list(covered) and not covered:
            p.append("assay.variants_covered must list what the platform detects when the assay was performed")
        if _str_list(covered) and _str_list(detected) and set(detected) - set(covered):
            p.append(f"assay.variants_detected contains variants the platform does not cover: "
                     f"{', '.join(sorted(set(detected) - set(covered)))}")
        if assay.get("result") == "variant_detected" and _str_list(detected) and not detected:
            p.append("assay.result is variant_detected but assay.variants_detected is empty")
        if assay.get("result") in ("negative", "failed", "not_returned") and detected:
            p.append(f"assay.result is {assay.get('result')!r} but assay.variants_detected is not empty")
        if assay.get("result") in ("failed", "not_returned") and hl is not None:
            p.append(f"assay.heteroplasmy_level must be null when the result is {assay.get('result')!r}")
        if assay.get("result") == "negative" and hl is not None:
            p.append("assay.heteroplasmy_level must be null when no variant was detected")
    elif performed is False:
        if assay.get("result") is not None:
            p.append(f"assay.result must be null when the assay was not performed, got {assay.get('result')!r}")
        if detected:
            p.append("assay.variants_detected must be empty when the assay was not performed")
        if hl is not None:
            p.append("assay.heteroplasmy_level must be null when the assay was not performed")

    # --- maternal status ------------------------------------------------------------------------
    m_known, m_variant, m_het = mother.get("known"), mother.get("variant"), mother.get("heteroplasmy")
    if not isinstance(m_known, bool):
        p.append(f"maternal_status.known must be true or false, got {m_known!r}")
    if m_variant is not None and m_variant != variant:
        p.append(f"maternal_status.variant must be {variant!r} or null (this gate assesses one variant), "
                 f"got {m_variant!r}")
    if m_known is False and (m_variant is not None or m_het is not None):
        p.append("maternal_status.variant and .heteroplasmy must be null when no maternal result is known")
    if m_known is True and m_variant == variant and m_het not in HETEROPLASMY_STATES:
        # Unknown heteroplasmy is not an assumption of either state: it is missing evidence, and the
        # two states lead to different verdicts (AVOID vs ABSTAIN).
        p.append(f"maternal_status.heteroplasmy must be one of {', '.join(HETEROPLASMY_STATES)} when the mother "
                 f"carries {variant}, got {m_het!r}")
    if m_variant is None and m_het is not None:
        p.append("maternal_status.heteroplasmy must be null when no maternal variant is recorded")

    # --- population ----------------------------------------------------------------------------
    if pop.get("label") is not None and not _nonempty_str(pop.get("label")):
        p.append("population.label must be a non-empty string or null")
    freq = pop.get("published_carrier_frequency")
    if freq is not None:
        if not isinstance(freq, dict):
            p.append("population.published_carrier_frequency must be null or an object with value and citation "
                     "(a bare number is refused: the gate does not carry an uncited frequency)")
        else:
            if not _number_in(freq.get("value"), 0.0, 1.0):
                p.append(f"population.published_carrier_frequency.value must be a proportion in [0, 1], "
                         f"got {freq.get('value')!r}")
            if not _nonempty_str(freq.get("citation")):
                p.append("population.published_carrier_frequency.citation must be a non-empty string")
    return p


def consistency_problems(gi: dict, cfg: dict) -> list[str]:
    """Cross-block contradictions that each individually valid block cannot catch."""
    variant = target_variant(cfg)
    assay, mother = gi["assay"], gi["maternal_status"]
    out: list[str] = []
    infant_negative = (assay.get("performed") is True and assay.get("result") == "negative"
                       and variant in (assay.get("variants_covered") or []))
    if infant_negative and mother.get("heteroplasmy") == "homoplasmic":
        out.append(f"the infant's assay reports {variant} as not detected while the mother is recorded as "
                   f"homoplasmic; a homoplasmic maternal variant is inherited, so one of the two results is "
                   f"wrong - recheck the sample identity before acting")
    return out


# ---------------------------------------------------------------------------
# Rules
# ---------------------------------------------------------------------------

A1_QUESTION = "Is the gate input well-formed, in range and internally consistent?"
A1_CHANGE = (f"a well-formed gate input conforming to schema {INPUT_SCHEMA} (SKILL.md, Input Formats), built "
             "from the actual assay and maternal evidence")
A2_QUESTION = "Is this an in-scope subject, drug and route (a neonate, an aminoglycoside, given systemically)?"
A3_QUESTION = "Was m.1555A>G detected in the infant, at any heteroplasmy level?"
A4_QUESTION = "Does the mother carry homoplasmic m.1555A>G?"
A5_QUESTION = "Did a usable infant m.1555A>G result exist?"
A6_QUESTION = "Is a published carrier frequency available for the stated population?"

# The verdict is the effect of the FIRST rule in this order that fails. Order is the whole design:
# a detected variant outranks an unresolved assay, and scope outranks everything.
RULE_ORDER = ("A1", "A2", "A3", "A4", "A5", "A6")


class Trace:
    """The rule trace, the evidence read, and the evidence that was needed and missing."""

    def __init__(self) -> None:
        self.rules: list[dict] = []
        self.used: dict[str, Any] = {}
        self.missing: list[str] = []

    def use(self, path: str, value: Any, needed: bool = True, *,
            usable: Callable[[Any], bool] | None = None) -> Any:
        self.used[path] = value
        unusable = value is None or (usable is not None and not usable(value))
        if unusable and needed and path not in self.missing:
            self.missing.append(path)
        return value

    def add(self, rule: str, name: str, question: str, outcome: str, effect: str | None = None,
            codes: list[str] | None = None, detail: str = "", change: str | None = None) -> None:
        self.rules.append({"rule": rule, "name": name, "question": question, "outcome": outcome,
                           "effect": effect if outcome == "fail" else None, "codes": codes or [],
                           "detail": detail, "what_would_change": change if outcome == "fail" else None})


def invalid_input(gi: Any, cfg: dict, detail: str, code: str = "INVALID_GATE_INPUT") -> dict:
    """ABSTAIN: the fail-closed decision for anything that is not a usable gate input. Never a guess,
    never a crash, and never a delay - every ABSTAIN still carries do_not_delay_treatment."""
    t = Trace()
    t.add("A1", "INPUT_VALID", A1_QUESTION, "fail", ABSTAIN, [code], detail, A1_CHANGE)
    return _finish(gi if isinstance(gi, dict) else {}, cfg, t)


def evaluate(gi: Any, cfg: dict) -> dict:
    """The deterministic decision for one gate input. Anything the validator did not anticipate still
    fails closed as INVALID_GATE_INPUT (ABSTAIN) rather than raising."""
    try:
        return _evaluate(gi, cfg)
    except (TypeError, KeyError, AttributeError, ValueError, IndexError, RecursionError) as exc:
        return invalid_input(gi, cfg, f"malformed input ({type(exc).__name__} while evaluating rules)")


def _evaluate(gi: Any, cfg: dict) -> dict:
    problems = validate_input(gi, cfg)
    if problems:
        return invalid_input(gi, cfg, "; ".join(problems))
    inconsistent = consistency_problems(gi, cfg)
    if inconsistent:
        return invalid_input(gi, cfg, "; ".join(inconsistent), "INCONSISTENT_MATERNAL_RESULT")

    t = Trace()
    t.add("A1", "INPUT_VALID", A1_QUESTION, "pass", detail=f"schema v1, {len(_flat_fields(gi))} fields read")
    scope = cfg["scope"]
    variant = target_variant(cfg)
    assay, mother, pop = gi["assay"], gi["maternal_status"], gi["population"]

    # A2 SCOPE ----------------------------------------------------------------------------------
    # Three answers, not two. A drug on neither list is ABSTAIN, so an aminoglycoside the list has
    # never heard of cannot be silently reported as out of scope.
    subject = t.use("subject_type", gi.get("subject_type"))
    drug_raw = t.use("proposed_drug", gi.get("proposed_drug"))
    route = t.use("route", gi.get("route"))
    drug = normalise_drug(drug_raw, cfg)
    codes: list[str] = []
    details: list[str] = []
    if str(subject).strip().lower() not in scope["subject_types"]:
        codes.append("SUBJECT_OUT_OF_SCOPE")
        details.append(f"subject_type {subject!r} is not one of {', '.join(scope['subject_types'])}")
    if drug in scope["non_aminoglycosides"]:
        codes.append("DRUG_NOT_AMINOGLYCOSIDE")
        details.append(f"{drug} is a listed non-aminoglycoside")
    elif drug not in scope["aminoglycosides"]:
        codes.append("DRUG_UNRECOGNISED")
        details.append(f"{drug_raw!r} is on neither drug list")
    if route in scope["out_of_scope_routes"]:
        codes.append("ROUTE_OUT_OF_SCOPE")
        details.append(f"route {route} (systemic bioavailability under 1%)")
    # A definite out-of-scope fact outranks an unrecognised name: NOT_APPLICABLE if any is present.
    definite = [c for c in codes if c != "DRUG_UNRECOGNISED"]
    if codes:
        effect = NOT_APPLICABLE if definite else ABSTAIN
        ordered = definite + [c for c in codes if c == "DRUG_UNRECOGNISED"]
        t.add("A2", "SCOPE", A2_QUESTION, "fail", effect, ordered, "; ".join(details),
              "a neonate prescribed a listed aminoglycoside by a systemic route (intravenous, "
              "intramuscular, intraperitoneal or inhaled); for a drug the gate does not know, add it to "
              "config/calibration.yaml with its source rather than assuming either answer")
        for rule, name, question in (("A3", "VARIANT_DETECTED", A3_QUESTION), ("A4", "MATERNAL", A4_QUESTION),
                                     ("A5", "ASSAY_RESOLVED", A5_QUESTION),
                                     ("A6", "POPULATION_REFERENCE", A6_QUESTION)):
            t.add(rule, name, question, "not_applicable", detail="subject, drug or route out of scope")
        return _finish(gi, cfg, t)
    t.add("A2", "SCOPE", A2_QUESTION, "pass", detail=f"{drug}, {route}, {subject}")

    # A3 VARIANT_DETECTED -----------------------------------------------------------------------
    # No heteroplasmy threshold, by design and by config invariant. A detected variant whose level is
    # unknown is still a detected variant: null is not zero.
    detected = t.use("assay.variants_detected", assay.get("variants_detected"), False)
    level = t.use("assay.heteroplasmy_level", assay.get("heteroplasmy_level"), False)
    if variant in (detected or []):
        shown = "level not reported" if level is None else f"level {level}%"
        t.add("A3", "VARIANT_DETECTED", A3_QUESTION, "fail", AVOID, ["VARIANT_DETECTED"],
              f"{variant} detected ({shown}); no threshold is applied",
              "nothing in this gate: a detected variant is not revisited. A positive point-of-care result "
              "should be confirmed by laboratory testing, but treatment is not held for the confirmation")
    else:
        t.add("A3", "VARIANT_DETECTED", A3_QUESTION, "pass", detail=f"{variant} not among detected variants")

    # A4 MATERNAL -------------------------------------------------------------------------------
    m_known = t.use("maternal_status.known", mother.get("known"), False)
    m_variant = t.use("maternal_status.variant", mother.get("variant"), False)
    m_het = t.use("maternal_status.heteroplasmy", mother.get("heteroplasmy"), False)
    if m_variant == variant and m_het == "homoplasmic":
        t.add("A4", "MATERNAL", A4_QUESTION, "fail", AVOID, ["MATERNAL_HOMOPLASMIC_VARIANT"],
              f"mother homoplasmic for {variant}; the infant inherits it, so no confirmatory infant test is "
              "needed to act", "nothing in this gate; testing maternal relatives is not required either")
    elif m_variant == variant and m_het == "heteroplasmic":
        t.add("A4", "MATERNAL", A4_QUESTION, "note", codes=[],
              detail=f"mother heteroplasmic for {variant}: the infant may or may not carry it, so the "
                     "infant's own result governs (see A5)")
    else:
        t.add("A4", "MATERNAL", A4_QUESTION, "pass",
              detail="no maternal result known" if not m_known else f"maternal {variant} not detected")

    # A5 ASSAY_RESOLVED -------------------------------------------------------------------------
    performed = t.use("assay.performed", assay.get("performed"), False)
    covered = t.use("assay.variants_covered", assay.get("variants_covered"), False)
    result = t.use("assay.result", assay.get("result"), False)
    platform = t.use("assay.platform", assay.get("platform"), False)
    codes, details = [], []
    if performed is not True:
        codes.append("NO_TEST_AVAILABLE")
        details.append("no m.1555A>G test was performed")
    elif variant not in (covered or []):
        # Coverage comes from the platform. Reading it off the reported variants would turn an assay
        # that never looked at m.1555A>G into a negative for it.
        codes.append("ASSAY_DOES_NOT_COVER_M1555")
        details.append(f"platform {platform!r} covers {', '.join(covered) or 'nothing'}, not {variant}")
    elif result == "failed":
        codes.append("ASSAY_FAILED")
        details.append(f"platform {platform!r} returned no usable result")
    elif result == "not_returned":
        codes.append("RESULT_NOT_RETURNED")
        details.append(f"platform {platform!r} result has not come back")
    if codes and m_variant == variant and m_het == "heteroplasmic":
        codes.append("MATERNAL_HETEROPLASMIC_TEST_INFANT")
        details.append("mother heteroplasmic and the infant's result unresolved: test the infant")
    if codes:
        t.add("A5", "ASSAY_RESOLVED", A5_QUESTION, "fail", ABSTAIN, codes, "; ".join(details),
              f"a returned {variant} result from a platform that covers it. Do not delay treatment while "
              "waiting: follow local microbiology guidance, and flag the infant for a repeat test and "
              "hearing surveillance")
    else:
        t.add("A5", "ASSAY_RESOLVED", A5_QUESTION, "pass",
              detail=f"result {result!r} from {platform!r}, which covers {variant}")

    # A6 POPULATION_REFERENCE -------------------------------------------------------------------
    # Annotation only. Enforced twice: the config invariant forbids a frequency from entering the
    # verdict, and this rule is never recorded with outcome "fail".
    label = t.use("population.label", pop.get("label"), False)
    freq = t.use("population.published_carrier_frequency", pop.get("published_carrier_frequency"), False)
    if isinstance(freq, dict):
        t.add("A6", "POPULATION_REFERENCE", A6_QUESTION, "pass",
              detail=f"{freq['value']:.4%} for {label or 'the stated population'} ({freq['citation']}); "
                     "annotation only, not a verdict input")
    else:
        t.add("A6", "POPULATION_REFERENCE", A6_QUESTION, "note", codes=["NO_LOCAL_FREQUENCY"],
              detail=f"no published carrier frequency supplied for {label or 'an unstated population'}; the "
                     "gate quotes none")
    return _finish(gi, cfg, t)


def _flat_fields(gi: dict) -> list[str]:
    """Every leaf field path in the input, for the A1 trace detail."""
    out: list[str] = []
    for key, value in gi.items():
        if isinstance(value, dict):
            out += [f"{key}.{sub}" for sub in value]
        else:
            out.append(key)
    return out


# ---------------------------------------------------------------------------
# Decision assembly
# ---------------------------------------------------------------------------

STANDARD_PRECAUTIONS_CHANGES = [
    {"rule": "A3", "code": "VARIANT_DETECTED",
     "change": "m.1555A>G detected at any heteroplasmy level, or a homoplasmic maternal m.1555A>G result, "
               "would make this AVOID"},
    {"rule": "A1", "code": "NOT_ASSESSED_OTHER_VARIANTS",
     "change": "testing m.1494C>T and m.1095T>C (outside this gate) could reveal a different risk; a negative "
               "result there would still not be a clearance"},
]


def _finish(gi: Any, cfg: dict, t: Trace) -> dict:
    body = gi if isinstance(gi, dict) else {}
    failed = [r for r in t.rules if r["outcome"] == "fail"]
    order = {rule: i for i, rule in enumerate(RULE_ORDER)}
    failed.sort(key=lambda r: order.get(r["rule"], len(RULE_ORDER)))
    deciding = failed[0] if failed else None
    verdict = deciding["effect"] if deciding else STANDARD_PRECAUTIONS

    codes: list[str] = []
    for r in failed:
        for c in r["codes"]:
            if c not in codes:
                codes.append(c)
    if verdict == STANDARD_PRECAUTIONS:
        codes = ["NOT_ASSESSED_OTHER_VARIANTS"] + codes
    annotations = [c for r in t.rules if r["outcome"] == "note" for c in r["codes"]]

    primary_code = codes[0] if codes else None
    primary = None if primary_code is None else {
        "code": primary_code,
        "rule": deciding["rule"] if deciding else "A5",
        "detail": deciding["detail"] if deciding else f"{target_variant(cfg)} assayed and not detected",
        "meaning": REASON_CODES[primary_code],
    }
    changes = [{"rule": r["rule"], "code": r["codes"][0], "change": r["what_would_change"]} for r in failed]
    if verdict == STANDARD_PRECAUTIONS:
        changes = STANDARD_PRECAUTIONS_CHANGES + changes

    return {
        "schema": OUTPUT_SCHEMA,
        "subject_id": body.get("subject_id"),
        "proposed_drug": body.get("proposed_drug"),
        "route": body.get("route"),
        "verdict": verdict,
        "verdict_meaning": VERDICT_MEANING[verdict],
        "primary_reason": primary,
        "reason_codes": codes,
        "annotation_codes": annotations,
        # Four claims, three of them permanently false. carrier_status_excluded and quantified_risk are
        # false in every decision the gate can produce; "safe" is not a claim the gate has.
        "allowed_claims": {
            "m1555ag_assayed_and_not_detected": verdict == STANDARD_PRECAUTIONS,
            "aminoglycoside_avoidance_indicated": verdict == AVOID,
            "carrier_status_excluded": False,
            "quantified_risk": False,
        },
        "not_assessed": list(cfg["scope"]["not_assessed"]),
        # True in every decision, including NOT_APPLICABLE. The gate has no path that recommends delay.
        "do_not_delay_treatment": True,
        "clinical_urgency": body.get("clinical_urgency"),
        "evidence_used": t.used,
        "evidence_missing": t.missing,
        "calibration_version": cfg.get("calibration_version"),
        "rule_trace": t.rules,
        "what_would_change_result": changes,
        "provenance": {"gate": SKILL_NAME, "gate_version": GATE_VERSION, "variant_assessed": target_variant(cfg),
                       "config_sha256": cfg.get("_sha256"), "config_canonical": cfg.get("_canonical"),
                       "input_digest": canonical_digest(body), "deterministic": True},
        "disclaimer": DISCLAIMER,
    }


# ---------------------------------------------------------------------------
# Report
# ---------------------------------------------------------------------------

NON_CANONICAL_NOTE = ("**NON-CANONICAL CALIBRATION**: this result used a configuration other than the shipped "
                      "config/calibration.yaml. Not a canonical gate result.")
SYNTHETIC_NOTE = ("**Mode**: demo, {n} SYNTHETIC gate inputs bundled with the skill (invented values; no real "
                  "neonate, no real assay run, no patient data)")
NOT_A_CLEARANCE = (
    "Reaching STANDARD_PRECAUTIONS establishes only that m.1555A>G was assayed and not detected. It does not "
    "exclude m.1494C>T or m.1095T>C (not assessed by this gate), other genetic determinants, or non-genetic "
    "ototoxicity: prematurity, renal impairment, a severe inflammatory response, prolonged exposure or high "
    "drug levels. Having tolerated an aminoglycoside before does not abolish the risk from later doses."
)


def _cell(value: Any) -> str:
    """Input text must not break a markdown table row: collapse whitespace, escape pipes."""
    return " ".join(str(value).split()).replace("|", "\\|")


def render_report(decision: dict, level: int = 1, label: str | None = None, disclaimer: bool = True) -> str:
    """Markdown for one decision: verdict, allowed claims, not assessed, rule trace, what would change it."""
    h = "#" * level
    title = label or decision["subject_id"] or "unidentified subject"
    drug = decision.get("proposed_drug") or "unstated drug"
    verdict = decision["verdict"]
    lines = [f"{h} {_cell(title)} · {_cell(drug)}", "",
             f"**Verdict: {verdict}**" + (f" ({decision['primary_reason']['code']})"
                                          if decision["primary_reason"] else ""), "",
             decision["verdict_meaning"], ""]
    if decision["primary_reason"]:
        lines += [decision["primary_reason"]["meaning"], "",
                  f"Detail: {_cell(decision['primary_reason']['detail'])}", ""]
    if verdict in (AVOID, ABSTAIN):
        prefix = ("**Clinical urgency recorded as high.** " if decision.get("clinical_urgency") == "high"
                  else "")
        tail = ("Choosing and arranging a non-aminoglycoside regimen must not hold up treatment."
                if verdict == AVOID else
                "Where a result is unavailable and treatment is urgent, aminoglycoside treatment should not "
                "be delayed: follow local microbiology guidance for the antibiotic pathway.")
        lines += [f"> {prefix}**Do not delay antibiotic treatment.** {tail}", ""]
    claims = decision["allowed_claims"]
    lines += [f"{h}# What may be reported", "",
              f"- m.1555A>G assayed and not detected: {'yes' if claims['m1555ag_assayed_and_not_detected'] else 'no'}",
              f"- Aminoglycoside avoidance indicated: {'yes' if claims['aminoglycoside_avoidance_indicated'] else 'no'}",
              "", f"{h}# What may NOT be reported", "",
              "- That the neonate is not a carrier. `carrier_status_excluded: false`",
              "- That the neonate is safe or cleared. The gate has no such verdict.",
              "- Any numeric risk estimate. `quantified_risk: false`", "",
              f"{h}# Not assessed", "",
              f"`not_assessed: [{', '.join(decision['not_assessed'])}]` — outside this gate's scope and never "
              "reported as absent. Absence of a variant does not eliminate the risk of aminoglycoside-induced "
              "hearing loss.", ""]
    if verdict == STANDARD_PRECAUTIONS:
        lines += [NOT_A_CLEARANCE, ""]
    lines += [f"{h}# Rule trace", "", "| Rule | Question | Outcome | Detail |", "|---|---|---|---|"]
    for r in decision["rule_trace"]:
        lines.append(f"| {r['rule']} {r['name']} | {_cell(r['question'])} | {r['outcome']}"
                     f"{' -> ' + r['effect'] if r['effect'] else ''} | {_cell(r['detail'])} |")
    if decision["annotation_codes"]:
        lines += ["", f"Annotations (never change the verdict): {', '.join(decision['annotation_codes'])}."]
    if decision["evidence_missing"]:
        lines += ["", f"Evidence needed and missing: {', '.join(decision['evidence_missing'])}."]
    if decision["what_would_change_result"]:
        lines += ["", f"{h}# What would change the result", ""]
        lines += [f"- {w['code']}: {_cell(w['change'])}" for w in decision["what_would_change_result"]]
    if decision["provenance"].get("config_canonical") is False:
        lines += ["", NON_CANONICAL_NOTE]
    lines += ["", f"Variant assessed {decision['provenance']['variant_assessed']}; calibration "
                  f"{decision['calibration_version']}; gate {decision['provenance']['gate_version']}; "
                  f"input {decision['provenance']['input_digest']}", ""]
    if disclaimer:
        lines += [f"*{decision['disclaimer']}*", ""]
    return "\n".join(lines)


def render_run_report(rows: list[dict], decisions: list[dict], cfg: dict, demo: bool) -> str:
    """The run's report.md: a summary table, then the full rule trace of every decision."""
    canonical = "canonical" if cfg["_canonical"] else "NON-CANONICAL"
    source = SYNTHETIC_NOTE.format(n=len(rows)) if demo else f"**Input**: `{_cell(rows[0]['input'])}`"
    lines = ["# Aminoglycoside Safety Gate Report", "",
             f"One gene, one variant: **MT-RNR1 {target_variant(cfg)}**. "
             f"Not assessed: {', '.join(cfg['scope']['not_assessed'])}.", "", source,
             f"**Calibration**: `{cfg['calibration_version']}` ({canonical}; config {cfg['_sha256']}) · "
             f"**Gate**: {GATE_VERSION}", ""]
    if not cfg["_canonical"]:
        lines += [NON_CANONICAL_NOTE, ""]
    lines += ["| Input | Subject | Drug | Verdict | Primary reason | Reason codes |",
              "|---|---|---|---|---|---|"]
    for row in rows:
        lines.append(f"| {_cell(row['input'])} | {_cell(row['subject_id'] or '-')} | "
                     f"{_cell(row['proposed_drug'] or '-')} | **{row['verdict']}** | "
                     f"{row['primary_reason'] or '-'} | {', '.join(row['reason_codes']) or '-'} |")
    lines += ["", "; ".join(f"**{v}**: {VERDICT_MEANING[v]}" for v in VERDICTS) + ".", "",
              "`do_not_delay_treatment` is true in every decision above. The gate has no path that "
              "recommends delaying or withholding antibiotics.", ""]
    for row, decision in zip(rows, decisions):
        lines += [render_report(decision, level=2, label=decision["subject_id"] or row["input"],
                                disclaimer=False)]
    lines += ["---", "", f"*{DISCLAIMER}*", ""]
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def read_gate_input(path: Path, cfg: dict) -> dict:
    """Evaluate one gate input file. Content that is not UTF-8 JSON fails closed (ABSTAIN), never crashes."""
    try:
        gi = json.loads(Path(path).read_text(encoding="utf-8-sig"))
    except (ValueError, RecursionError) as exc:  # JSONDecodeError and UnicodeDecodeError are ValueErrors
        return invalid_input(None, cfg, f"input file is not valid UTF-8 JSON ({type(exc).__name__})")
    return evaluate(gi, cfg)


def _write_bundle(out: Path, args: argparse.Namespace, cfg: dict) -> None:
    script = Path("skills") / SKILL_NAME / "aminoglycoside_safety_gate.py"
    cli_args: list[str | ReproPath] = ["--demo"] if args.demo else [
        "--input", ReproPath(Path(args.input).resolve(), anchor="auto")]
    cli_args += ["--output", ReproPath(out, anchor="output_dir")]
    if not cfg["_canonical"]:
        cli_args += ["--config", ReproPath(Path(args.config).resolve(), anchor="auto")]
    write_portable_commands_sh(
        out, ReproCommand(script_path=script, args=cli_args,
                          comment="Replay this decision. Deterministic: same input, same verdict, byte for byte."),
        repo_root=PROJECT_ROOT)
    env = write_environment_yml(out, env_name="clawbio-aminoglycoside-safety-gate", pip_deps=["pyyaml>=6.0"])
    # The calibration is covered by config_sha256 in result.json and in the report header, not here:
    # a checksum line for a file outside the bundle would be labelled by bare filename and read as an output.
    write_checksums([out / "report.md", out / "result.json", out / "reproducibility" / "commands.sh", env],
                    out, anchor=out)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    source = ap.add_mutually_exclusive_group(required=True)
    source.add_argument("--input", type=Path, help=f"one gate input JSON file (schema {INPUT_SCHEMA})")
    source.add_argument("--demo", action="store_true", help="evaluate the bundled SYNTHETIC example inputs")
    ap.add_argument("--output", type=Path, required=True, help="output directory")
    ap.add_argument("--config", type=Path, default=DEFAULT_CONFIG,
                    help="EXPERT/DEBUG ONLY: an alternative calibration file. Every result is labelled "
                         "NON-CANONICAL CALIBRATION (config_canonical: false). Not forwarded by "
                         "`clawbio.py run ag-gate`, which always uses the shipped config/calibration.yaml.")
    args = ap.parse_args(argv)

    try:
        cfg = load_config(args.config)
    except (OSError, ValueError, yaml.YAMLError) as exc:
        ap.error(f"cannot use calibration config {args.config}: {exc}")  # exits with status 2
        return 2  # not reached; makes the exit explicit, so cfg is provably bound below
    if not cfg["_canonical"]:
        print(f"WARNING: NON-CANONICAL CALIBRATION: {Path(args.config).name} is not the shipped "
              "config/calibration.yaml; every result is labelled config_canonical: false.", file=sys.stderr)

    if args.demo:
        inputs = sorted(DEMO_DIR.glob("*.gate_input.json"))
    else:
        if not args.input.is_file():
            ap.error(f"input file not found: {args.input}")
        inputs = [args.input]
    out = args.output
    if out.exists() and not out.is_dir():
        ap.error(f"output path exists and is not a directory: {out}")
    out.mkdir(parents=True, exist_ok=True)
    existing = [name for name in ("report.md", "result.json") if (out / name).exists()]
    if existing:
        print(f"WARNING: overwriting existing {', '.join(existing)} in {out}", file=sys.stderr)

    decisions, rows, datasets = [], [], {}
    for path in inputs:
        decision = read_gate_input(path, cfg)
        decisions.append(decision)
        datasets[path.name] = _sha256_bytes(path.read_bytes())
        rows.append({"input": path.name, "subject_id": decision["subject_id"],
                     "proposed_drug": decision["proposed_drug"], "verdict": decision["verdict"],
                     "primary_reason": (decision["primary_reason"] or {}).get("code"),
                     "reason_codes": decision["reason_codes"]})
        print(f"{path.name}: {decision['verdict']} {decision['reason_codes']}")

    summary = {"mode": "demo" if args.demo else "input", "synthetic_demo": bool(args.demo),
               "n_inputs": len(rows), "variant_assessed": target_variant(cfg),
               "not_assessed": list(cfg["scope"]["not_assessed"]),
               "verdict_counts": {v: sum(r["verdict"] == v for r in rows) for v in VERDICTS},
               "calibration_version": cfg["calibration_version"], "gate_version": GATE_VERSION,
               "config_sha256": cfg["_sha256"], "config_canonical": cfg["_canonical"], "decisions": rows}
    # The ClawBio result.json envelope, with no completion timestamp: identical runs are byte-identical.
    result = {"skill": SKILL_NAME, "version": GATE_VERSION,
              "input_checksum": "" if args.demo else datasets[inputs[0].name],
              "datasets": datasets, "summary": summary, "data": {"decisions": decisions},
              "chat_summary_lines": [f"{r['subject_id'] or r['input']} ({r['proposed_drug']}): {r['verdict']}"
                                     + (f" ({r['primary_reason']})" if r["primary_reason"] else "")
                                     for r in rows],
              "disclaimer": DISCLAIMER}
    (out / "report.md").write_text(render_run_report(rows, decisions, cfg, args.demo), encoding="utf-8")
    (out / "result.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    _write_bundle(out, args, cfg)
    return 0


if __name__ == "__main__":
    sys.exit(main())
