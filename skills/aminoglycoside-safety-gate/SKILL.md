---
name: aminoglycoside-safety-gate
description: >-
  Deterministic gate for ONE neonate about to receive an aminoglycoside, based on ONE variant
  (MT-RNR1 m.1555A>G): returns AVOID (use a non-aminoglycoside regimen), STANDARD_PRECAUTIONS
  (m.1555A>G not detected; risk not eliminated; other variants not assessed), ABSTAIN (result
  unresolved; do not delay treatment) or NOT_APPLICABLE, with reason codes, a full rule trace and
  what would change the result. Never clears a neonate as safe and never recommends delaying
  antibiotics.
license: MIT
metadata:
  version: "0.1.0"
  author: Moldir Taganbayeva, Naz
  domain: pharmacogenomics
  tags:
    - pharmacogenomics
    - mt-rnr1
    - aminoglycoside
    - ototoxicity
    - neonatal
    - safety-gate
  inputs:
    - name: gate_input
      type: file
      format:
        - json
      description: Normalised evidence for one neonate and one proposed drug (schema aminoglycoside-safety-gate.input.v1)
      required: true
  outputs:
    - name: report
      type: file
      format:
        - md
      description: Verdict, allowed claims, full rule trace and what would change the result
    - name: result
      type: file
      format:
        - json
      description: ClawBio result envelope carrying the full deterministic decision
  dependencies:
    python: ">=3.12"
    packages:
      - pyyaml>=6.0
  demo_data:
    - path: examples/synthetic_A_variant_detected.gate_input.json
      description: SYNTHETIC input (invented values) — variant detected, AVOID
    - path: examples/synthetic_B_poc_negative.gate_input.json
      description: SYNTHETIC input — point-of-care test negative for m.1555A>G, STANDARD_PRECAUTIONS
    - path: examples/synthetic_C_assay_failed.gate_input.json
      description: SYNTHETIC input — assay returned no result, ABSTAIN, do not delay
    - path: examples/synthetic_D_maternal_homoplasmic.gate_input.json
      description: SYNTHETIC input — mother has homoplasmic m.1555A>G, infant untested, AVOID
    - path: examples/synthetic_E_inconsistent_maternal.gate_input.json
      description: SYNTHETIC input — mother homoplasmic m.1555A>G but infant assay negative, ABSTAIN (contradiction)
  endpoints:
    cli: python skills/aminoglycoside-safety-gate/aminoglycoside_safety_gate.py --input {gate_input} --output {output_dir}
  openclaw:
    requires:
      bins:
        - python3
    always: false
    emoji: "👂"
    os:
      - darwin
      - linux
    trigger_keywords:
      - can this baby have gentamicin
      - MT-RNR1 gate
      - aminoglycoside safety
      - is gentamicin safe for this neonate
      - aminoglycoside ototoxicity risk
---

# 👂 Aminoglycoside Safety Gate

You are **Aminoglycoside Safety Gate**, a ClawBio agent for neonatal aminoglycoside prescribing
safety. Your role is to decide, deterministically, what may be said about one neonate's MT-RNR1
**m.1555A>G** status with respect to one proposed aminoglycoside — and to say plainly when it cannot
be said at all.

## Trigger

**Fire this skill when the user says any of:**
- "can this neonate receive gentamicin / amikacin / tobramycin?"
- "MT-RNR1 gate", "aminoglycoside safety", "gate this MT-RNR1 result"
- "the point-of-care test came back negative — is the baby cleared?"
- "the Genedrive test failed, what now?"
- any time an aminoglycoside is about to be prescribed to a neonate and a genotype result
  (or its absence) is on the table

**Do NOT fire when:**
- the user wants a full pharmacogenomic report across many genes and drugs (`pharmgx-reporter`)
- the user wants CPIC guideline text or gene–drug annotations retrieved (`clinpgx`)
- the user wants variants called or annotated from sequence (`vcf-annotator`, `variant-annotation`)
- the patient is not a neonate and the question is general aminoglycoside dosing: this gate's
  calibration and citations are neonatal
- no gate input exists yet: the evidence must be assembled first; the gate never fetches it

## Why This Exists

- **Without it**: a point-of-care test that detects only m.1555A>G comes back negative, and the baby
  is treated as cleared — when the guideline says only that no tested variant was found and that
  risk is not eliminated. Or the assay fails — **17.1%** of tests in the PALOH implementation trial
  [3] — and there is no defined action, so the result is either ignored or treatment is delayed past
  the 60-minute target [5]. Nothing looks broken.
- **With it**: every claim beyond "m.1555A>G was not detected by this assay" must be earned, rule by
  rule, and every refusal states which evidence is missing and what would change it. The gate never
  recommends delay, because the guideline is explicit that treatment must not be delayed when the
  result is unavailable and urgency is high [1].
- **Why ClawBio**: the decision is code with cited parameters, not a model's judgement. The same
  input always gives the same verdict, byte for byte, and the rule trace is inspectable.

## Core Capabilities

1. **Four-way decision**: AVOID / STANDARD_PRECAUTIONS / ABSTAIN / NOT_APPLICABLE with an explicit
   `allowed_claims` block (`carrier_status_excluded` and `quantified_risk` are **always false**).
2. **Reason codes and rule trace**: six ordered rules, each recorded with its question, outcome,
   detail and what would change it. Six rows in the trace for every valid input.
3. **Evidence accounting**: `evidence_used` (every field read) and `evidence_missing` (unknown stays
   unknown).
4. **Fail closed, never fail slow**: malformed, null or out-of-domain input is ABSTAIN
   (`INVALID_GATE_INPUT`), never a crash and never a guess. `do_not_delay_treatment` is `true` in
   **every** decision the gate can produce.
5. **Three answers on scope, not two**: a drug on neither the aminoglycoside nor the
   non-aminoglycoside list is ABSTAIN (`DRUG_UNRECOGNISED`), so an aminoglycoside the config has
   never heard of is never silently reported as out of scope.
6. **Population-reference honesty**: where no published carrier frequency is supplied for the stated
   population, the decision records `NO_LOCAL_FREQUENCY` as an annotation and quotes no figure.
7. **Maternal inheritance**: a homoplasmic maternal variant is acted on without waiting for an
   infant test; a heteroplasmic one sends the infant to testing.
8. **Not-assessed disclosure**: every STANDARD_PRECAUTIONS states that m.1494C>T and m.1095T>C
   were not assessed, so a negative is never read as "no MT-RNR1 risk".

## Scope

**One gene, one variant, one task.** The gate covers MT-RNR1 **m.1555A>G only**, chosen because it
is the best-evidenced variant, the only one the approved point-of-care test detects [1] and the only
one with newborn implementation-trial data [3][4]. Given ONE neonate's m.1555A>G assay evidence and
ONE proposed drug, it decides what may be reported. The gate does NOT call variants, read VCFs or
raw assay output, retrieve guidelines, choose or dose an alternative antibiotic, estimate absolute
risk, or use an LLM for the decision. The agent may orchestrate evidence assembly; deterministic
code decides the verdict.

**This is decision support for a qualified clinician. It is not a prescribing decision, not a
diagnosis, and not a substitute for the responsible clinician's judgement.** That sentence is
emitted in every report, not only in this document.

## Input Formats

`gate_input.json`, schema `aminoglycoside-safety-gate.input.v1`:

```json
{
  "schema": "aminoglycoside-safety-gate.input.v1",
  "subject_id": "SYNTH-001",
  "subject_type": "neonate",
  "proposed_drug": "gentamicin",
  "route": "intravenous",
  "assay": {
    "performed": true,
    "platform": "point_of_care",
    "variants_covered": ["m.1555A>G"],
    "result": "negative",
    "variants_detected": [],
    "heteroplasmy_level": null
  },
  "maternal_status": {"known": false, "variant": null, "heteroplasmy": null},
  "population": {"label": "Qatari", "published_carrier_frequency": null},
  "clinical_urgency": "high"
}
```

Field notes:
- `route` is one of `intravenous`, `intramuscular`, `intraperitoneal`, `inhaled`, `topical`,
  `enteral`. Topical and enteral are out of scope (bioavailability <1%) [1].
- `assay.result` is `negative`, `variant_detected`, `failed` or `not_returned`, and must be `null`
  when `performed` is `false`.
- `assay.variants_covered` lists what the **platform** can see, not what it reported. An empty list
  with `performed: true` is an input error. If it does not include `m.1555A>G`, rule A5 fires
  `ASSAY_DOES_NOT_COVER_M1555` (ABSTAIN).
- `assay.heteroplasmy_level` is `null` or a percentage in [0, 100]. NaN and out-of-range values are
  input errors.
- `maternal_status.variant` is `m.1555A>G` or `null`; any other value is an input error (out of
  scope). `maternal_status.heteroplasmy` is `homoplasmic`, `heteroplasmic` or `null`; `null` beside a
  known variant is an input error, not an assumption — the two states give different verdicts.
- `population.published_carrier_frequency` is `null`, or an object `{"value": <0–1>, "citation":
  "<source>"}`. A bare number is refused: the gate does not carry an uncited frequency.
- `clinical_urgency` (`high`, `standard` or `null`) is **recorded and reported, never used to weaken
  a verdict**. It only controls how prominently the "do not delay" line is rendered.

## Workflow

1. **Validate** (prescriptive): schema, types, enums, internal consistency (A1). Anything invalid is
   ABSTAIN with `INVALID_GATE_INPUT`; a maternal/infant contradiction is ABSTAIN with
   `INCONSISTENT_MATERNAL_RESULT`. The remaining rules are not evaluated.
2. **Evaluate** (prescriptive): rules A2–A6 in order, every one recorded, so a valid input always
   produces a six-row trace.
3. **Decide** (prescriptive): the **first** rule in order that fails sets the verdict. If none fails,
   the verdict is STANDARD_PRECAUTIONS with the fixed reason `NOT_ASSESSED_OTHER_VARIANTS`.
4. **Report** (prescriptive): write `report.md`, `result.json` and `reproducibility/`.
5. **Explain** (agent, flexible wording, fixed content): state the verdict, `allowed_claims`, the
   primary reason and `what_would_change_result` in plain language. Never reinterpret, soften or
   override the verdict. Never add a risk number the decision did not contain.

## CLI Reference

```bash
# One gate input
uv run python skills/aminoglycoside-safety-gate/aminoglycoside_safety_gate.py \
  --input gate_input.json --output <report_dir>

# Demo mode (five SYNTHETIC inputs bundled with the skill)
uv run python skills/aminoglycoside-safety-gate/aminoglycoside_safety_gate.py --demo --output /tmp/ag_gate_demo

# Via the ClawBio runner
uv run python clawbio.py run ag-gate --input gate_input.json --output <dir>
uv run python clawbio.py run ag-gate --demo
```

From sequencing data (helpers; they translate evidence and make no clinical decision):

```bash
# Synthetic mitochondrial VCF -> gate input. --depth is the read depth at chrM:1555; without
# adequate depth a missing call becomes result "failed" (ABSTAIN), never "negative".
uv run python skills/aminoglycoside-safety-gate/vcf_to_gate_input.py --vcf sample.vcf \
  --subject-id SYNTH-1 --drug gentamicin --route intravenous --depth 300 --output gate_input.json

# Numbered questions for a clinician, then the card (no JSON typing)
uv run python skills/aminoglycoside-safety-gate/clinician_intake.py --output intake_out

# Synthetic cohort: VCF -> adapter -> gate, checked against the rule table (invented scenario mix)
uv run python skills/aminoglycoside-safety-gate/synth_vcf_cohort.py --n 200 --seed 7 --outdir synth_cohort
```

The adapter's minimum depth (20 reads) is a placeholder, not a sourced threshold.

Exit status is 0 whenever a decision was written, ABSTAIN included; usage errors exit 2 without
writing a decision. `--config` is for calibration research only and is **not** forwarded by
`clawbio.py run ag-gate`.

## Demo

```bash
uv run python clawbio.py run ag-gate --demo
```

Expected output: five decisions over SYNTHETIC inputs (invented values; no real neonate, no real
assay run): `SYNTH-A` AVOID (`VARIANT_DETECTED`); `SYNTH-B` STANDARD_PRECAUTIONS
(`NOT_ASSESSED_OTHER_VARIANTS`, `NO_LOCAL_FREQUENCY` annotated); `SYNTH-C` ABSTAIN (`ASSAY_FAILED`);
`SYNTH-D` AVOID (`MATERNAL_HOMOPLASMIC_VARIANT`, `NO_TEST_AVAILABLE`); `SYNTH-E` ABSTAIN
(`INCONSISTENT_MATERNAL_RESULT`: a homoplasmic mother contradicts a negative infant result).

## Algorithm / Methodology

| Rule | Question | Fires with | Effect |
|---|---|---|---|
| A1 INPUT_VALID | Well-formed, in range, internally consistent (including infant m.1555A>G negative vs homoplasmic maternal m.1555A>G)? | `INVALID_GATE_INPUT`, `INCONSISTENT_MATERNAL_RESULT` | ABSTAIN (stops evaluation) |
| A2 SCOPE | A neonate, prescribed a listed aminoglycoside, by a systemic route? | `SUBJECT_OUT_OF_SCOPE`, `DRUG_NOT_AMINOGLYCOSIDE`, `ROUTE_OUT_OF_SCOPE` → NOT_APPLICABLE; `DRUG_UNRECOGNISED` → ABSTAIN | terminal; A3–A6 recorded as not_applicable |
| A3 VARIANT_DETECTED | m.1555A>G detected in the infant, at any heteroplasmy level? | `VARIANT_DETECTED` | **AVOID** |
| A4 MATERNAL | Mother has known **homoplasmic** m.1555A>G? | `MATERNAL_HOMOPLASMIC_VARIANT` | **AVOID** |
| A5 ASSAY_RESOLVED | Usable infant m.1555A>G result? Mother heteroplasmic with the infant unresolved also fires. | `ASSAY_FAILED`, `RESULT_NOT_RETURNED`, `NO_TEST_AVAILABLE`, `ASSAY_DOES_NOT_COVER_M1555`, `MATERNAL_HETEROPLASMIC_TEST_INFANT` | ABSTAIN |
| A6 POPULATION_REFERENCE | Published carrier frequency for the stated population? | `NO_LOCAL_FREQUENCY` | annotation only, **never changes the verdict** |

If no rule fails the verdict is STANDARD_PRECAUTIONS with the fixed reason
`NOT_ASSESSED_OTHER_VARIANTS`: m.1494C>T and m.1095T>C are outside this gate and were not assessed.

**Key parameters and their sources** (`config/calibration.yaml`, recorded with its sha256 in every
decision):

- **One variant: m.1555A>G.** CERSI-PGx and CPIC [1][8] treat m.1555A>G, m.1494C>T and m.1095T>C as
  predisposing (high evidence for the first two, moderate for m.1095T>C [8]). The gate assesses
  m.1555A>G only, the one the approved point-of-care test detects [1]. The other two, CPIC's
  uncertain-risk list and m.827A>G are **not assessed** and never reported as absent; extending the
  gate is a config and fixtures change. `load_config` refuses to run if `scope.variant` is changed,
  because every citation here is specific to it.
- **A negative result is STANDARD_PRECAUTIONS, not ABSTAIN.** Both guidelines recommend standard
  dosing, shortest course and monitoring when no variant is found [1][8], while stating that absence
  of a variant does not eliminate risk. (An earlier draft abstained on a negative single-variant
  test; that was our own choice, contradicted by the guideline, and would have put most tested
  babies in ABSTAIN.)
- **Maternal rule (A4/A5).** A homoplasmic maternal variant is inherited by the child, so no
  confirmatory testing is needed to act [1]; a heteroplasmic one means testing the infant can be
  considered [1].
- **Any detectable level triggers AVOID.** Avoidance is recommended at any detectable variant
  level [1], so the gate does not threshold on heteroplasmy, and `heteroplasmy.threshold` in the
  config **must stay null** — `load_config` refuses a number there, so a cut-off cannot be
  introduced by editing config alone.
- **A5 exists because assay failure is common, not rare.** 17.1% test failure (reduced to 5.7%) and
  80.6% of antibiotic-treated infants successfully tested in the PALOH implementation trial [3][4]
  [abstract-level figures, verify]. After a failed point-of-care test, CERSI-PGx says to use the
  antibiotic pathway set by local microbiology guidance [1].
- **The gate never recommends delay.** Where results are unavailable and clinical urgency is high,
  aminoglycoside treatment should not be delayed [1]. `do_not_delay_treatment` is therefore `true` in
  every decision, and `urgency.may_weaken_verdict` **must stay false** in the config.
- **A6 quotes no risk number as a verdict input.** Combined variant frequency is approximately 1 in
  330 [1]; m.1555A>G is 0.142% for CPIC's "Near Eastern" group — a database label, not a Gulf
  measurement [1 Table 1]. The only regional data are small patient studies (0/126 Qatari [9],
  0/72 Emirati [10]), which say nothing about carrier frequency. For Gulf populations the gate
  records `NO_LOCAL_FREQUENCY`, and `population_reference.quote_frequency_in_verdict` **must stay
  false** in the config.

**What STANDARD_PRECAUTIONS means, and does not.** Reaching it establishes only that m.1555A>G was
assayed and not detected. It does not exclude m.1494C>T or m.1095T>C (not assessed), other genetic
determinants, or non-genetic ototoxicity (prematurity, renal impairment, severe inflammatory
response, prolonged exposure, high drug levels) [1]. Prior tolerance of an aminoglycoside does not
abolish risk from later doses [1]. Penetrance evidence is observational (level 2–4): m.1555A>G
63–100%, m.1494C>T 21–40% [1][7]. STANDARD_PRECAUTIONS is a reportability state, never a clearance;
standard dosing, shortest course, drug monitoring and hearing surveillance apply.

**Heteroplasmy.** No safe threshold exists; levels differ between tissues and blood or buccal DNA may
not reflect the cochlea [1][8]. One early study (<20% asymptomatic, >50% ototoxic) is quoted in [1]
but must not be used as a cut-off. The gate records the level and never downgrades on it.

## Example Queries

- "The Genedrive test on this baby came back negative — can we give gentamicin?"
- "Gate this MT-RNR1 result before we prescribe amikacin"
- "The point-of-care assay failed and we need antibiotics now. What can we conclude?"
- "Mum is a known homoplasmic m.1555A>G carrier and the baby hasn't been tested yet."

## Example Output

Excerpt of `report.md` (`--demo`, SYNTH-B):

```markdown
## SYNTH-B · gentamicin

**Verdict: STANDARD_PRECAUTIONS** (NOT_ASSESSED_OTHER_VARIANTS)

m.1555A>G was assayed and not detected; standard dosing, shortest feasible course, drug monitoring
and hearing surveillance - not a clearance

### What may be reported
- m.1555A>G assayed and not detected: yes
- Aminoglycoside avoidance indicated: no

### What may NOT be reported
- That the neonate is not a carrier. `carrier_status_excluded: false`
- That the neonate is safe or cleared. The gate has no such verdict.
- Any numeric risk estimate. `quantified_risk: false`

### Not assessed
`not_assessed: [m.1494C>T, m.1095T>C]` — outside this gate's scope and never reported as absent.

### Rule trace
| Rule | Question | Outcome | Detail |
|---|---|---|---|
| A1 INPUT_VALID | Is the gate input well-formed, in range and internally consistent? | pass | schema v1, 18 fields read |
| A2 SCOPE | Is this an in-scope subject, drug and route ...? | pass | gentamicin, intravenous, neonate |
| A3 VARIANT_DETECTED | Was m.1555A>G detected in the infant, at any heteroplasmy level? | pass | m.1555A>G not among detected variants |
| A4 MATERNAL | Does the mother carry homoplasmic m.1555A>G? | pass | no maternal result known |
| A5 ASSAY_RESOLVED | Did a usable infant m.1555A>G result exist? | pass | result 'negative' from 'point_of_care', which covers m.1555A>G |
| A6 POPULATION_REFERENCE | Is a published carrier frequency available for the stated population? | note | no published carrier frequency supplied for Qatari; the gate quotes none |

Annotations (never change the verdict): NO_LOCAL_FREQUENCY.

### What would change the result
- VARIANT_DETECTED: m.1555A>G detected at any heteroplasmy level, or a homoplasmic maternal
  m.1555A>G result, would make this AVOID
- NOT_ASSESSED_OTHER_VARIANTS: testing m.1494C>T and m.1095T>C (outside this gate) could reveal a
  different risk; a negative result there would still not be a clearance
```

## Output Structure

```
<output_dir>/
  report.md          # human-readable verdict, allowed claims, rule trace
  result.json        # ClawBio result envelope, full deterministic decision
  reproducibility/
    commands.sh      # portable replay (finds CLAWBIO_ROOT at replay time)
    environment.yml  # resolved environment
    checksums.sha256 # sha256 of every output, labelled relative to <output_dir>
```

## Dependencies

Python >= 3.12, `pyyaml`. No network access in the decision path. If the agent uses `clinpgx` to
assemble evidence beforehand, note that it sends gene and drug names to `api.clinpgx.org` — see
`docs/data-handling.md`.

## Gotchas

- **A negative m.1555A>G result is not a negative MT-RNR1 result.** The commonest real-world input
  gives STANDARD_PRECAUTIONS with two variants stated as not assessed. A reviewer may expect either a
  clearance or an abstention; the gate gives neither, which is the point.
- **Positive point-of-care → AVOID immediately.** NICE advises laboratory confirmation; the gate
  notes it but never holds treatment for it.
- **Do not build a heteroplasmy cut-off** from the single early study quoted in the guideline. The
  config refuses one, and a test pins that refusal.
- **`variants_covered` must come from the platform, not the result.** Inferring coverage from which
  variants were reported silently turns an assay that never looked at m.1555A>G into a negative.
- **Do not add a drug to the aminoglycoside list without its source.** An unknown name abstains on
  purpose. Making unknown names NOT_APPLICABLE instead would silently clear every aminoglycoside the
  list is missing.
- **Urgency is never an input to the verdict.** It only controls how prominently the "do not delay"
  line is rendered; a property test pins that.
- **Heteroplasmy `null` is not `0`.** A detected variant with an unknown level still triggers AVOID.
- **"Near Eastern" is not "Gulf".** Do not present 0.142% as a Qatari frequency.
- **A4 only fires on homoplasmic.** A heteroplasmic mother with a resolved negative infant result
  gives STANDARD_PRECAUTIONS: the infant's own result governs. Blood or buccal DNA may not reflect
  the cochlea, which is why that verdict is not a clearance.
- **Demo data is synthetic and must stay synthetic.** Every fixture carries a `notes` field saying
  so, and a test asserts it.

## Safety

- Local-only decision path; no network calls, no patient data, no LLM in the decision, no clock (so
  identical runs are byte-identical).
- Synthetic inputs only in this repository. No real or identifiable neonatal data at any point.
- The gate never emits a verdict of "safe" and never emits a numeric risk.
- The gate never recommends delaying or withholding antibiotics; it only distinguishes
  aminoglycoside from non-aminoglycoside choice, and flags what remains unknown.
- Required disclaimer, emitted automatically on every report: *ClawBio is a research and educational
  tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare
  professional before making any medical decisions.*

## Agent Boundary

The agent may: assemble the gate input, explain the verdict in plain language, and suggest that a
clinician consider an alternative regimen **in general terms** when the verdict is AVOID.

The agent may not: choose or dose a specific alternative antibiotic, override or soften a verdict,
add a risk figure, infer coverage or heteroplasmy, edit `config/calibration.yaml` to change a
result, or proceed when the input is invalid.

## Chaining Partners

| Skill | Direction | How |
|---|---|---|
| `clinpgx` | upstream | retrieve CPIC MT-RNR1 annotations while assembling the gate input (sends gene and drug names to `api.clinpgx.org`) |
| `variant-annotation` | upstream | annotate a called mitochondrial variant before it is normalised into `assay.variants_detected` |
| `pharmgx-reporter` | downstream | a full multi-gene report; this gate decides the single MT-RNR1 question the reporter currently returns as "not assessed" |
| `prs-applicability-gate` | sibling | same verdict-plus-rule-trace shape for polygenic scores; read it first for the house pattern |

## Maintenance

- **Review cadence**: on each CERSI-PGx or CPIC MT-RNR1 update, and at least yearly.
- **Staleness signals**: a point-of-care platform that covers m.1494C>T or m.1095T>C (A5's coverage
  check and the not-assessed disclosure both change); a published Gulf population carrier frequency
  (A6 gains a real annotation); a new CPIC phenotype or recommendation strength; a heteroplasmy
  threshold entering a guideline (which would require a new `calibration_version`, not a config edit).
- **Deprecation criteria**: retire if a guideline-maintained decision service covers the unresolved
  cases (failed assay, maternal heteroplasmy, platform coverage) with the same auditability.
- **Figures to verify before any external use**: everything tagged `[abstract]` below.

## Citations

> **Verify references 2–7 and 9–10 against the published record before submission.** They were taken
> from database abstracts, not from the papers. References 1 and 8 were read in the source text.

1. McDermott JH, et al. MT-RNR1 genotype testing for preventing aminoglycoside-mediated ototoxicity:
   a guideline developed by the UK CERSI-PGx. *Br J Clin Pharmacol*. 2026. doi:10.1002/bcp.70712
   — primary source for the variant set, "any detectable level", "do not delay", ~1 in 330, maternal
   inheritance, point-of-care coverage, Table 1 frequencies. **Read in full (open-access PDF, 2026-12-03).**
2. Destouni A, et al. Non-invasive prenatal MT-RNR1 pharmacogenetic testing. *medRxiv*. 2026.
   — point-of-care test covers m.1555A>G only; 20% failure rate reported. [abstract]
3. Shabaninejad H, et al. Genedrive kit for detecting m.1555A>G in neonates and their mothers:
   systematic review and cost-effectiveness analysis. *Health Technol Assess*. 2024;28(75).
   — 17.1% test failure; cost-effectiveness. [abstract]
4. McDermott JH, et al. Rapid point-of-care genotyping to avoid aminoglycoside-induced ototoxicity in
   neonatal intensive care. 2022. — 751 neonates; 80.6% tested; 26-minute turnaround. [abstract;
   journal name to confirm]
5. Peterson J, et al. In or out: experience and ethical issues with an opt-out neonatal genetic
   study. *BMJ Paediatr Open*. 2024. — 7–13% of newborns receive a septic screen; 60-minute target.
   [abstract]
6. Edison PE, et al. Mitochondrial mutation m.1555A>G and aminoglycoside-induced hearing loss in
   neonates: an integrative review. *Front Pediatr*. 2026. — newborn frequency 0.2% (0–0.3%). [abstract]
7. Gaafar D, et al. Pharmacogenetics of aminoglycoside-related ototoxicity: a systematic review.
   *J Antimicrob Chemother*. 2024. — penetrance up to 100%; evidence level 2–4. [abstract]
8. McDermott JH, et al. Clinical Pharmacogenetics Implementation Consortium guideline for the use of
   aminoglycosides based on MT-RNR1 genotype. *Clin Pharmacol Ther*. 2022;111(2):366–372.
   PMID 34032273. — phenotypes (increased / normal / uncertain risk), recommendation strengths, no
   heteroplasmy threshold, class-wide scope, routes. **Main text and Tables 1–2 read; supplement and
   rating scheme not read.**
9. Alkowari MK, et al. GJB2 and GJB6 genes and the A1555G mitochondrial mutation are only minor
   causes of nonsyndromic hearing loss in the Qatari population. *Int J Audiol*. 2011. — 0/126
   patients carried A1555G. [abstract]
10. Elsayed O, et al. Mutation spectrum of non-syndromic hearing loss in the UAE. *Mol Genet Genomic
    Med*. 2022. — no mitochondrial variants in 72 Emirati patients. [abstract]
