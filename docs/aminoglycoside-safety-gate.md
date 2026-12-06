# Newborn gentamicin gate (MT-RNR1 m.1555A>G)

ClawBio hackathon, Track 2 (women's and newborn health), Sidra Medicine, 5-6 Dec 2026.

> **Definition of done.** Given a newborn's MT-RNR1 m.1555A>G result (synthetic) and a proposed
> aminoglycoside, the gate returns **AVOID**, **STANDARD_PRECAUTIONS**, **ABSTAIN** or **NOT_APPLICABLE**,
> with the rule it applied, a citation for every clinical claim, and what it cannot conclude and what
> would change that. It never says "safe" and never tells the clinician to delay treatment.

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical
diagnoses. Consult a healthcare professional before making any medical decisions.* All data here is
SYNTHETIC.

## The problem

Babies with suspected sepsis need antibiotics within about 60 minutes. If a baby carries m.1555A>G,
one dose of gentamicin can cause permanent deafness. A bedside test exists, but some tests fail or
come back too late, and it covers only one of the three risky variants. The guidelines (CERSI-PGx 2026,
CPIC 2022) say what to do with a clear result; they say little about the unclear ones. This gate makes
those cases explicit and auditable.

## Pipeline

```
Lab (not us):  FASTQ -> align -> BAM -> variant caller -> VCF   (+ read depth at chrM:1555)
Intake:        vcf_to_gate_input.py  +  clinician_intake.py (drug, route, mother, urgency)
Decision:      aminoglycoside_safety_gate.py   rules R1-R6, fixed order, no AI, no network
Output:        report.md (the card) + result.json + reproducibility/
```

## The rules (first match wins)

| Order | Situation | Verdict |
|---|---|---|
| 1 | Input invalid or contradictory | ABSTAIN |
| 2 | Not a systemic aminoglycoside (R6) | NOT_APPLICABLE |
| 3 | m.1555A>G detected in the baby (R1) | AVOID |
| 4 | Mother homoplasmic for m.1555A>G (R2) | AVOID |
| 5 | No usable baby result, or mother heteroplasmic and baby unresolved (R3, R4) | ABSTAIN, do not delay treatment |
| 6 | m.1555A>G tested and not detected (R5) | STANDARD_PRECAUTIONS, not a clearance |

## Run it

From the `ClawBio` folder, after `uv sync`:

```bash
# 1. The five bundled synthetic cases (E is the contradiction case)
uv run python skills/aminoglycoside-safety-gate/aminoglycoside_safety_gate.py --demo --output demo_out

# 2. A clinician answers numbered questions and gets the card
uv run python skills/aminoglycoside-safety-gate/clinician_intake.py --output intake_out

# 3. 200 synthetic babies, VCF -> adapter -> gate, checked against the rule table
uv run python skills/aminoglycoside-safety-gate/synth_vcf_cohort.py --n 200 --seed 7 --outdir synth_cohort

# 4. All tests
uv run pytest skills/aminoglycoside-safety-gate/tests -q

# 5. Replay a run from its bundle and verify the checksums
bash demo_out/reproducibility/commands.sh
cd demo_out && shasum -a 256 -c reproducibility/checksums.sha256
```

## How to trust it

- Every verdict carries a rule ID, reason codes, citations, a rule trace and "what would change the result".
- The decision is a pure function of the input and `config/calibration.yaml`: two runs give identical files.
- Known-answer tests take their expected verdicts from the guidelines, not from the code.
- The synthetic cohort test can fail: a test deliberately breaks the adapter and checks that mismatches appear.
- A property test found a real bug during development (a NaN read depth was read as a negative) and now pins it.

## Limits (we say these out loud)

- One variant only. m.1494C>T and m.1095T>C are **not assessed**, and every card says so.
- With these rules the gate is close to a guideline lookup table. The contribution is the unclear
  cases, the not-assessed disclosure, the trace and the reproducibility.
- No Gulf carrier frequency exists; the regional angle is stated as an absence.
- The adapter's minimum depth (20 reads) is a placeholder, not a sourced threshold.
- The adapter is tested on synthetic VCFs only, not on output from a real variant caller.
- The cohort's scenario mix is invented to exercise every rule; its counts are not findings.
- Some figures in the team's research notes come from abstracts and still need checking against the papers.

## What it could become

Point-of-care MT-RNR1 testing already runs in UK neonatal units. The gate could sit between that test
(or a lab's sequencing pipeline) and the prescribing system, so the unclear results get a documented,
consistent answer and the audiology team gets a list of babies exposed without a conclusive result.

## Team

| Role | Who |
|---|---|
| Clinical rules, SKILL.md, sources | Moldir |
| Code review and extension | Nidhal |
| Tests, synthetic data, reproducibility | Selma or Amna |
| README, demo script, rehearsal | Selma or Amna |
