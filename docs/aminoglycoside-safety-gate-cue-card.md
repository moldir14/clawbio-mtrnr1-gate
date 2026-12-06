# Demo cue card (read from this, paste commands one at a time)

Open a terminal, make the text big, and run this first:

```bash
cd /Users/moldir_t/Desktop/hackathon/ClawBio
```

## 1. Carrier gives AVOID (about 1 min)

Say: "This is a real public GenBank mitochondrial sequence that carries the A1555G variant."

```bash
python3 skills/aminoglycoside-safety-gate/vcf_to_gate_input.py --vcf public_data/genbank_mt/vcf/MT734693.1.vcf --subject-id PUBLIC-MT734693 --drug gentamicin --route intravenous --accept-filter fa --urgency high --output demo_run/carrier/gate_input.json
```

```bash
uv run python skills/aminoglycoside-safety-gate/aminoglycoside_safety_gate.py --input demo_run/carrier/gate_input.json --output demo_run/carrier/card
```

On screen: `AVOID ['VARIANT_DETECTED']`. Then open the card and point at the rule trace:

```bash
open demo_run/carrier/card/report.md
```

## 2. "I can't tell" gives ABSTAIN (about 1.5 min). This is your main story.

Say: "No variant in this file. But was position 1555 ever read? We don't know."

```bash
python3 skills/aminoglycoside-safety-gate/vcf_to_gate_input.py --vcf skills/aminoglycoside-safety-gate/examples/vcf/synthetic_V2_no_call.vcf --subject-id SYNTH-NOCALL --drug gentamicin --route intravenous --urgency high --output demo_run/nocall/gate_input.json
```

On screen: `assay.result = failed (no G call and no read depth ...)`.

```bash
uv run python skills/aminoglycoside-safety-gate/aminoglycoside_safety_gate.py --input demo_run/nocall/gate_input.json --output demo_run/nocall/card
```

On screen: `ABSTAIN ['ASSAY_FAILED']`. Say: "A naive tool would call this negative. Ours says it can't tell, do not delay treatment, and says what would change the answer."

```bash
open demo_run/nocall/card/report.md
```

Point at: "Do not delay antibiotic treatment" and "What would change the result".

## 3. Same file with coverage gives STANDARD_PRECAUTIONS (30 s, optional)

Say: "Now the lab tells us 300 reads covered that position."

```bash
python3 skills/aminoglycoside-safety-gate/vcf_to_gate_input.py --vcf skills/aminoglycoside-safety-gate/examples/vcf/synthetic_V2_no_call.vcf --subject-id SYNTH-COVERED --drug gentamicin --route intravenous --depth 300 --urgency high --output demo_run/covered/gate_input.json
```

```bash
uv run python skills/aminoglycoside-safety-gate/aminoglycoside_safety_gate.py --input demo_run/covered/gate_input.json --output demo_run/covered/card
```

On screen: `STANDARD_PRECAUTIONS`. Say: "Even a negative is not safe. Two other variants were not tested, and the card says so."

## 3b. The contradiction catch (30 s). Shows this is not a simple if/else.

Say: "The mother carries the variant in all her cells, so the baby must too. But the baby's test says negative. One of these is wrong."

```bash
python3 skills/aminoglycoside-safety-gate/vcf_to_gate_input.py --vcf skills/aminoglycoside-safety-gate/examples/vcf/synthetic_V2_no_call.vcf --subject-id SYNTH-CONFLICT --drug gentamicin --route intravenous --depth 300 --mother homoplasmic --urgency high --output demo_run/conflict/gate_input.json
```

```bash
uv run python skills/aminoglycoside-safety-gate/aminoglycoside_safety_gate.py --input demo_run/conflict/gate_input.json --output demo_run/conflict/card
```

On screen: `ABSTAIN ['INCONSISTENT_MATERNAL_RESULT']`. Say: "A lookup table would pick one answer. The gate refuses to choose, says recheck the sample, and still says do not delay treatment."

## 4. Trust (about 45 s)

```bash
uv run pytest skills/aminoglycoside-safety-gate/tests -q -p no:warnings
```

```bash
uv run python skills/aminoglycoside-safety-gate/synth_vcf_cohort.py --n 200 --seed 7 --outdir demo_run/cohort
```

Say: "93 tests with expected answers from the guidelines. 200 synthetic babies, all matching the rule table. Same seed, same cohort."

## Slide: what happens to 1,000 NICU admissions

Arithmetic, not a measurement. Rates from PALOH (McDermott 2022) and the HTA (Shabaninejad 2024), taken
from abstracts and **not yet checked against the papers**. Assumes the failure rate applies to each test
performed, the carrier rate is 3 in 751, and no mother results are known.

| Step | Rate used | Babies | Verdict |
|---|---|---|---|
| Not tested at all | 19.4% (80.6% tested) | 194 | ABSTAIN |
| Tested, test failed | 17.1% of 806 tests | 138 | ABSTAIN |
| Tested, variant found | 3 in 751 | about 3 | AVOID |
| Tested, not found | the rest | 666 | STANDARD_PRECAUTIONS (not a clearance) |

Say: "Roughly 1 in 3 babies ends up with no usable result. That's who the gate is for. The HTA reports the
failure rate falling to 5.7% with practice. Even then, about 240 in 1,000 abstain, because 1 in 5 aren't tested."

## Slide: what's next

1. Extend `config/calibration.yaml` to m.1494C>T and m.1095T>C, the other two increased-risk variants. Then
   decide how to report CPIC's uncertain-risk list (20 variants in our notes), without turning "uncertain" into "risk".
2. Get a result before the 60-minute clock starts: maternal testing in pregnancy. A homoplasmic mother
   already gives AVOID under rule R2. (Not NIPT of the baby: free DNA in maternal blood is mostly the
   mother's mitochondrial DNA, so it can't easily read the baby's.)
3. Gulf carrier frequencies from regional studies, so the card can show a sourced local number instead of
   "no local frequency". Use published figures only.

## If something breaks

Say "let me show you the saved result" and open `demo_run/carrier/card/report.md` and `demo_run/nocall/card/report.md`. Run everything once before you go on stage so these exist.

## Say these limits out loud

- All data is synthetic or public. No real patients. The public sequences are adults, not newborns.
- The 20-read minimum depth is a placeholder, not from a source.
- One variant only. The other two are "not assessed" on every card.
- This is close to a guideline lookup table. The value is in the unclear cases.
