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

## 4. Trust (about 45 s)

```bash
uv run pytest skills/aminoglycoside-safety-gate/tests -q -p no:warnings
```

```bash
uv run python skills/aminoglycoside-safety-gate/synth_vcf_cohort.py --n 200 --seed 7 --outdir demo_run/cohort
```

Say: "93 tests with expected answers from the guidelines. 200 synthetic babies, all matching the rule table. Same seed, same cohort."

## If something breaks

Say "let me show you the saved result" and open `demo_run/carrier/card/report.md` and `demo_run/nocall/card/report.md`. Run everything once before you go on stage so these exist.

## Say these limits out loud

- All data is synthetic or public. No real patients. The public sequences are adults, not newborns.
- The 20-read minimum depth is a placeholder, not from a source.
- One variant only. The other two are "not assessed" on every card.
- This is close to a guideline lookup table. The value is in the unclear cases.
