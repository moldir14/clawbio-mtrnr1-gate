# 5-minute demo script

Rehearse twice, timed. Run every command once before going on stage so the output folders exist.
All commands from the `ClawBio` folder.

## 1. The problem and who it helps (30 s)

> "A newborn with suspected sepsis needs antibiotics within an hour. If the baby carries one
> mitochondrial variant, m.1555A>G, a single dose of gentamicin can make them permanently deaf.
> A bedside test exists, but some tests fail, and the guidelines are thin on what to do then.
> We built a gate that gives the clinician a consistent, auditable answer, including 'I can't tell'."

Optional opening slide: `clawbio.py run pharmgx --demo` reports MT-RNR1 as not assessed.

## 2. Live run (2 min)

```bash
uv run python skills/aminoglycoside-safety-gate/clinician_intake.py --output intake_out
```

Answer: `SYNTH-DEMO`, gentamicin, intravenous, **sequencing result available**,
`skills/aminoglycoside-safety-gate/examples/vcf/synthetic_V1_variant_detected.vcf`, depth `412`,
mother unknown, urgency high. Show **AVOID (VARIANT_DETECTED)**.

> "The clinician never sees JSON. They answer five questions; the software reads the VCF."

Open `intake_out/SYNTH-DEMO/report.md`: point at the rule trace and the citations.

## 3. Where the agent says "I can't conclude this" (1 min)

Run the intake again with the same answers, but VCF `synthetic_V2_no_call.vcf` and press Enter for depth.
Show **ABSTAIN (ASSAY_FAILED)**.

> "There is no variant in this file, but we don't know that position 1555 was ever read. A naive tool
> would say negative. Ours says it can't tell, tells the clinician not to delay treatment, and says what
> would change the answer: a repeat test."

Then point at a STANDARD_PRECAUTIONS card in `demo_out/report.md`:

> "Even a negative is not a clearance: two other risky variants were not tested, and the card says so."

## 4. How anyone can rerun it (30 s)

```bash
uv run pytest skills/aminoglycoside-safety-gate/tests -q
uv run python skills/aminoglycoside-safety-gate/synth_vcf_cohort.py --n 200 --seed 7 --outdir synth_cohort
```

> "Every test checks verdicts that come from the guidelines, not from our code. 200 synthetic babies,
> all matching the rule table, and the same seed gives the same cohort. Each run writes a bundle with
> the exact command, environment and checksums."

## 5. What it could become (1 min)

> "This is close to a guideline lookup table, and we say so. The value is in the unclear cases:
> about one in five babies gets no usable result. Next steps: connect to the bedside test or a lab
> pipeline, add the other two variants as a config change, and give audiology a list of babies exposed
> without a conclusive result."

## Questions judges may ask

- **"Why not just avoid gentamicin if the baby has the variant?"** That rule is one of six and the
  easy case. Most babies don't carry it; the hard part is a failed, missing or partial result.
- **"Where does 20 reads come from?"** It's a placeholder we flagged; it should come from the
  sequencing protocol.
- **"Is this real data?"** No. Everything is synthetic, by design.
