# Paper B: development analyses D1–D4. Plan fixed 21 December 2026, before any of these models was fitted

**Status.** These analyses were planned on 21 December 2026, after the primary and additional results were known and after four journals had declined the manuscript at the desk. The last of those, Population and Environment, asked for a fuller substantive framing and interpretation (see `papers/B/DEVELOPMENT_PLAN.md`, approved by the author the same day).

They are **post hoc**. They change none of the pre-specified hypotheses, models or verdicts (design specification 2026-10-22; `papers/B/results_keys.md`), nor the additional analyses A1–A3 (`papers/B/envres/analysis_plan_addendum.md`). The manuscript will report them as not pre-specified.

Before this plan was written, the following were looked at:
- the completeness of the new variables (below);
- the distribution of trimester SPI-3 in the birth-weight sample (share of children at or below −1: 13.7–13.9%; at or below −1.5: 4.9–5.0%, by trimester).

No association between any exposure and any outcome in this plan had been computed.

**Data.** The same 492,547 children, climate linkage, survey weights (`weight`), covariates (`COV`) and clustering (`~region_id + birth_ym`, unless stated). New variables come from the raw children's recode files through `models/B/py/development_vars.py`, row-aligned with `analysis_child.parquet` (controlled data; not committed):
- `partner_agri`, `mother_agri`: husband's or partner's, and the respondent's, grouped occupation is "agricultural". Asked only in the **state module**, a random subsample of households: 17% of children in NFHS-4 and 15% in NFHS-5.
- `state_weight`: the state-module women's weight (NFHS-4 `sv005`, NFHS-5 `sweight`), divided by 10^6.
- `mother_bmi`: v445 / 100 within 12–60, set to missing if the woman is currently pregnant (v213 = 1). Measured at interview; 90% present.
- `anc_visits`: m14, 0–20 visits. Asked for the most recent birth; 72–74% present.
- `facility_delivery`: m15 in the public or private health-facility codes (20–39) against home or other. 99.7% present.
- Women's own land ownership (v745b) was extracted but is **not used**. It measures the woman's own landholding, not the household's access to farmland, and would add a test without a clear reading.

Only aggregate estimates leave the machine. Cells under the minimum size are suppressed, as for every published table.

Notation:
- "H4 model": the primary birth-weight model, birth weight on T1–T3 dryness and T1–T3 maximum-temperature anomaly, with `COV`, fixed effects `region_id + birth_ym`, in the birth-weight sample `s_bw`.
- "H5 model": the primary model of HAZ at 24–59 months on 1,000-day dryness `dry1000_2459`, with `COV` and fixed effects `region_id + birth_ym + age_fe`, in `s_haz2459`.
- An estimate is "harmful" if it lowers birth weight or HAZ with more dryness.

## D1. Livelihood: for whom do rainfall deficits matter?

**Reasoning.** Rainfall deficits reach children mainly through farm incomes, food and work. If that pathway operates, the dryness estimates should be more harmful where more households depend on agriculture.

**D1a (primary; full sample).** District agrarian share:
- Definition: the state-weighted share of state-module children whose partner or mother works in agriculture, by district (`region_id`), pooled over the two rounds. A child counts as agricultural if either parent's occupation is agricultural. Children with both occupations missing are excluded from the numerator and the denominator.
- Districts with fewer than 30 state-module children get no share; their children are dropped from D1a, and the number dropped is reported.
- Scaling: the share is standardized to z, using the weighted mean and SD over children in the birth-weight sample.
- Model: the interactions `T1_dry:agr_z`, `T2_dry:agr_z` and `T3_dry:agr_z` are added to the H4 model, and `dry1000_2459:agr_z` to the H5 model. The main effect of `agr_z` is absorbed by the district fixed effects.
- Reporting: each interaction per SD of agrarian share. Also the trimester-dryness estimate per IQR of dryness at the 10th and 90th percentiles of agrarian share (children-weighted).
- **Rule.** Livelihood modification is **supported** for birth weight if the T2 or T3 interaction is negative with a 95% CI excluding 0. For HAZ at 24–59 months, it is supported if the `dry1000_2459` interaction is negative with a 95% CI excluding 0. Otherwise it is **not supported**.

**D1b (supporting; state-module subsample).** Agricultural household:
- Indicator `agri_hh` (partner or mother in agriculture), in children with a known value.
- Weights: `state_weight`.
- Model: the H4 model with `T2_dry:agri_hh` and `T3_dry:agri_hh` (main effect of `agri_hh` included), and the H5 model with `dry1000_2459:agri_hh`.
- Reporting: estimates only, no rule. The text states whether their direction agrees with D1a.

**D1c (supporting; full sample).** Rural residence:
- Model: the same interactions with `rural` (v025 = 2) in the H4 and H5 models. The main effect is in the covariates.
- Reporting: estimates only, no rule.

## D2. Severity: do severe deficits matter when average dryness does not?

**D2a. Birth weight.**
- In the H4 model, linear T1–T3 dryness is replaced by categories of each trimester's mean SPI-3:
  - severe deficit: −1.5 or below;
  - moderate deficit: above −1.5 and at most −1;
  - wet: 1 or above;
  - near normal (reference): above −1 and below 1.
- The maximum-temperature anomalies are kept.
- **Rule.** A severe-deficit effect on birth weight is **detected** if the T2 or T3 severe-deficit coefficient is negative with a 95% CI excluding 0. Otherwise it is **not detected**, and the lower confidence limits are reported as the largest decrement not excluded.

**D2b. HAZ at 24–59 months.**
- In the H5 model, `dry1000_2459` is replaced by indicators for the number of the five windows (T1, T2, T3, months 0–11 and 12–23) with mean SPI-3 at or below −1: one, and two or more, against none.
- **Rule.** Detected if the "two or more" coefficient is negative with a 95% CI excluding 0. Otherwise not detected.

## D3. Pathways: maternal nutrition and care-seeking

Estimates only, without verdicts. These outcomes lie on possible pathways and are measured differently from the primary outcomes.

- **D3a. Mother's BMI.**
  - Sample: one row per mother (`bidx` = 1).
  - Model: BMI on dryness in the 12 months before interview (`recent12_dry`) and the 12-month maximum-temperature anomaly (`recent12_tmax_anom`), with `COV`. Fixed effects `region_id + interview_ym`; clustering `~region_id + interview_ym`.
  - Reporting: kg/m² per IQR of dryness.
- **D3b. Antenatal visits.**
  - Sample: the most recent birth (`bidx` = 1) with `anc_visits` known.
  - Model: visits on T1–T3 dryness and T1–T3 heat, with `COV` and fixed effects `region_id + birth_ym`.
  - Reporting: visits per IQR of T1–T3 dryness.
- **D3c. Facility delivery.**
  - Sample: all births with `facility_delivery` known.
  - Model: a linear probability model with the same right-hand side as D3b.
  - Reporting: percentage points per IQR of T3 dryness, and of T1 and T2.

A pathway estimate counts as **evidence of a pathway** if its 95% CI excludes 0 in the harmful direction: lower BMI, fewer visits or fewer facility deliveries with more dryness. This is descriptive and is not a verdict on any hypothesis.

## D4. Where does the heat placebo bias enter?

**Reasoning.** The base placebo model (additional analysis A1, base specification: the H4 model plus `placebo_dry` and `placebo_tmax_anom`) gave 15.3 g per 1 °C of post-birth heat. D4 asks whether this bias comes from:
- selection into the weighed sample;
- recall;
- interview timing;
- heaping.

**D4a. Selection.**
- Sample: all children (not only `s_bw`).
- Model: a linear probability model of "birth weight reported" (`s_bw`) on the same right-hand side as the base placebo model, with the same fixed effects and clustering.
- **Rule.** Selection is **implicated** if the `placebo_tmax_anom` coefficient has a 95% CI excluding 0.

**D4b. Source.** The base placebo model with `placebo_tmax_anom` interacted with card-recorded weight (`bw_card`; main effect included).

**D4c. Recall interval.** The same, interacted with child aged 24–59 months at interview against 0–23 months (`age_m`).

**D4d. Interview season.** The same, interacted with interview in the hot season (interview calendar month March–June) against other months.

**D4e. Heaping.** The base placebo model with birth weights at a multiple of 500 g excluded.

**Rule for D4b–D4d.**
- A feature is **implicated** if the interaction has a 95% CI excluding 0.
- In D4e, heaping is **implicated** if the placebo estimate falls below half the base estimate (7.65 g per 1 °C) with a 95% CI including 0.

**Reporting.** The placebo estimate in each stratum is reported with its CI.

## Outputs and labelling

- Keys `B.dev.*`, written by `models/B/14_development.R` to `papers/B/development/results_development.json`, with the aggregate table `papers/B/development/development_models.csv`.
- Displays are formatted with the same helpers as the primary and additional keys.
- The manuscript reports D1–D4 as additional analyses planned after four desk rejections (not pre-specified) and cites this plan by commit.
- With six rules (D1a × 2, D2a, D2b, D4a, plus the D4b–D4e features), no multiplicity correction is applied. The text treats single findings as hypothesis-generating and gives most weight to patterns that agree across D1a–D1c.
