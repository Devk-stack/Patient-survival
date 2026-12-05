# Patient survival analysis: who needs earlier support?

> **[Open the live dashboard](https://devk-stack.github.io/Patient-survival/dashboard.html)** · [Excel models](excel/) · [Charts](charts/)

![Key chart](charts/01_km_by_ecog.png)

## The answer
**Performance status is the strongest predictor of survival. Median survival is 428 days for fully active patients versus 201 days for limited patients; each ECOG step raises the hazard of death by 67%.**

## Charts

![01 km by ecog](charts/01_km_by_ecog.png)

![02 hazard ratios](charts/02_hazard_ratios.png)

![03 death share](charts/03_death_share.png)

*Interactive dashboard: [open it live](https://devk-stack.github.io/Patient-survival/dashboard.html) (also in the repo as `dashboard.html`).*

## What we found
1. **Overall median survival is 337 days** in 213 patients (151 deaths; the rest are censored).
2. **One-year survival** is 56% for fully active patients versus 21% for limited patients (log-rank test across groups p = 0.0002).
3. **Sex also matters:** men have a hazard ratio of 1.80 versus women (95% CI 1.28-2.55).
4. **The Cox model ranks patients only modestly well:** cross-validated concordance 0.63 (0.5 = random).

## What we recommend
- Use performance status at diagnosis to prioritise early supportive and palliative care planning.
- Track weight loss and age alongside ECOG in risk reviews.

- Validate on a larger, current cohort before changing practice.

> **Data note:** Historical trial cohort of 228 patients; associations, not causal effects. Proportional-hazards assumption not formally tested here. Not clinical guidance.

## How we got there
1. Drop patients missing ECOG or weight loss.
2. Summarise groups with SQL (DuckDB).
3. Estimate Kaplan-Meier curves and test differences (log-rank).
4. Fit a Cox proportional hazards model and validate with 5-fold concordance (see `ML_EXPLAINED.md`).

**Data:** NCCTG advanced lung cancer cohort (lifelines/R survival package); 228 patients

## What is in this folder
| File | Purpose |
|---|---|
| `analysis.py` | Pipeline |
| `queries.sql` | SQL summaries |
| `ML_EXPLAINED.md` | Plain-English guide + interview Q&A |
| `dashboard.html` | Interactive dashboard |
| `charts/` | Three charts |
| `excel/` | Formula dashboard + native PivotTables |
| `data/` | Outputs |

## Reproduce
```bash
pip install pandas lifelines matplotlib plotly xlsxwriter duckdb
python analysis.py
```
