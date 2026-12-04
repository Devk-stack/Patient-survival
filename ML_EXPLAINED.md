# The statistics/ML part, in plain English

## Why not ordinary regression?
Some patients are still alive when the study ends. Their true survival time is unknown, only "at least this long". This is **censoring**. Ignoring it, or treating them as deaths, biases everything. Survival analysis handles it.

## Kaplan-Meier curve
Shows the share of patients still alive over time. Each death steps the curve down; censored patients quietly leave the at-risk group. The **median survival** is where the curve crosses 50%.

## Cox proportional hazards model
Estimates how each factor (age, sex, performance status, weight loss) changes the **hazard**, the instantaneous risk of death. A **hazard ratio** of 1.5 means 50% higher risk at any moment; 0.7 means 30% lower.

## How we sanity-check it
**Concordance index** (0.5 = random, 1.0 = perfect): of two patients, how often does the model correctly say who dies first? We report it with 5-fold cross-validation so it is not flattered by training data.

## Interview Q&A
**What is censoring?** Patients whose event has not happened by the end of follow-up.
**Hazard ratio vs risk ratio?** Hazard is a rate over time; risk is a cumulative probability.
**Proportional hazards assumption?** The effect of a factor is constant over time. We should test it before relying on the numbers.
**Limits?** 228 patients, one trial, observational associations, not causal proof.
