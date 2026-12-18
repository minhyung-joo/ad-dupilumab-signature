# Week 4 analysis plan

**Status** — Proposed before scoring follow-up samples. This document is a plan in version control. No formal preregistration is claimed. Record subsequent changes and their rationale in the commit history.

## Primary question

In participants with paired lesional biopsies, is the mean change in Published-4 more negative in the dupilumab arm than in the placebo arm?

Use [GSE130588](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE130588) and the exact scoring rule in the [baseline analysis](../README.md#how-the-score-works). Take all participants with a known randomized arm and one lesional biopsy at both week 0 and week 4. Do not require a nonlesional sample. Expect 23 dupilumab and 20 placebo pairs before expression checks. Stop to investigate any mismatch in accessions, duplicate visits, missing genes or nonfinite values. Keep a record of exclusions and do not impute missing biopsies.

The [original trial](https://pubmed.ncbi.nlm.nih.gov/30194992/) reported 54 randomized people. The public matrix includes 51 eligible baseline lesions and 43 complete pairs. Tabulate baseline Eczema Area and Severity Index (EASI) and baseline score by arm and follow-up availability. Missing visits may depend on disease severity. The estimate applies directly to observed pairs and may differ from the effect in everyone randomized.

## One primary estimate

For each person, subtract baseline lesional score from week 4 lesional score. Compute

```text
100 × (mean change on dupilumab − mean change on placebo)
```

Report this in percentile points, alongside each arm's mean change, number of people and a plot of individual changes. Make a two-sided 95% percentile bootstrap interval using 10,000 draws with seed 2026. On each draw, resample people with replacement separately within each arm at the original arm sizes. Keep a person's two visits together. These are approximate intervals in small samples.

- A negative estimate favors a larger relative decline on dupilumab. Check whether the treated arm actually fell. A smaller rise also gives a negative contrast.
- An interval spanning zero leaves the direction uncertain. Describe the range of plausible effects.
- An interval wholly above zero runs counter to the proposed direction. Report it using the same analysis.

## Interpretation checks

1. Repeat after omitting SLC7A11 from the average. Retain it in the ranking background. Report the change in the estimate and the four individual gene contrasts. A gene already ranked near the top has little room to rise.
2. Compare the change in **CCL26** on the original processed array scale between arms. This type 2 inflammation marker was reported to decline during treatment in the original trial. If CCL26 falls while the rank score barely moves, consider whether a broad lesion score tracks this immune response. Report the units separately.
3. Calculate the primary contrast after omitting each participant in turn. Report its range. A result that depends heavily on one person warrants caution.

These checks are exploratory. Keep the full four-gene result primary regardless of the checks. Whole-skin RNA mixes cell populations. A shift in percentile rank can also arise when other genes change. Neither the rank score nor a single chemokine directly measures immune cell counts or pathway activity.

## Optional extension in another cohort

[TREATgermany, GSE157194](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE157194) provides RNA-seq counts. Its labels support 54 paired lesional and nonlesional baseline samples from 54 people (108 biopsies), plus 21 participants with lesional samples before and after three months on dupilumab. Match by patient ID, visit and therapy. Exclude cyclosporine from the dupilumab series. Confirm IDs and panel coverage before scoring.

| Gene | Ensembl ID in the count matrix |
|---|---|
| ACTB | ENSG00000075624 |
| GYS1 | ENSG00000104812 |
| SLC7A11 | ENSG00000151012 |
| MYH9 | ENSG00000100345 |

Before opening the count values, choose and document the ranking background and how to handle zero-count ties. Report the baseline lesion contrast and the treated change separately. This is a different platform, a later visit and an observational cohort without placebo. Compare directions only. Do not pool with the randomized comparison.
