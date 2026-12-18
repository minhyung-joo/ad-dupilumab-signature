# Does a four-gene eczema score fall after IL-4 and IL-13 blockade?

**A paired skin transcriptomics study in atopic dermatitis (AD)** · Baseline analysis complete · Week 4 analysis planned

A score that distinguishes an eczema lesion from nearby unaffected-looking skin might also change when inflammation improves. Does the score fall more over four weeks in people assigned to dupilumab than in people assigned to placebo?

[Mu, Jin and Jin (2026)](https://pmc.ncbi.nlm.nih.gov/articles/PMC13840739/) reported higher scores in lesions across several inflammatory skin diseases and called for testing in treated populations. The [GSE130588 randomized trial](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE130588) offers a way to test that idea. Dupilumab blocks signaling by IL-4 and IL-13, two cytokines involved in type 2 inflammation. A change after treatment could reflect differences in which cells are present, what those cells express, or both.

[Evidence and study rationale](docs/evidence.md) · [Week 4 protocol](docs/protocol.md) · [Hands-on guide](docs/guide.md)

## First check — can we recover the baseline pattern?

![Ordered differences in four-gene score between lesional and nonlesional skin at baseline. Eleven are negative and 31 are positive.](results/baseline.png)

Among 42 people with both skin samples, the median lesion-minus-nonlesion difference was **+2.00 percentile points** (95% bootstrap interval +0.92 to +2.60). Mu and colleagues reported +2.16 points in these same pairs. The ranking background here includes 20,848 genes measured on this platform. Their analysis used 18,002 genes shared across arrays. The direction agrees, with some uncertainty about how much preprocessing accounts for the numerical difference.

Dropping SLC7A11 left a median difference of +1.71 points. The same check matters at week 4 because a single gene can dominate a score even when each gene gets equal weight. These baseline observations alone say nothing about the effect of treatment.

| Comparison | Dupilumab | Placebo | Total |
|---|---:|---:|---:|
| Baseline lesion available | 26 | 25 | 51 |
| Baseline lesion and nonlesional skin | 22 | 20 | 42 |
| Lesion at baseline and week 4 | 23 | 20 | 43 |

The paired groups overlap. The last row comes from sample labels only. The baseline script selects only pretreatment expression columns.

## Reproduce the baseline

Install [uv](https://docs.astral.sh/uv/), then run the following from the repository root.

```sh
uv sync --locked --python 3.12
uv run --locked python -m unittest discover -s tests -v
uv run --locked python baseline.py
```

The first analysis run downloads about 48 MB of processed GEO data into the ignored `data/` directory. [fetch.py](fetch.py) checks SHA-256 hashes. The analysis regenerates the [figure](results/baseline.png), [eligibility counts](results/eligibility.csv) and [score estimates](results/baseline.csv). CSV values are fractions. Multiply by 100 to read percentile points.

## How the score works

1. Match samples by participant and treatment arm using GEO labels. Keep one biopsy of each required type. Reject duplicate visits.
2. Use the processed microarray intensities. Map probes with [GPL570](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570), exclude AFFX controls, blank and multi-symbol mappings, and take the median across probes per gene and biopsy.
3. Rank all mapped genes from lowest to highest within each biopsy. Assign ties the average rank. Convert each rank to `(rank − 0.5) / number of genes`.
4. Average the ranks of **ACTB, GYS1, SLC7A11 and MYH9** after conversion. Subtract each person's nonlesional score from their lesion score. Summarize the median across people and resample whole pairs 10,000 times for a percentile interval with seed 2026.

The score measures relative expression in a mixed tissue sample. These data cannot establish a cell-death mechanism, diagnostic specificity, or individual clinical benefit.

## Project status

The initial code, baseline benchmark and study plan were prepared with AI assistance. The primary longitudinal analysis and interpretation remain open. See the [guide](docs/guide.md) for the first independent analysis task.
