# Four weeks of hands-on work

Start with one question you can answer without software. If two people both improve, but one was on placebo, what can their before-and-after changes tell you about the drug?

## Week 1 · Rebuild one score

Read [Mu et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC13840739/) through Figure 3. Write three sentences in your own words covering what the authors observed, what they wanted to test next and what the trial can answer. Sketch the path from IL-4 and IL-13 signaling to a change in a mixed skin biopsy. Mark where the four genes are measured and which arrows remain hypothetical.

Work this example by hand before looking at [the test](../tests/test_study.py). A biopsy has expression values 1, 2, 2, 3 and 4 for ACTB, GYS1, SLC7A11, MYH9 and an unrelated gene, respectively. Rank all five with average ties. Apply the formula in the README and average only the first four. You should get **0.40**. What happens if you rank only the four genes in the score? Explain why that would destroy the ability to detect a difference.

Run the baseline analysis. Inspect the CSV and write one paragraph explaining why ACTB and SLC7A11 can contribute very differently despite equal weights.

## Week 2 · Audit the trial

Start a file called `week4.py`. This first step reads metadata only.

```python
from fetch import fetch
from study import metadata, paired_samples

fetch()
meta = metadata()
pairs = paired_samples(meta, ("Week0", "LS"), ("Week4", "LS"))
print(pairs.groupby(level="arm").size())
```

Run `uv run --locked python week4.py`. Independently confirm the counts using sets of participant IDs at each visit. Why can the week 4 analysis include 43 people when the baseline comparison included 42? Write a test using shuffled rows and a missing visit. Summarize who is missing follow-up using baseline EASI. Read the [protocol](protocol.md) and commit your prediction and decisions before examining the week 4 values.

## Week 3 · Implement the main comparison

Use [study.py](../study.py) to select the paired sample IDs, calculate component ranks, average the four genes per sample, and compute differences. Draw the changes for each arm. Write your own function to estimate the treatment contrast and resample participants. Test it first on two fake groups with changes of −0.03 and −0.01 on treatment and +0.01 and −0.01 on placebo. The answer should be **−2 percentile points**. Swapping the arm labels should reverse the sign.

Save a figure, an aggregate results table and a short interpretation. Keep participant identifiers and individual-level worksheets local in `data/`.

## Week 4 · Challenge the explanation

Run the planned checks for SLC7A11, CCL26 and influential participants. Write up the primary estimate first even if a secondary result looks more interesting. Include one alternative explanation, one limitation from missing data and one improvement for a future experiment. Update the README and distinguish your analysis from the starter code.

Practice a 90-second explanation without looking at the code.

- What did the 2026 paper leave unresolved?
- Why pair biopsies, then compare changes across arms?
- What is a percentile point here, and how does it differ from a fold change?
- Why could an immune marker fall while the four-gene score stays flat?
- What evidence would change your interpretation?

A finished first project consists of a reproducible comparison, a clear figure, an uncertainty interval and an explanation you can defend. The external RNA-seq analysis can follow as a second milestone.
