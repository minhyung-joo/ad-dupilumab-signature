import unittest

import pandas as pd

from study import GENES, component_ranks, differences, paired_samples


class StudyTests(unittest.TestCase):
    def setUp(self):
        self.meta = pd.DataFrame({
            "person": ["A", "B", "C", "B", "A"],
            "arm": ["Placebo", "Dupilumab", "Placebo", "Dupilumab", "Placebo"],
            "week": ["Week0"] * 5,
            "skin": ["NL", "LS", "NL", "NL", "LS"],
        }, index=["a0", "b1", "c0", "b0", "a1"])

    def test_pairs_by_person_and_direction(self):
        pairs = paired_samples(self.meta, ("Week0", "NL"), ("Week0", "LS"))
        scores = pd.Series([.1, .5, .9, .8, .6], index=self.meta.index)
        delta = differences(pairs, scores)
        self.assertEqual(len(delta), 2)
        self.assertAlmostEqual(delta.loc[("A", "Placebo")], .5)
        self.assertAlmostEqual(delta.loc[("B", "Dupilumab")], -.3)

    def test_duplicate_visit_rejected(self):
        duplicate = pd.concat([self.meta, self.meta.iloc[:1]])
        with self.assertRaises(ValueError):
            paired_samples(duplicate, ("Week0", "NL"), ("Week0", "LS"))

    def test_rank_all_genes_with_ties_within_biopsy(self):
        matrix = pd.DataFrame({"L": [1, 2, 2, 3, 4], "N": [6, 5, 4, 3, 2]},
                              index=GENES + ["OTHER"])
        result = component_ranks(matrix)
        self.assertEqual(result.loc["L"].tolist(), [.1, .4, .4, .7])
        self.assertAlmostEqual(result.loc["N", "ACTB"], .9)

    def test_missing_component_rejected(self):
        with self.assertRaises(KeyError):
            component_ranks(pd.DataFrame({"L": [1, 2, 3]}, index=GENES[:3]))


if __name__ == "__main__":
    unittest.main()
