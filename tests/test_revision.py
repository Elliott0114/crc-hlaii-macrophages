"""Small regression tests for paired support, tied pathology and non-self neighbours."""

import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from src.revision.clinical import trial_estimate
from src.revision.replay import state_estimates
from src.revision.spatial import nearest, disjoint


class RevisionTests(unittest.TestCase):
    def test_states_use_the_same_people_and_cells_for_the_paired_difference(self):
        values = pd.DataFrame(
            {
                "source": "GSE302903",
                "population": "strict_macrophage",
                "target": "inflammatory",
                "endpoint": "HLAII",
                "study_id": "example",
                "donor_id": ["a", "b", "c"],
                "n_cells_A": [45, 45, 45],
                "n_cells_BC": [0, 20, 40],
                "n_states": [0, 1, 2],
                "A": [0.7, -0.2, -0.1],
                "B": [np.nan, -0.2, -0.3],
                "C": [np.nan, -0.2, -0.4],
            }
        )
        listed = pd.DataFrame(
            {"donor_id": ["a", "b", "c"], "in_source_clinical_table": [False, True, True]}
        )
        with TemporaryDirectory() as name:
            out = Path(name)
            state_estimates(values, listed, out)
            stages = pd.read_csv(out / "state_four_stages.csv")
            differences = pd.read_csv(out / "state_paired_differences.csv")
        subset = stages.query(
            "analysis_set == 'clinical_table_listed' and support == 'multiple_supported'"
        ).set_index("stage")
        self.assertEqual(subset.loc["all_eligible_A", "patients"], 2)
        self.assertEqual(subset.loc["common_A", "cells"], 45)
        self.assertEqual(subset.loc["common_B", "cells"], 40)
        self.assertEqual(subset.loc["common_C", "cells"], 40)
        delta = differences.query("analysis_set == 'GEO_all' and support == 'multiple_supported'").iloc[
            0
        ]
        self.assertEqual(delta.patients, 1)
        self.assertAlmostEqual(delta.C_minus_B, -0.1)
        self.assertTrue(pd.isna(delta.lo) and pd.isna(delta.hi))

    def test_tied_pathology_uses_distinct_response_assignments(self):
        cases = pd.DataFrame(
            {"change": [1.0, 2.0, 3.0, 4.0], "regression": [100.0, 100.0, 100.0, 90.0]}
        )
        result = trial_estimate(cases, "change")
        self.assertAlmostEqual(result["rho"], -3 / math.sqrt(15))
        self.assertEqual(result["unique_permutations"], 4)
        self.assertEqual(result["exact_two_sided_p"], 0.5)
        self.assertLess(result["bootstrap_estimable"], result["bootstrap_draws"])

    def test_neighbours_exclude_self_and_disjoint_draws_share_no_cells(self):
        xy = np.column_stack((np.arange(16, dtype=float), np.zeros(16)))
        xy[1] = xy[0]
        neighbours = nearest(cKDTree(xy), xy, query_size=5, count=3)
        for center, adjacent in enumerate(neighbours):
            self.assertNotIn(center, adjacent)
        self.assertIn(1, neighbours[0])
        self.assertIn(0, neighbours[1])
        centers = disjoint(np.arange(len(xy)), neighbours, seed=3)
        covered = np.column_stack((centers, neighbours[centers])).ravel()
        self.assertGreater(len(centers), 1)
        self.assertEqual(len(covered), len(np.unique(covered)))


if __name__ == "__main__":
    unittest.main()
