import tempfile
from pathlib import Path
import unittest
from unittest.mock import patch

import pandas as pd

from interval_coverage import run, study
from kinetics import load_data


class CoverageTests(unittest.TestCase):
    def test_coverage_uses_completed_runs_and_counts_open_ends(self):
        frame, _ = load_data()
        frame = frame[frame.state == "treated"]
        bounds = {"approximate_95_percent_lower": None, "approximate_95_percent_upper": 0.1}
        outcomes = [(None, bounds), RuntimeError("failed fit")] * 2
        with patch("interval_coverage.profile_curve", side_effect=outcomes):
            table = study(frame, repeats=2, seed=43)
        self.assertEqual(table.completed.tolist(), [1, 1])
        self.assertEqual(table.open_intervals.tolist(), [1, 1])
        self.assertEqual(table.failed.tolist(), [1, 1])
        self.assertEqual(table.coverage.tolist(), [1.0, 1.0])

    def test_no_successful_fits_leave_coverage_undefined(self):
        frame, _ = load_data()
        with patch("interval_coverage.fit_curve", side_effect=ValueError("no fit")):
            table = study(frame, repeats=2, seed=43)
        self.assertTrue((table.failed == 2).all())
        self.assertTrue(table[["coverage", "mc_lower", "mc_upper"]].isna().all().all())

    def test_existing_report_is_preserved(self):
        with tempfile.TemporaryDirectory() as temp:
            out = Path(temp)
            report = out / "coverage.csv"
            report.write_text("existing data", encoding="utf-8")
            with self.assertRaises(FileExistsError):
                run(out, repeats=1)
            self.assertEqual(report.read_text(encoding="utf-8"), "existing data")

    def test_study_is_seeded_and_accounts_for_every_repeat(self):
        frame, _ = load_data()
        table = study(frame, repeats=2, seed=43)
        pd.testing.assert_frame_equal(table, study(frame, repeats=2, seed=43))
        self.assertEqual(len(table), 4)
        self.assertTrue((table.completed + table.failed == table.repeats).all())
        self.assertTrue((table.coverage == table.covered / table.completed).all())
        self.assertTrue((table.open_intervals <= table.completed).all())
