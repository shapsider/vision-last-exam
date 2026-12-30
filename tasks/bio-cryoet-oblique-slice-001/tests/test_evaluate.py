#!/usr/bin/env python3
"""Regression tests for bio-cryoet-oblique-slice-001 verifier (TASK_DESIGN §4.3)."""
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

TESTS_DIR = Path(__file__).resolve().parent
EVAL_PY = TESTS_DIR / "evaluate.py"
GT_JSON = TESTS_DIR / "gt.json"


def run_verifier(payload: str | None) -> tuple[int, int, dict]:
    with tempfile.TemporaryDirectory() as td:
        tdp = Path(td)
        pred = tdp / "answer.json"
        if payload is not None:
            pred.write_text(payload, encoding="utf-8")
        rew = tdp / "reward.txt"
        rep = tdp / "report.json"
        res = subprocess.run(
            [sys.executable, str(EVAL_PY), "--gt", str(GT_JSON), "--pred", str(pred), "--reward", str(rew), "--report", str(rep)],
            capture_output=True,
            text=True,
            check=False,
        )
        return res.returncode, int(rew.read_text(encoding="utf-8").strip()), json.loads(rep.read_text(encoding="utf-8"))


class TestCryoetObliqueVerifier(unittest.TestCase):
    def setUp(self) -> None:
        self.gt = json.loads(GT_JSON.read_text(encoding="utf-8"))
        self.preds = self.gt["predictions"]
        self.min_req = int(self.gt["min_matched_slices"])
        self.total = len(self.preds)

    def test_exact_oracle_passes(self) -> None:
        rc, rw, rep = run_verifier(json.dumps({"predictions": self.preds}))
        self.assertEqual(rc, 0)
        self.assertEqual(rw, 1)
        self.assertEqual(rep["matched_slices"], self.total)

    def test_threshold_10_of_12_and_inclusive_tolerances(self) -> None:
        p = json.loads(json.dumps(self.preds))
        keys = sorted(p.keys())
        # Inclusive +8.0 voxel center shift & +0.045 envelope shift (keeping cyto+env <= 1.0)
        k0 = keys[0]
        p[k0]["center_xyz"][0] += 8.0 if p[k0]["center_xyz"][0] + 8.0 <= 351.0 else -8.0
        p[k0]["envelope_fraction"] = round(p[k0]["envelope_fraction"] - 0.045, 6)
        # Corrupt 2 slices -> 10 / 12 passes!
        for k in keys[1:3]:
            p[k]["tomogram_id"] = "T01" if p[k]["tomogram_id"] != "T01" else "T02"
        rc, rw, rep = run_verifier(json.dumps({"predictions": p}))
        self.assertEqual(rc, 0)
        self.assertEqual(rw, 1)
        self.assertEqual(rep["matched_slices"], 10)

        # Corrupt 3rd slice -> 9 / 12 fails!
        p[keys[3]]["tomogram_id"] = "T01" if p[keys[3]]["tomogram_id"] != "T01" else "T02"
        rc2, rw2, rep2 = run_verifier(json.dumps({"predictions": p}))
        self.assertEqual(rc2, 0)
        self.assertEqual(rw2, 0)
        self.assertEqual(rep2["matched_slices"], 9)

    def test_extreme_float_1e308_and_sum_over_one_no_overflow(self) -> None:
        p_big = json.loads(json.dumps(self.preds))
        p_big["S01"]["center_xyz"] = [1e308, 0.0, 0.0]
        rc, rw, _ = run_verifier(json.dumps({"predictions": p_big}))
        self.assertEqual(rc, 0)
        self.assertEqual(rw, 0)

        p_u = json.loads(json.dumps(self.preds))
        for k in ("S01", "S02", "S03"):
            p_u[k]["u_vec"] = [1e308, 0.0, 0.0]
        rc2, rw2, rep2 = run_verifier(json.dumps({"predictions": p_u}))
        self.assertEqual(rc2, 0)
        self.assertEqual(rw2, 0)
        self.assertFalse(rep2["per_slice"]["S01"]["passed"])

        p_sum = json.loads(json.dumps(self.preds))
        p_sum["S01"]["cytoplasm_fraction"] = 0.70
        p_sum["S01"]["envelope_fraction"] = 0.40
        rc3, rw3, _ = run_verifier(json.dumps({"predictions": p_sum}))
        self.assertEqual(rc3, 0)
        self.assertEqual(rw3, 0)

    def test_malformed_duplicate_whitespace_and_nan(self) -> None:
        self.assertEqual(run_verifier(json.dumps({"predictions": self.preds, " predictions ": {}}))[1], 0)
        raw_nan = json.dumps({"predictions": self.preds}).replace(str(self.preds["S01"]["scale"]), "NaN", 1)
        self.assertEqual(run_verifier(raw_nan)[1], 0)
        for bad in (None, "", "{bad", "[]"):
            self.assertEqual(run_verifier(bad)[1], 0)


if __name__ == "__main__":
    unittest.main()
