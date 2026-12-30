#!/usr/bin/env python3
"""Regression tests for med-cerebral-mra-routing-001 verifier (TASK_DESIGN §4.3)."""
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


class TestCerebralMraBifurcationVerifier(unittest.TestCase):
    def setUp(self) -> None:
        self.gt = json.loads(GT_JSON.read_text(encoding="utf-8"))
        self.preds = self.gt["predictions"]
        self.min_req = int(self.gt["min_matched_pairs"])
        self.total = len(self.preds)

    def test_exact_oracle_passes(self) -> None:
        rc, rw, rep = run_verifier(json.dumps({"predictions": self.preds}))
        self.assertEqual(rc, 0)
        self.assertEqual(rw, 1)
        self.assertEqual(rep["matched_pairs"], self.total)

    def test_threshold_boundary_and_inclusive_4p5mm_tolerance(self) -> None:
        p = json.loads(json.dumps(self.preds))
        sis_keys = [k for k, v in sorted(p.items()) if v["bif_xyz"] is not None]
        ks = sis_keys[0]
        dz = float(self.gt["voxel_spacing_by_scan"][ks.split("_", 1)[0]][2])
        delta_z = 4.5 / dz  # exact 4.5 mm along z -> inclusive boundary passes!
        if p[ks]["bif_xyz"][2] + delta_z <= 91.0:
            p[ks]["bif_xyz"][2] += delta_z
        else:
            p[ks]["bif_xyz"][2] -= delta_z

        # Corrupt (total - min_req) other keys -> exact pass threshold (34 / 42)!
        other_keys = [k for k in sorted(p.keys()) if k != ks]
        n_corrupt_ok = self.total - self.min_req
        for k in other_keys[:n_corrupt_ok]:
            p[k] = {"stem_a": "A01", "stem_b": "A02", "bif_xyz": None} if p[k]["stem_a"] == p[k]["stem_b"] else {"stem_a": "A01", "stem_b": "A01", "bif_xyz": [160.0, 160.0, 40.0]}
        rc, rw, rep = run_verifier(json.dumps({"predictions": p}))
        self.assertEqual(rc, 0)
        self.assertEqual(rw, 1)
        self.assertEqual(rep["matched_pairs"], self.min_req)

        # Corrupt 1 more key -> (min_req - 1) / total -> fails (reward = 0)!
        kn = other_keys[n_corrupt_ok]
        p[kn] = {"stem_a": "A01", "stem_b": "A02", "bif_xyz": None} if p[kn]["stem_a"] == p[kn]["stem_b"] else {"stem_a": "A01", "stem_b": "A01", "bif_xyz": [160.0, 160.0, 40.0]}
        rc2, rw2, rep2 = run_verifier(json.dumps({"predictions": p}))
        self.assertEqual(rc2, 0)
        self.assertEqual(rw2, 0)
        self.assertEqual(rep2["matched_pairs"], self.min_req - 1)

    def test_consistency_rule_between_stems_and_bif_xyz(self) -> None:
        p1 = json.loads(json.dumps(self.preds))
        k0 = sorted(p1.keys())[0]
        p1[k0] = {"stem_a": "A01", "stem_b": "A01", "bif_xyz": None}
        rc, rw, rep = run_verifier(json.dumps({"predictions": p1}))
        self.assertEqual(rc, 0)
        self.assertEqual(rw, 0)
        self.assertFalse(rep["valid_format"])

        p2 = json.loads(json.dumps(self.preds))
        p2[k0] = {"stem_a": "A01", "stem_b": "A02", "bif_xyz": [100.0, 100.0, 30.0]}
        rc2, rw2, rep2 = run_verifier(json.dumps({"predictions": p2}))
        self.assertEqual(rc2, 0)
        self.assertEqual(rw2, 0)
        self.assertFalse(rep2["valid_format"])

    def test_rejects_duplicate_whitespace_extra_nan_and_extreme_float_1e308(self) -> None:
        self.assertEqual(run_verifier(json.dumps({"predictions": self.preds, " predictions ": {}}))[1], 0)
        self.assertEqual(run_verifier(json.dumps({"predictions": self.preds, "extra": 1}))[1], 0)
        sis_k = [k for k, v in sorted(self.preds.items()) if v["bif_xyz"] is not None][0]
        p_big = json.loads(json.dumps(self.preds))
        p_big[sis_k]["bif_xyz"] = [1e308, 0.0, 0.0]
        rc, rw, _ = run_verifier(json.dumps({"predictions": p_big}))
        self.assertEqual(rc, 0)
        self.assertEqual(rw, 0)
        raw_nan = json.dumps({"predictions": self.preds}).replace(str(self.preds[sis_k]["bif_xyz"][0]), "NaN", 1)
        self.assertEqual(run_verifier(raw_nan)[1], 0)
        huge_int = json.dumps({"predictions": self.preds}).replace(str(self.preds[sis_k]["bif_xyz"][0]), "9" * 5000, 1)
        self.assertEqual(run_verifier(huge_int)[1], 0)
        for bad in (None, "", "{bad", "[]"):
            self.assertEqual(run_verifier(bad)[1], 0)


if __name__ == "__main__":
    unittest.main()
