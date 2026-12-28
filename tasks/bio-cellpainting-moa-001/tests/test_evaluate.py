#!/usr/bin/env python3
"""Regression tests for bio-cellpainting-moa-001 verifier (TASK_DESIGN §4.3)."""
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


class TestBioCellpaintingVerifier(unittest.TestCase):
    def setUp(self) -> None:
        self.gt = json.loads(GT_JSON.read_text(encoding="utf-8"))

    def test_exact_oracle_passes(self) -> None:
        rc, reward, rep = run_verifier(json.dumps(self.gt))
        self.assertEqual(rc, 0)
        self.assertEqual(reward, 1)
        self.assertTrue(rep["passed"])

    def test_rejects_whitespace_colliding_top_level_key(self) -> None:
        # Regression test for adding " predictions ": {} alongside valid "predictions"
        payload = json.dumps({"predictions": self.gt["predictions"], " predictions ": {}})
        rc, reward, rep = run_verifier(payload)
        self.assertEqual(rc, 0)
        self.assertEqual(reward, 0)
        self.assertFalse(rep["valid_format"])
        self.assertIn("whitespace-colliding", rep["error"])

    def test_rejects_extra_top_level_field(self) -> None:
        payload = json.dumps({"predictions": self.gt["predictions"], "notes": "extra"})
        rc, reward, rep = run_verifier(payload)
        self.assertEqual(rc, 0)
        self.assertEqual(reward, 0)
        self.assertFalse(rep["valid_format"])

    def test_rejects_whitespace_colliding_query_key(self) -> None:
        preds = dict(self.gt["predictions"])
        preds[" q_01 "] = preds["q_01"]
        rc, reward, rep = run_verifier(json.dumps({"predictions": preds}))
        self.assertEqual(rc, 0)
        self.assertEqual(reward, 0)
        self.assertFalse(rep["valid_format"])

    def test_rejects_filename_alias_collision(self) -> None:
        preds = dict(self.gt["predictions"])
        preds["q_01.png"] = preds["q_01"]
        rc, reward, rep = run_verifier(json.dumps({"predictions": preds}))
        self.assertEqual(rc, 0)
        self.assertEqual(reward, 0)
        self.assertFalse(rep["valid_format"])

    def test_rejects_missing_and_malformed_inputs(self) -> None:
        for bad in (None, "", "{bad json", "[]"):
            rc, reward, rep = run_verifier(bad)
            self.assertEqual(rc, 0)
            self.assertEqual(reward, 0)
            self.assertFalse(rep["passed"])


if __name__ == "__main__":
    unittest.main()
