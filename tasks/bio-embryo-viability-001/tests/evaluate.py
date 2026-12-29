#!/usr/bin/env python3
"""Deterministic binary verifier for bio-embryo-viability-001."""
import argparse
import json
import sys
from pathlib import Path

VALID_LABELS = {"blastocyst", "degenerate"}


def unique_object_fields(pairs):
    """Reject literal duplicate keys and keys that collide after whitespace trimming."""
    result = {}
    seen_stripped = {}
    for key, value in pairs:
        stripped = key.strip()
        if key in result or stripped in seen_stripped:
            raise ValueError(f"duplicate or whitespace-colliding JSON object key: {key!r}")
        result[key] = value
        seen_stripped[stripped] = key
    return result


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gt", required=True, type=Path)
    parser.add_argument("--pred", required=True, type=Path)
    parser.add_argument("--reward", required=True, type=Path)
    parser.add_argument("--report", required=True, type=Path)
    args = parser.parse_args()

    gt_data = json.loads(args.gt.read_text(encoding="utf-8"))
    gt_preds = dict(gt_data["predictions"])
    expected_keys = sorted(gt_preds.keys())

    report = {
        "task": "vle/bio-embryo-viability-001",
        "gt_predictions": gt_preds,
        "pred_predictions": None,
        "valid_format": False,
        "correct_count": 0,
        "total": len(expected_keys),
        "exact_match": False,
        "reward": 0.0,
        "error": None,
    }

    if not args.pred.exists():
        report["error"] = f"prediction file not found: {args.pred}"
    else:
        try:
            pred_data = json.loads(
                args.pred.read_text(encoding="utf-8"),
                object_pairs_hook=unique_object_fields,
            )
        except Exception as e:
            pred_data = None
            report["error"] = f"invalid JSON: {e}"

        if isinstance(pred_data, dict):
            top_keys = set(pred_data.keys())
            if top_keys != {"predictions"}:
                report["error"] = (
                    f"top-level JSON object must contain only the key 'predictions', got: {sorted(top_keys)}"
                )
            elif not isinstance(pred_data.get("predictions"), dict):
                report["error"] = "'predictions' must be a JSON object"
            else:
                raw_preds = pred_data["predictions"]
                if set(raw_preds.keys()) != set(expected_keys):
                    report["error"] = (
                        f"prediction keys must match {expected_keys} exactly, got: {sorted(raw_preds.keys())}"
                    )
                elif not all(isinstance(raw_preds[k], str) and raw_preds[k] in VALID_LABELS for k in expected_keys):
                    report["pred_predictions"] = {k: raw_preds.get(k) for k in expected_keys}
                    report["error"] = (
                        f"all keys {expected_keys} must have exact lowercase label 'blastocyst' or 'degenerate'"
                    )
                else:
                    pred_norm = {k: raw_preds[k] for k in expected_keys}
                    report["pred_predictions"] = pred_norm
                    report["valid_format"] = True
                    correct = sum(1 for k in expected_keys if pred_norm[k] == gt_preds[k])
                    reward = round(correct / len(expected_keys), 6)
                    report["correct_count"] = correct
                    report["exact_match"] = (correct == len(expected_keys))
                    report["reward"] = reward
        elif report["error"] is None:
            report["error"] = "JSON must be an object containing a 'predictions' object"

    # VLE_BINARY_PASS_GATE
    report["continuous_score"] = report["reward"]
    report["passed"] = bool(report.get("valid_format") and report.get("exact_match"))
    report["reward"] = 1 if report["passed"] else 0

    args.reward.parent.mkdir(parents=True, exist_ok=True)
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.reward.write_text(f"{report['reward']}\n", encoding="utf-8")
    args.report.write_text(json.dumps(report, ensure_ascii=True, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, ensure_ascii=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
