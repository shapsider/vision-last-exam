#!/usr/bin/env python3
"""Deterministic binary verifier for bio-cellpainting-moa-001."""
import argparse
import json
import sys
from pathlib import Path

VALID_GROUPS = {"A", "B", "C", "D", "E", "F"}


def normalize_group(raw) -> str:
    if not isinstance(raw, str):
        return ""
    s = raw.strip().upper()
    if s.startswith("GROUP "):
        s = s[6:].strip()
    if s.startswith("GROUP_"):
        s = s[6:].strip()
    return s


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
    gt_preds = {k: normalize_group(v) for k, v in gt_data["predictions"].items()}
    expected_keys = sorted(gt_preds.keys())

    report = {
        "task": "vle/bio-cellpainting-moa-001",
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
                norm_map = {}
                dup_norm = False
                extra_keys = []
                for rk, rv in raw_preds.items():
                    if not isinstance(rk, str):
                        extra_keys.append(repr(rk))
                        continue
                    nk = rk.strip()
                    if nk.endswith(".png"):
                        nk = nk[:-4]
                    if nk not in gt_preds:
                        extra_keys.append(rk)
                    elif nk in norm_map:
                        dup_norm = True
                    else:
                        norm_map[nk] = normalize_group(rv)

                if extra_keys:
                    report["error"] = f"unexpected extra keys in predictions: {extra_keys}"
                elif dup_norm:
                    report["error"] = "duplicate or aliased query keys in predictions"
                else:
                    pred_norm = {k: norm_map.get(k, "") for k in expected_keys}
                    report["pred_predictions"] = pred_norm
                    if all(pred_norm[k] in VALID_GROUPS for k in expected_keys):
                        report["valid_format"] = True
                        correct = sum(1 for k in expected_keys if pred_norm[k] == gt_preds[k])
                        reward = round(correct / len(expected_keys), 6)
                        report["correct_count"] = correct
                        report["exact_match"] = (correct == len(expected_keys))
                        report["reward"] = reward
                    else:
                        report["error"] = (
                            f"all keys {expected_keys} must each have one valid group label A-F, got: {pred_norm}"
                        )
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
