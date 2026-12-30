#!/usr/bin/env python3
"""Deterministic binary verifier for med-cerebral-mra-routing-001."""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

ANCHOR_COUNTS = {"S1": 84, "S2": 106, "S3": 87, "S4": 71}
VALID_ANCHORS = {
    sid: {f"A{i:02d}" for i in range(1, cnt + 1)}
    for sid, cnt in ANCHOR_COUNTS.items()
}
REQ_ITEM_KEYS = {"stem_a", "stem_b", "bif_xyz"}
EPS = 1e-9


def unique_object_fields(pairs):
    result = {}
    seen_stripped = {}
    for key, value in pairs:
        stripped = key.strip()
        if key in result or stripped in seen_stripped:
            raise ValueError(f"duplicate or whitespace-colliding JSON object key: {key!r}")
        result[key] = value
        seen_stripped[stripped] = key
    return result


def reject_non_finite(val: str):
    raise ValueError(f"non-finite JSON constant not allowed: {val}")


def is_num(x) -> bool:
    if not isinstance(x, (int, float)) or isinstance(x, bool):
        return False
    try:
        return math.isfinite(float(x))
    except (OverflowError, ValueError):
        return False


def safe_round(val: float, ndigits: int) -> float:
    if not math.isfinite(val) or abs(val) > 1e100:
        return 1e100
    return round(val, ndigits)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gt", required=True, type=Path)
    parser.add_argument("--pred", required=True, type=Path)
    parser.add_argument("--reward", required=True, type=Path)
    parser.add_argument("--report", required=True, type=Path)
    args = parser.parse_args()

    gt_blob = json.loads(args.gt.read_text(encoding="utf-8"))
    gt_preds = gt_blob["predictions"]
    min_matched = int(gt_blob["min_matched_pairs"])
    bif_tol_mm = float(gt_blob["bif_xyz_tol_mm"])
    sp_by_scan = gt_blob["voxel_spacing_by_scan"]
    expected_keys = sorted(gt_preds.keys())

    report = {
        "task": "vle/med-cerebral-mra-routing-001",
        "valid_format": False,
        "matched_pairs": 0,
        "both_stems_correct_count": 0,
        "sister_bif_within_tol_count": 0,
        "separate_stem_correct_count": 0,
        "min_matched_required": min_matched,
        "total": len(expected_keys),
        "per_pair": {},
        "reward": 0,
        "continuous_score": 0.0,
        "passed": False,
        "error": None,
    }

    if not args.pred.exists():
        report["error"] = f"prediction file not found: {args.pred}"
    else:
        try:
            pred_data = json.loads(
                args.pred.read_text(encoding="utf-8"),
                object_pairs_hook=unique_object_fields,
                parse_constant=reject_non_finite,
            )
        except Exception as exc:
            pred_data = None
            report["error"] = f"invalid JSON: {exc}"

        if isinstance(pred_data, dict):
            if set(pred_data.keys()) != {"predictions"}:
                report["error"] = f"top-level JSON must contain only 'predictions', got: {sorted(pred_data.keys())}"
            elif not isinstance(pred_data.get("predictions"), dict):
                report["error"] = "'predictions' must be a JSON object"
            else:
                raw = pred_data["predictions"]
                if set(raw.keys()) != set(expected_keys):
                    report["error"] = f"prediction keys must match all {len(expected_keys)} query pair IDs exactly"
                else:
                    fmt_err = None
                    for k in expected_keys:
                        sid = k.split("_", 1)[0]
                        it = raw[k]
                        if not isinstance(it, dict) or set(it.keys()) != REQ_ITEM_KEYS:
                            fmt_err = f"{k}: must contain exact keys {sorted(REQ_ITEM_KEYS)}"
                            break
                        sa, sb, bxyz = it["stem_a"], it["stem_b"], it["bif_xyz"]
                        if not (isinstance(sa, str) and sa in VALID_ANCHORS[sid]):
                            fmt_err = f"{k}: invalid stem_a {sa!r} for scan {sid}"
                            break
                        if not (isinstance(sb, str) and sb in VALID_ANCHORS[sid]):
                            fmt_err = f"{k}: invalid stem_b {sb!r} for scan {sid}"
                            break
                        if sa == sb:
                            if not (isinstance(bxyz, list) and len(bxyz) == 3 and all(is_num(v) for v in bxyz)):
                                fmt_err = f"{k}: when stem_a == stem_b, bif_xyz must be a 3-element list of finite numbers"
                                break
                            bx, by, bz = float(bxyz[0]), float(bxyz[1]), float(bxyz[2])
                            if not (-EPS <= bx <= 319.0 + EPS and -EPS <= by <= 319.0 + EPS and -EPS <= bz <= 91.0 + EPS):
                                fmt_err = f"{k}: bif_xyz coordinates must lie within [0, 319] x [0, 319] x [0, 91]"
                                break
                        else:
                            if bxyz is not None:
                                fmt_err = f"{k}: when stem_a != stem_b, bif_xyz must be null"
                                break

                    if fmt_err is not None:
                        report["error"] = fmt_err
                    else:
                        try:
                            report["valid_format"] = True
                            matched, st_cnt, sis_cnt, sep_cnt = 0, 0, 0, 0
                            for k in expected_keys:
                                sid = k.split("_", 1)[0]
                                dx, dy, dz = [float(v) for v in sp_by_scan[sid]]
                                p = raw[k]
                                g = gt_preds[k]
                                stems_ok = (p["stem_a"] == g["stem_a"]) and (p["stem_b"] == g["stem_b"])
                                st_cnt += int(stems_ok)
                                if g["bif_xyz"] is None:
                                    pair_ok = stems_ok and (p["bif_xyz"] is None)
                                    sep_cnt += int(pair_ok)
                                    bif_err_mm = None
                                else:
                                    if p["bif_xyz"] is not None:
                                        px, py, pz = float(p["bif_xyz"][0]), float(p["bif_xyz"][1]), float(p["bif_xyz"][2])
                                        gx, gy, gz = float(g["bif_xyz"][0]), float(g["bif_xyz"][1]), float(g["bif_xyz"][2])
                                        bif_err_mm = math.hypot((px - gx) * dx, (py - gy) * dy, (pz - gz) * dz)
                                        bif_ok = bif_err_mm <= bif_tol_mm + EPS
                                    else:
                                        bif_err_mm = None
                                        bif_ok = False
                                    pair_ok = stems_ok and bif_ok
                                    sis_cnt += int(pair_ok)
                                matched += int(pair_ok)
                                report["per_pair"][k] = {
                                    "passed": pair_ok,
                                    "stems_ok": stems_ok,
                                    "bif_err_mm": safe_round(bif_err_mm, 4) if bif_err_mm is not None else None,
                                }
                            report["matched_pairs"] = matched
                            report["both_stems_correct_count"] = st_cnt
                            report["sister_bif_within_tol_count"] = sis_cnt
                            report["separate_stem_correct_count"] = sep_cnt
                            report["continuous_score"] = round(matched / len(expected_keys), 6)
                            report["passed"] = matched >= min_matched
                            report["reward"] = 1 if report["passed"] else 0
                        except (ArithmeticError, ValueError) as exc:
                            report["valid_format"] = False
                            report["passed"] = False
                            report["reward"] = 0
                            report["error"] = f"numeric error: {exc}"
        elif report["error"] is None:
            report["error"] = "JSON root must be an object"

    args.reward.parent.mkdir(parents=True, exist_ok=True)
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.reward.write_text(f"{report['reward']}\n", encoding="utf-8")
    args.report.write_text(json.dumps(report, ensure_ascii=True, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, ensure_ascii=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
