#!/usr/bin/env python3
"""Deterministic binary verifier for bio-cryoet-oblique-slice-001."""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

VALID_TOMOS = {f"T{i:02d}" for i in range(1, 7)}
REQ_KEYS = {
    "tomogram_id",
    "center_xyz",
    "u_vec",
    "v_vec",
    "scale",
    "cytoplasm_fraction",
    "envelope_fraction",
}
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


def vec3_norm(v: list[float]) -> float:
    return math.hypot(v[0], v[1], v[2])


def safe_round(val: float, ndigits: int) -> float:
    if not math.isfinite(val) or abs(val) > 1e100:
        return 1e100
    return round(val, ndigits)


def vec3_dot(a: list[float], b: list[float]) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gt", required=True, type=Path)
    parser.add_argument("--pred", required=True, type=Path)
    parser.add_argument("--reward", required=True, type=Path)
    parser.add_argument("--report", required=True, type=Path)
    args = parser.parse_args()

    gt_blob = json.loads(args.gt.read_text(encoding="utf-8"))
    gt_preds = gt_blob["predictions"]
    min_matched = int(gt_blob["min_matched_slices"])
    center_tol = float(gt_blob["center_tol_vox"])
    angle_tol = float(gt_blob["angle_tol_deg"])
    scale_tol = float(gt_blob["scale_tol"])
    cyto_tol = float(gt_blob["cytoplasm_tol"])
    env_tol = float(gt_blob["envelope_tol"])
    expected_keys = sorted(gt_preds.keys())

    report = {
        "task": "vle/bio-cryoet-oblique-slice-001",
        "valid_format": False,
        "matched_slices": 0,
        "tomogram_correct_count": 0,
        "pose_correct_count": 0,
        "morphometry_both_correct_count": 0,
        "min_matched_required": min_matched,
        "total": len(expected_keys),
        "per_slice": {},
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
                    report["error"] = f"prediction keys must match {expected_keys}"
                else:
                    fmt_err = None
                    for k in expected_keys:
                        it = raw[k]
                        if not isinstance(it, dict) or set(it.keys()) != REQ_KEYS:
                            fmt_err = f"{k}: must contain exact keys {sorted(REQ_KEYS)}"
                            break
                        if not (isinstance(it["tomogram_id"], str) and it["tomogram_id"] in VALID_TOMOS):
                            fmt_err = f"{k}: invalid tomogram_id {it.get('tomogram_id')!r}"
                            break
                        for vec_key in ("center_xyz", "u_vec", "v_vec"):
                            vec = it[vec_key]
                            if not (isinstance(vec, list) and len(vec) == 3 and all(is_num(v) for v in vec)):
                                fmt_err = f"{k}.{vec_key} must be a 3-element list of finite numbers"
                                break
                        if fmt_err:
                            break
                        cx, cy, cz = [float(v) for v in it["center_xyz"]]
                        if not (-EPS <= cx <= 351.0 + EPS and -EPS <= cy <= 351.0 + EPS and -EPS <= cz <= 111.0 + EPS):
                            fmt_err = f"{k}.center_xyz must lie within [0, 351] x [0, 351] x [0, 111]"
                            break
                        sc = it["scale"]
                        if not is_num(sc) or not (0.78 - EPS <= float(sc) <= 1.25 + EPS):
                            fmt_err = f"{k}.scale must be a finite number in [0.78, 1.25]"
                            break
                        cf = it["cytoplasm_fraction"]
                        ef = it["envelope_fraction"]
                        if not is_num(cf) or not (-EPS <= float(cf) <= 1.0 + EPS):
                            fmt_err = f"{k}.cytoplasm_fraction must be in [0.0, 1.0]"
                            break
                        if not is_num(ef) or not (-EPS <= float(ef) <= 1.0 + EPS):
                            fmt_err = f"{k}.envelope_fraction must be in [0.0, 1.0]"
                            break
                        if float(cf) + float(ef) > 1.0 + 1e-6:
                            fmt_err = f"{k}: cytoplasm_fraction + envelope_fraction cannot exceed 1.0"
                            break

                    if fmt_err is not None:
                        report["error"] = fmt_err
                    else:
                        try:
                            report["valid_format"] = True
                            matched, t_cnt, p_cnt, m_cnt = 0, 0, 0, 0
                            for k in expected_keys:
                                p = raw[k]
                                g = gt_preds[k]
                                t_ok = p["tomogram_id"] == g["tomogram_id"]
                                cp = [float(x) for x in p["center_xyz"]]
                                cg = [float(x) for x in g["center_xyz"]]
                                c_err = math.hypot(cp[0] - cg[0], cp[1] - cg[1], cp[2] - cg[2])
                                c_ok = c_err <= center_tol + EPS

                                up = [float(x) for x in p["u_vec"]]
                                vp = [float(x) for x in p["v_vec"]]
                                ug = [float(x) for x in g["u_vec"]]
                                vg = [float(x) for x in g["v_vec"]]
                                nu = vec3_norm(up)
                                nv = vec3_norm(vp)
                                basis_valid = (0.98 - EPS <= nu <= 1.02 + EPS) and (0.98 - EPS <= nv <= 1.02 + EPS)
                                if basis_valid and nu > 0 and nv > 0:
                                    uh = [x / nu for x in up]
                                    vh = [x / nv for x in vp]
                                    ortho_err = abs(vec3_dot(uh, vh))
                                    basis_valid = ortho_err <= 0.05 + EPS
                                    u_ang = math.degrees(math.acos(max(-1.0, min(1.0, vec3_dot(uh, ug)))))
                                    v_ang = math.degrees(math.acos(max(-1.0, min(1.0, vec3_dot(vh, vg)))))
                                else:
                                    u_ang = 180.0
                                    v_ang = 180.0
                                ang_ok = basis_valid and (u_ang <= angle_tol + EPS) and (v_ang <= angle_tol + EPS)

                                sc_err = abs(float(p["scale"]) - float(g["scale"]))
                                sc_ok = sc_err <= scale_tol + EPS
                                cy_err = abs(float(p["cytoplasm_fraction"]) - float(g["cytoplasm_fraction"]))
                                en_err = abs(float(p["envelope_fraction"]) - float(g["envelope_fraction"]))
                                morph_ok = (cy_err <= cyto_tol + EPS) and (en_err <= env_tol + EPS)

                                pose_ok = t_ok and c_ok and ang_ok and sc_ok
                                all_ok = pose_ok and morph_ok
                                matched += int(all_ok)
                                t_cnt += int(t_ok)
                                p_cnt += int(pose_ok)
                                m_cnt += int(morph_ok)
                                report["per_slice"][k] = {
                                    "passed": all_ok,
                                    "tomogram_ok": t_ok,
                                    "pose_ok": pose_ok,
                                    "center_err_vox": safe_round(c_err, 4),
                                    "u_angle_deg": safe_round(u_ang, 4),
                                    "v_angle_deg": safe_round(v_ang, 4),
                                    "scale_err": safe_round(sc_err, 4),
                                    "cytoplasm_err": safe_round(cy_err, 4),
                                    "envelope_err": safe_round(en_err, 4),
                                }
                            report["matched_slices"] = matched
                            report["tomogram_correct_count"] = t_cnt
                            report["pose_correct_count"] = p_cnt
                            report["morphometry_both_correct_count"] = m_cnt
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
