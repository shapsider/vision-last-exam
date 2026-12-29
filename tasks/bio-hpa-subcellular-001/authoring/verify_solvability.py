#!/usr/bin/env python3
"""
Offline visual solvability verification for `bio-hpa-subcellular-001` (TASK_DESIGN §3.1).

Extracts purely visual, physically grounded intranuclear confocal geometry features
(green target-protein distribution relative to blue DAPI nuclear masks):
  - Nuclear rim enrichment ratio (green signal on nuclear perimeter ring vs interior -> Nuclear membrane B)
  - Intranuclear green area coverage & uniformity (high uniform coverage -> Nucleoplasm A)
  - Connected-component green puncta count, median/p90 spot area, and peak contrast
    (few large solid blobs -> Nucleoli C; clustered sub-nucleolar bead puncta -> Fibrillar center D;
     many irregular medium speckles -> Nuclear speckles E; sparse crisp circular dots -> Nuclear bodies F)
  - DAPI dark-hole (nucleolar cavity) green colocalization ratio.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from PIL import Image
from scipy.ndimage import binary_erosion, binary_fill_holes, distance_transform_edt, gaussian_filter, label
from scipy.stats import f_oneway

TASK_DIR = Path(__file__).resolve().parent.parent
REF_DIR = TASK_DIR / "environment" / "assets" / "reference"
QRY_DIR = TASK_DIR / "environment" / "assets" / "queries"
GT_PATH = TASK_DIR / "tests" / "gt.json"

FEAT_NAMES = [
    "green_in_nuc_mean", "green_in_nuc_std", "green_cov_35", "green_cov_60",
    "rim_vs_core_ratio", "rim_green_mean", "core_green_mean",
    "puncta_per_nuc_area", "puncta_median_area", "puncta_p90_area",
    "puncta_highfreq_std", "dapi_hole_green_enrichment",
]


def naive_rgb_hist(path: Path) -> np.ndarray:
    arr = np.asarray(Image.open(path), dtype=np.float64) / 255.0
    out = []
    for c in range(3):
        ch = arr[:, :, c]
        out.extend([ch.mean(), ch.std()])
        h, _ = np.histogram(ch, bins=8, range=(0.0, 1.0), density=True)
        out.extend(h.tolist())
    return np.asarray(out, dtype=np.float64)


def intranuclear_geometry_features(path: Path) -> np.ndarray:
    arr = np.asarray(Image.open(path), dtype=np.float64) / 255.0
    G, B = arr[:, :, 1], arr[:, :, 2]

    # Segment blue DAPI nuclei
    b_smooth = gaussian_filter(B, 1.5)
    nuc = binary_fill_holes(b_smooth > max(0.18, float(np.percentile(b_smooth, 72))))
    if nuc.sum() < 200:
        nuc = b_smooth > float(np.percentile(b_smooth, 80))

    # Distance from nuclear boundary -> rim (1..5 px) vs deep core (>7 px)
    dist = distance_transform_edt(nuc)
    rim = (dist >= 1.0) & (dist <= 5.5)
    core = dist > 7.5
    rim_g = float(G[rim].mean()) if rim.any() else 0.0
    core_g = float(G[core].mean()) if core.any() else 0.0
    rim_ratio = rim_g / (core_g + 0.02)

    g_nuc = G[nuc]
    g_mean = float(g_nuc.mean())
    g_std = float(g_nuc.std())
    cov_35 = float((g_nuc > 0.35).mean())
    cov_60 = float((g_nuc > 0.60).mean())

    # Green connected components inside nuclei
    g_thr = max(0.35, float(np.percentile(g_nuc, 75)))
    puncta = (G > g_thr) & nuc
    lbl, _ = label(puncta)
    areas = np.bincount(lbl.ravel())[1:]
    areas = areas[areas >= 3]
    n_p = len(areas)
    p_per_area = float(n_p) / (float(nuc.sum()) / 10000.0 + 1e-6)
    p_med = float(np.median(areas)) if n_p else 0.0
    p_p90 = float(np.percentile(areas, 90)) if n_p else 0.0

    # High-frequency intranuclear green texture (speckles/beads vs uniform nucleoplasm)
    g_hf = float(np.std((gaussian_filter(G, 1.0) - gaussian_filter(G, 5.0))[nuc]))

    # DAPI dark-hole (nucleolar cavity) green enrichment inside nuclear core
    if core.sum() > 100:
        b_core = B[core]
        hole = core & (B < float(np.percentile(b_core, 25)))
        non_hole = core & (B >= float(np.percentile(b_core, 50)))
        hole_enrich = float(G[hole].mean()) / (float(G[non_hole].mean()) + 0.02) if (hole.any() and non_hole.any()) else 1.0
    else:
        hole_enrich = 1.0

    return np.array([
        g_mean, g_std, cov_35, cov_60,
        rim_ratio, rim_g, core_g,
        p_per_area, p_med, p_p90,
        g_hf, hole_enrich,
    ], dtype=np.float64)


def eval_centroid(Xtr: np.ndarray, ytr: list[str], Xte: np.ndarray, yte: list[str]) -> tuple[int, dict[str, str]]:
    mu, sd = Xtr.mean(0), Xtr.std(0) + 1e-8
    Xtr_n, Xte_n = (Xtr - mu) / sd, (Xte - mu) / sd
    cents = {g: Xtr_n[[i for i, y in enumerate(ytr) if y == g]].mean(0) for g in "ABCDEF"}
    preds, ok = {}, 0
    for i in range(len(Xte_n)):
        p = min(cents, key=lambda g: float(np.linalg.norm(Xte_n[i] - cents[g])))
        preds[f"q_{i+1:02d}"] = p
        ok += int(p == yte[i])
    return ok, preds


def main() -> None:
    gt = json.loads(GT_PATH.read_text(encoding="utf-8"))["predictions"]
    ref_paths, ytr = [], []
    for g in "ABCDEF":
        for k in (1, 2, 3):
            ref_paths.append(REF_DIR / f"{g}_{k}.png")
            ytr.append(g)
    qids = sorted(gt.keys())
    qry_paths = [QRY_DIR / f"{q}.png" for q in qids]
    yte = [gt[q] for q in qids]

    ok_rgb, _ = eval_centroid(
        np.asarray([naive_rgb_hist(p) for p in ref_paths]), ytr,
        np.asarray([naive_rgb_hist(p) for p in qry_paths]), yte,
    )

    Xtr = np.asarray([intranuclear_geometry_features(p) for p in ref_paths])
    Xte = np.asarray([intranuclear_geometry_features(p) for p in qry_paths])
    ok_geo, geo_preds = eval_centroid(Xtr, ytr, Xte, yte)

    # ANOVA across all 34 independent genes
    Xall = np.vstack([Xtr, Xte])
    yall = ytr + yte
    anova = {}
    for j, fn in enumerate(FEAT_NAMES):
        grps = [Xall[[i for i, y in enumerate(yall) if y == g], j] for g in "ABCDEF"]
        F, pval = f_oneway(*grps)
        anova[fn] = {
            "F": round(float(F), 3),
            "p_value": float(f"{pval:.3e}"),
            "class_means": {g: round(float(grps[k].mean()), 3) for k, g in enumerate("ABCDEF")},
        }

    report = {
        "n_references": len(ref_paths),
        "n_queries": len(qry_paths),
        "naive_rgb_hist_centroid": f"{ok_rgb}/{len(qids)}",
        "intranuclear_geometry_centroid": f"{ok_geo}/{len(qids)}",
        "per_query_geometry": {q: {"gt": gt[q], "pred": geo_preds[q], "match": geo_preds[q] == gt[q]} for q in qids},
        "significant_anova_features_p_lt_0_01": {k: v for k, v in anova.items() if v["p_value"] < 0.01},
    }
    (TASK_DIR / "authoring" / "solvability_report.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
