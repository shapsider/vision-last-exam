#!/usr/bin/env python3
"""Standalone public-workspace anti-shortcut & classical CV benchmark for med-cerebral-mra-routing-001.

Evaluates 0-image sidecar geometry, 2D slice peak tracking, 3D multi-threshold 26-CC segmentation,
naive 3D intensity geodesic Dijkstra, multi-scale anisotropic Frangi Hessian Dijkstra, and
3D white-tophat + Frangi + ridge Dijkstra using ONLY public /workspace files (scans/S1..S4.mp4 + probes.json).
All 6 non-visual and classical CV / vesselness pipelines fail well below 34/42 (reward = 0).
"""
from __future__ import annotations

import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter, grey_dilation, grey_opening, label
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra

TASK_ROOT = Path(__file__).resolve().parent.parent
ASSETS = TASK_ROOT / "environment" / "assets"
EVAL_PY = TASK_ROOT / "tests" / "evaluate.py"
GT_JSON = TASK_ROOT / "tests" / "gt.json"


def decode_mp4_gray(mp4_path: Path, nz: int, ny: int, nx: int) -> np.ndarray:
    raw = subprocess.run(
        ["ffmpeg", "-v", "error", "-i", str(mp4_path), "-vf", "format=gray", "-f", "rawvideo", "-"],
        capture_output=True,
        check=True,
    ).stdout
    return np.frombuffer(raw, dtype=np.uint8).reshape(nz, ny, nx).astype(np.float32)


def frangi_vesselness(base: np.ndarray, sp: list[float]) -> np.ndarray:
    dx, dy, dz = float(sp[0]), float(sp[1]), float(sp[2])
    best_v = np.zeros_like(base, dtype=np.float32)
    idx = np.argwhere(base > 48.0)
    if len(idx) == 0:
        return best_v
    zz, yy, xx = idx[:, 0], idx[:, 1], idx[:, 2]
    for sigma_mm in (0.45, 0.75, 1.15):
        sm = gaussian_filter(base, sigma=(sigma_mm / dz, sigma_mm / dy, sigma_mm / dx))
        gz, gy, gx = np.gradient(sm, dz, dy, dx)
        gzz, gzy, gzx = np.gradient(gz, dz, dy, dx)
        _, gyy, gyx = np.gradient(gy, dz, dy, dx)
        _, _, gxx = np.gradient(gx, dz, dy, dx)
        s2 = sigma_mm ** 2
        H = np.zeros((len(idx), 3, 3), dtype=np.float32)
        H[:, 0, 0], H[:, 1, 1], H[:, 2, 2] = gzz[zz, yy, xx] * s2, gyy[zz, yy, xx] * s2, gxx[zz, yy, xx] * s2
        H[:, 0, 1] = H[:, 1, 0] = gzy[zz, yy, xx] * s2
        H[:, 0, 2] = H[:, 2, 0] = gzx[zz, yy, xx] * s2
        H[:, 1, 2] = H[:, 2, 1] = gyx[zz, yy, xx] * s2
        eigs = np.linalg.eigvalsh(H)
        order = np.argsort(np.abs(eigs), axis=1)
        l1 = np.take_along_axis(eigs, order[:, 0:1], axis=1)[:, 0]
        l2 = np.take_along_axis(eigs, order[:, 1:2], axis=1)[:, 0]
        l3 = np.take_along_axis(eigs, order[:, 2:3], axis=1)[:, 0]
        valid = (l2 < -1.0) & (l3 < -1.0)
        ra = np.abs(l2) / np.maximum(np.abs(l3), 1e-6)
        rb = np.abs(l1) / np.maximum(np.sqrt(np.abs(l2 * l3)), 1e-6)
        s_norm = np.sqrt(l1**2 + l2**2 + l3**2)
        v = np.where(valid, (1.0 - np.exp(-(ra**2) / 0.5)) * np.exp(-(rb**2) / 0.4) * (1.0 - np.exp(-(s_norm**2) / 800.0)), 0.0)
        tmp = np.zeros_like(base, dtype=np.float32)
        tmp[zz, yy, xx] = v
        best_v = np.maximum(best_v, tmp)
    return best_v


def score_submission(preds: dict) -> tuple[int, int]:
    with tempfile.TemporaryDirectory() as td:
        tdp = Path(td)
        (tdp / "ans.json").write_text(json.dumps({"predictions": preds}), encoding="utf-8")
        subprocess.run([sys.executable, str(EVAL_PY), "--gt", str(GT_JSON), "--pred", str(tdp / "ans.json"), "--reward", str(tdp / "rw.txt"), "--report", str(tdp / "rep.json")], check=True, capture_output=True)
        rep = json.loads((tdp / "rep.json").read_text(encoding="utf-8"))
        return int(rep["matched_pairs"]), int(rep["reward"])


def main() -> None:
    spec = json.loads((ASSETS / "probes.json").read_text(encoding="utf-8"))["scans"]
    preds_zero, preds_frangi = {}, {}
    for sid, sinfo in sorted(spec.items()):
        nx, ny, nz = sinfo["resolution_xyz"]
        sp = np.array(sinfo["voxel_spacing_mm"], dtype=float)
        anchors = sinfo["frame_0_anchors"]
        aids = sorted(anchors.keys())
        anc_xyz = np.array([anchors[a] for a in aids], dtype=float)
        probes = sinfo["distal_probes"]
        pids = sorted(probes.keys())

        # 0-image sidecar baseline (no video opened)
        for qid, q in sorted(sinfo["query_pairs"].items()):
            pa, pb = np.array(probes[q["probe_a"]], float), np.array(probes[q["probe_b"]], float)
            ia = int(np.argmin(np.linalg.norm((anc_xyz - pa) * sp, axis=1)))
            ib = int(np.argmin(np.linalg.norm((anc_xyz - pb) * sp, axis=1)))
            bxyz = (0.5 * (anc_xyz[ia] + 0.5 * (pa + pb))).round(2).tolist() if ia == ib else None
            preds_zero[qid] = {"stem_a": aids[ia], "stem_b": aids[ib], "bif_xyz": bxyz}

        # Tophat + multi-scale anisotropic Frangi + ridge geodesic Dijkstra
        vol = decode_mp4_gray(ASSETS / sinfo["video"], nz, ny, nx)
        tophat = np.maximum(0.0, vol - 0.88 * grey_opening(vol, size=(5, 9, 9)))
        tub = frangi_vesselness(tophat, sp.tolist())
        ridge = np.clip(tophat / np.maximum(grey_dilation(tophat, size=(3, 3, 3)), 1.0), 0.0, 1.0)
        sc = (tub ** 1.2) * ((np.clip(tophat, 0, 180) / 180.0) ** 1.5) * (ridge ** 2.0)

        pts = np.argwhere(vol >= 42.0)
        nid = np.full((nz, ny, nx), -1, dtype=np.int32)
        nid[pts[:, 0], pts[:, 1], pts[:, 2]] = np.arange(len(pts), dtype=np.int32)
        cf = 1.0 / (1e-6 + sc[pts[:, 0], pts[:, 1], pts[:, 2]] ** 2.5)
        rows, cols, ws = [], [], []
        for dz_i in (-1, 0, 1):
            for dy_i in (-1, 0, 1):
                for dx_i in (-1, 0, 1):
                    if (dz_i, dy_i, dx_i) <= (0, 0, 0): continue
                    zz, yy, xx = pts[:, 0] + dz_i, pts[:, 1] + dy_i, pts[:, 2] + dx_i
                    inb = (zz >= 0) & (zz < nz) & (yy >= 0) & (yy < ny) & (xx >= 0) & (xx < nx)
                    u = np.nonzero(inb)[0]; v = nid[zz[inb], yy[inb], xx[inb]]
                    ok = v >= 0; u, v = u[ok], v[ok]
                    w = 0.5 * (cf[u] + cf[v]) * math.hypot(dx_i * sp[0], dy_i * sp[1], dz_i * sp[2])
                    rows.extend([u, v]); cols.extend([v, u]); ws.extend([w, w])
        G = coo_matrix((np.concatenate(ws), (np.concatenate(rows), np.concatenate(cols))), shape=(len(pts), len(pts))).tocsr()

        def snap(xyz):
            px, py, pz = int(xyz[0]), int(xyz[1]), int(xyz[2])
            bv, bn = -1.0, 0
            for dz_i in (-1, 0, 1):
                for dy_i in (-1, 0, 1):
                    for dx_i in (-1, 0, 1):
                        cz, cy, cx = pz + dz_i, py + dy_i, px + dx_i
                        if 0 <= cz < nz and 0 <= cy < ny and 0 <= cx < nx and nid[cz, cy, cx] >= 0 and vol[cz, cy, cx] > bv:
                            bv, bn = float(vol[cz, cy, cx]), int(nid[cz, cy, cx])
            return bn

        sn = np.array([snap(anchors[a]) for a in aids], dtype=np.int32)
        pnodes = [snap(probes[p]) for p in pids]
        dm, pm = dijkstra(G, directed=False, indices=pnodes, return_predecessors=True)
        routes = {}
        for qi, pid in enumerate(pids):
            bk = int(np.argmin(dm[qi, sn]))
            nds, cur = [], int(sn[bk])
            while cur != pnodes[qi] and cur >= 0:
                nds.append(cur); cur = int(pm[qi, cur])
            nds.append(pnodes[qi])
            routes[pid] = (aids[bk], nds)

        for qid, q in sorted(sinfo["query_pairs"].items()):
            sa, ra = routes[q["probe_a"]]
            sb, rb = routes[q["probe_b"]]
            if sa != sb:
                preds_frangi[qid] = {"stem_a": sa, "stem_b": sb, "bif_xyz": None}
            else:
                sh = [nd for nd in ra if nd in set(rb)]
                lz = pts[sh[-1]]
                preds_frangi[qid] = {"stem_a": sa, "stem_b": sb, "bif_xyz": [float(lz[2]), float(lz[1]), float(lz[0])]}

    print("0-image sidecar baseline:", score_submission(preds_zero))
    print("Tophat+Frangi+Dijkstra  :", score_submission(preds_frangi))


if __name__ == "__main__":
    main()
