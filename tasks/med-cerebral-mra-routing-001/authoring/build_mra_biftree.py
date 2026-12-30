#!/usr/bin/env python3
"""Deterministic builder for hardened med-cerebral-mra-routing-001 (v2):
Coupled 3D Intracranial Arterial Tree & Y-Bifurcation Topology Reconstruction in 3T Brain TOF-MRA.

Cohort: Normal-002 (S1), Normal-003 (S2), Normal-006 (S3), Normal-010 (S4) from UNC CASILab (CC-BY-4.0).
Axial crop: z_raw = z0..z0+92 (z0 >= 34, strictly superior to orbits/face -> strict_zero_face).
Purely anatomical selection rule (zero reverse-filtering by solver error).
"""
from __future__ import annotations

import hashlib
import json
import math
import shutil
import subprocess
import sys
import zlib
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw
from scipy.ndimage import gaussian_filter, grey_dilation, grey_opening, label, maximum_filter
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.spatial import cKDTree

sys.stdout.reconfigure(line_buffering=True)
WORK = Path("/work")
TASK = Path("/task")

COHORT = [
    ("S1", "Normal-002", "58a372f68d777f0721a64df5", "58a372eb8d777f0721a64ded"),
    ("S2", "Normal-003", "58a3730e8d777f0721a64e1f", "58a373088d777f0721a64e17"),
    ("S3", "Normal-006", "58a373328d777f0721a64e60", "58a3732d8d777f0721a64e58"),
    ("S4", "Normal-010", "58a373648d777f0721a64eb8", "58a3735e8d777f0721a64eb0"),
]

Z0_TARGET = 34
NZ = 92
Y0, Y1 = 64, 384
X0, X1 = 64, 384
FPS = 16
BIF_TOL_MM = 4.5
MIN_MATCHED_RATIO = 0.80  # ceil(0.80 * total_pairs) -> 33 / 41


def load_mha(path: Path):
    raw = path.read_bytes()
    mk = b"ElementDataFile = LOCAL\n" if b"ElementDataFile = LOCAL\n" in raw else b"ElementDataFile = LOCAL\r\n"
    pos = raw.find(mk)
    hdr = raw[:pos].decode("ascii", errors="ignore")
    decomp = zlib.decompress(raw[pos + len(mk):])
    dims = [int(x) for x in [ln.split("=")[1] for ln in hdr.splitlines() if ln.startswith("DimSize")][0].split()]
    sp = [float(x) for x in [ln.split("=")[1] for ln in hdr.splitlines() if ln.startswith("ElementSpacing")][0].split()]
    return np.frombuffer(decomp, dtype="<u2").reshape(dims[2], dims[1], dims[0]), np.array(sp, dtype=float)


def parse_tre(path: Path):
    tubes = {}
    lines = path.read_text(encoding="ascii", errors="ignore").splitlines()
    i = 0
    while i < len(lines):
        if lines[i].strip() == "ObjectType = Tube":
            meta, pts = {}, []
            i += 1
            while i < len(lines) and not lines[i].startswith("ObjectType ="):
                ln = lines[i].strip()
                if "=" in ln and not ln.startswith("Points"):
                    k, v = [x.strip() for x in ln.split("=", 1)]
                    meta[k] = v
                elif ln == "Points =":
                    npts = int(meta.get("NPoints", 0))
                    for j in range(1, npts + 1):
                        pts.append([float(x) for x in lines[i + j].split()[:4]])
                    i += npts
                i += 1
            tubes[int(meta["ID"])] = (meta, np.array(pts))
        else:
            i += 1
    return tubes


def compute_frangi_both(vol_f: np.ndarray, sp: np.ndarray):
    opened = grey_opening(vol_f, size=(5, 9, 9))
    tophat = np.maximum(0.0, vol_f - 0.88 * opened)
    dx, dy, dz = float(sp[0]), float(sp[1]), float(sp[2])
    res = {}
    for key, base in [("raw", vol_f), ("tophat", tophat)]:
        best_v = np.zeros_like(base, dtype=np.float32)
        mask = base > 48.0
        idx = np.argwhere(mask)
        zz, yy, xx = idx[:, 0], idx[:, 1], idx[:, 2]
        for sigma_mm in (0.45, 0.75, 1.15):
            sz, sy, sx = sigma_mm / dz, sigma_mm / dy, sigma_mm / dx
            sm = gaussian_filter(base, sigma=(sz, sy, sx))
            gz, gy, gx = np.gradient(sm, dz, dy, dx)
            gzz, gzy, gzx = np.gradient(gz, dz, dy, dx)
            _, gyy, gyx = np.gradient(gy, dz, dy, dx)
            _, _, gxx = np.gradient(gx, dz, dy, dx)
            s2 = sigma_mm ** 2
            H = np.zeros((len(idx), 3, 3), dtype=np.float32)
            H[:, 0, 0] = gzz[zz, yy, xx] * s2
            H[:, 1, 1] = gyy[zz, yy, xx] * s2
            H[:, 2, 2] = gxx[zz, yy, xx] * s2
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
        res[key] = (base, best_v)
    return res


def eval_orientation_line_graph(dec_vol: np.ndarray, sp: np.ndarray, anc_final: list, kept_tips: list, pairs: list) -> int:
    """Test direction-penalized 3D structure-tensor line-graph Dijkstra (like Astra's orient.py!)."""
    active = dec_vol >= 55.0
    pts_zyx = np.argwhere(active)
    n_nodes = len(pts_zyx)
    node_id = np.full(dec_vol.shape, -1, dtype=np.int32)
    node_id[pts_zyx[:, 0], pts_zyx[:, 1], pts_zyx[:, 2]] = np.arange(n_nodes, dtype=np.int32)

    # Structure tensor principal vessel axis at each active node
    dx, dy, dz = float(sp[0]), float(sp[1]), float(sp[2])
    gz, gy, gx = np.gradient(gaussian_filter(dec_vol, sigma=(0.55, 0.85, 0.85)), dz, dy, dx)
    grads = [gz, gy, gx]
    S = np.zeros((n_nodes, 3, 3), dtype=np.float32)
    zz, yy, xx = pts_zyx[:, 0], pts_zyx[:, 1], pts_zyx[:, 2]
    for a in range(3):
        for b in range(a, 3):
            comp = gaussian_filter(grads[a] * grads[b], sigma=(1.2, 1.8, 1.8))[zz, yy, xx]
            S[:, a, b] = S[:, b, a] = comp
    _, evecs = np.linalg.eigh(S)
    tang_zyx = evecs[:, :, 0]  # smallest structure-tensor eigenvalue = vessel tangent direction!

    # Directed edges with structure-tensor alignment + intensity cost
    sm = gaussian_filter(dec_vol, sigma=(0.5, 0.8, 0.8))[zz, yy, xx]
    sig = 0.5 * dec_vol[zz, yy, xx] + 0.5 * sm
    node_cost = (np.clip(sig, 20.0, 255.0) / 200.0) ** (-3.0)

    src_l, dst_l, w_l = [], [], []
    for dz_i in (-1, 0, 1):
        for dy_i in (-1, 0, 1):
            for dx_i in (-1, 0, 1):
                if dz_i == 0 and dy_i == 0 and dx_i == 0:
                    continue
                nz_c, ny_c, nx_c = zz + dz_i, yy + dy_i, xx + dx_i
                inb = (nz_c >= 0) & (nz_c < NZ) & (ny_c >= 0) & (ny_c < 320) & (nx_c >= 0) & (nx_c < 320)
                u = np.nonzero(inb)[0]
                v = node_id[nz_c[inb], ny_c[inb], nx_c[inb]]
                ok = v >= 0
                u, v = u[ok], v[ok]
                vec = np.array([dz_i * dz, dy_i * dy, dx_i * dx], dtype=np.float32)
                ds = float(np.linalg.norm(vec))
                unit = vec / ds
                align_u = (tang_zyx[u] @ unit) ** 2
                align_v = (tang_zyx[v] @ unit) ** 2
                mismatch = 1.0 - 0.5 * (align_u + align_v)
                w = ds * 0.5 * (node_cost[u] + node_cost[v]) * (1.0 + 25.0 * (mismatch ** 2))
                src_l.append(u); dst_l.append(v); w_l.append(w)

    G = coo_matrix((np.concatenate(w_l), (np.concatenate(src_l), np.concatenate(dst_l))), shape=(n_nodes, n_nodes)).tocsr()

    def snap(xyz_i):
        px, py, pz = int(round(xyz_i[0])), int(round(xyz_i[1])), int(round(xyz_i[2]))
        best_v, bn = -1.0, 0
        for dz_i in (-1, 0, 1):
            for dy_i in (-1, 0, 1):
                for dx_i in (-1, 0, 1):
                    cz, cy, cx = pz + dz_i, py + dy_i, px + dx_i
                    if 0 <= cz < NZ and 0 <= cy < 320 and 0 <= cx < 320 and node_id[cz, cy, cx] >= 0:
                        if dec_vol[cz, cy, cx] > best_v:
                            best_v, bn = float(dec_vol[cz, cy, cx]), int(node_id[cz, cy, cx])
        return bn

    sn = np.array([snap(a) for a in anc_final], dtype=np.int32)
    pnodes = [snap(it[2]) for it in kept_tips]
    dm, pm = dijkstra(G, directed=False, indices=pnodes, return_predecessors=True)
    routes = []
    for qi in range(len(kept_tips)):
        bk = int(np.argmin(dm[qi, sn]))
        snode, pnode = int(sn[bk]), int(pnodes[qi])
        nds, cur = [], snode
        while cur != pnode and cur >= 0:
            nds.append(cur); cur = int(pm[qi, cur])
        nds.append(pnode)
        routes.append((bk, nds))

    ok = 0
    for i, j, s1, s2, gt_bif, _ in pairs:
        b1, r1 = routes[i]
        b2, r2 = routes[j]
        if b1 != s1 or b2 != s2:
            continue
        if gt_bif is None:
            if b1 != b2:
                ok += 1
        elif b1 == b2:
            s_r2 = set(r2)
            sh = [nd for nd in r1 if nd in s_r2]
            if sh:
                lz = pts_zyx[sh[-1]]
                pred_bif = np.array([float(lz[2]), float(lz[1]), float(lz[0])])
                if float(np.linalg.norm((pred_bif - gt_bif) * sp)) <= BIF_TOL_MM:
                    ok += 1
    return ok


for sub in ("environment/assets/scans", "environment/assets", "solution", "tests", "authoring"):
    (TASK / sub).mkdir(parents=True, exist_ok=True)
for old_f in (TASK / "environment/assets/scans").glob("*"):
    old_f.unlink()

# Fixed deterministic CSPRNG-derived seed for shuffling IDs (reproducible)
rng = np.random.default_rng(int(hashlib.sha256(b"vle-med-cerebral-mra-routing-001-v2-biftree").hexdigest()[:16], 16))

public_scans = {}
gt_predictions = {}
prov_subjects = []
lumen_mins_all = []
lumen_meds_all = []
bg_meds_all = []
rekiss_mins_all = []

baseline_hits = {
    "zero_image_sidecar_nearest_anchor_midpoint": 0,
    "2d_slice_peak_tracker": 0,
    "3d_26cc_multithreshold_segmentation": 0,
    "naive_3d_intensity_dijkstra": 0,
    "multiscale_anisotropic_frangi_dijkstra": 0,
    "tophat_anisotropic_frangi_ridge_dijkstra": 0,
    "structure_tensor_orientation_dijkstra": 0,
}
tot_pairs = 0
tot_sis = 0
tot_diff = 0
tot_probes = 0
qc_panels = []

for sid, sname, mha_id, tre_id in COHORT:
    vol_raw, sp = load_mha(WORK / f"{sname}-MRA.mha")
    tubes = parse_tre(WORK / f"{sname}-VN.tre")
    nz_raw = vol_raw.shape[0]
    z1_eff = min(Z0_TARGET + NZ, nz_raw)
    z0_eff = z1_eff - NZ

    sub_vol = vol_raw[z0_eff:z1_eff, Y0:Y1, X0:X1].astype(np.float32)
    lo, hi = float(np.percentile(sub_vol, 66.0)), float(np.percentile(sub_vol, 99.92))
    u8_vol = np.clip(np.round(((np.clip((sub_vol - lo) / (hi - lo), 0.0, 1.0)) ** 0.84) * 255.0), 0, 255).astype(np.uint8)

    out_mp4 = TASK / "environment/assets/scans" / f"{sid}.mp4"
    raw_rgb = np.repeat(u8_vol[:, :, :, None], 3, axis=3)
    subprocess.run(
        [
            "ffmpeg", "-y", "-v", "error",
            "-f", "rawvideo", "-pixel_format", "rgb24", "-video_size", "320x320", "-framerate", str(FPS),
            "-i", "-", "-an", "-map_metadata", "-1",
            "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "10", "-preset", "medium", "-movflags", "+faststart",
            str(out_mp4),
        ],
        input=raw_rgb.tobytes(),
        check=True,
    )
    dec_bytes = subprocess.run(["ffmpeg", "-v", "error", "-i", str(out_mp4), "-vf", "format=gray", "-f", "rawvideo", "-"], capture_output=True, check=True).stdout
    dec_vol = np.frombuffer(dec_bytes, dtype=np.uint8).reshape(NZ, 320, 320).astype(np.float32)
    bg_meds_all.append(float(np.percentile(dec_vol, 50.0)))

    parent_g, child_g = {}, {tid: [] for tid in tubes}
    for tid, (m, p) in tubes.items():
        if m.get("Root", "").startswith("T"):
            parent_g[tid] = None; continue
        col = m.get("Color", "")
        s_mm = p[0, :3] * sp
        bg, bp, bi = 1e9, None, 0
        for otid, (om, op) in tubes.items():
            if otid == tid or om.get("Color", "") != col: continue
            gap = np.linalg.norm(op[:, :3] * sp - s_mm, axis=1) - op[:, 3]
            idx = int(np.argmin(gap))
            if float(gap[idx]) < bg and op[idx, 3] >= 0.70 * p[0, 3]:
                bg, bp, bi = float(gap[idx]), otid, idx
        if bg <= 0.40:
            parent_g[tid] = (bp, bi)
            child_g[bp].append((tid, bi))
        else:
            parent_g[tid] = None

    def dips(st_t, st_i):
        stk, sn = [(st_t, st_i)], set()
        while stk:
            ct, ci = stk.pop()
            if (ct, ci) in sn: continue
            sn.add((ct, ci))
            if np.any(tubes[ct][1][ci:, 2] < z0_eff - 0.05): return True
            for cht, ai in child_g.get(ct, []):
                if ai >= ci: stk.append((cht, 0))
        return False

    all_z0, vstems = [], []
    for tid, (m, p) in tubes.items():
        zs = p[:, 2]
        for k in range(len(zs) - 1):
            if (zs[k] < z0_eff <= zs[k + 1]) or (zs[k + 1] < z0_eff <= zs[k]):
                a = (z0_eff - zs[k]) / (zs[k + 1] - zs[k])
                xc = p[k, :3] + a * (p[k + 1, :3] - p[k, :3]) - [X0, Y0, z0_eff]
                r0 = float(p[k, 3] + a * (p[k + 1, 3] - p[k, 3]))
                if 8 <= xc[0] <= 311 and 8 <= xc[1] <= 311:
                    all_z0.append(np.array([float(xc[0]), float(xc[1]), 0.0]))
                    if zs[k] < z0_eff <= zs[k + 1] and 14 <= xc[0] <= 305 and 14 <= xc[1] <= 305 and r0 >= 0.48:
                        ix, iy = int(round(xc[0])), int(round(xc[1]))
                        if dec_vol[0, max(0, iy - 1):iy + 2, max(0, ix - 1):ix + 2].max() >= 65.0 and not dips(tid, k + 1):
                            vstems.append((tid, k + 1, np.array([float(xc[0]), float(xc[1]), 0.0]), r0))
    cstems, slook = [], {}
    for tid, ke, xyz, r0 in vstems:
        oth = [op for op in all_z0 if np.linalg.norm((xyz - op) * sp) > 0.05]
        if all(np.linalg.norm((xyz - op) * sp) >= 2.3 for op in oth):
            slook[(tid, ke)] = len(cstems); cstems.append((tid, ke, xyz, r0))

    anc_raw = [st[2] for st in cstems]
    for op in sorted(all_z0, key=lambda q: -dec_vol[0, int(round(q[1])), int(round(q[0]))]):
        if 14 <= op[0] <= 305 and 14 <= op[1] <= 305 and all(np.linalg.norm((op - ex) * sp) >= 2.6 for ex in anc_raw):
            anc_raw.append(op)
    f0_sm = gaussian_filter(dec_vol[0], sigma=1.0)
    pk_mask = (f0_sm == maximum_filter(f0_sm, size=9)) & (dec_vol[0] >= 90.0)
    for py, px in sorted(np.argwhere(pk_mask), key=lambda yx: -f0_sm[yx[0], yx[1]]):
        if 14 <= px <= 305 and 14 <= py <= 305:
            cand = np.array([float(px), float(py), 0.0])
            if all(np.linalg.norm((cand - ex) * sp) >= 3.0 for ex in anc_raw):
                anc_raw.append(cand)

    def trace_chain(tid, ti):
        ct, ci, rev, sn = tid, ti, [], set()
        while ct is not None and ct not in sn:
            sn.add(ct); p = tubes[ct][1]
            for k in range(ci, 0, -1):
                xc = p[k, :3] - [X0, Y0, z0_eff]
                if not (4 <= xc[0] <= 315 and 4 <= xc[1] <= 315 and 0 <= xc[2] <= NZ - 1): return None
                rev.append((ct, k, xc))
                if p[k - 1, 2] < z0_eff <= p[k, 2]:
                    si = slook.get((ct, k))
                    if si is None: return None
                    rev.append((ct, k - 1, cstems[si][2]))
                    return si, rev[::-1]
            x0 = p[0, :3] - [X0, Y0, z0_eff]
            if not (4 <= x0[0] <= 315 and 4 <= x0[1] <= 315 and 0 <= x0[2] <= NZ - 1): return None
            rev.append((ct, 0, x0))
            pl = parent_g.get(ct)
            if pl is None: return None
            ct, ci = pl
        return None

    tree_clouds = {}
    for tid, (_, p) in tubes.items():
        res = trace_chain(tid, len(p) - 1)
        key = res[0] if res is not None else f"oth_{tid}"
        pc = p[:, :3] - [X0, Y0, z0_eff]
        ib = (pc[:, 0] >= 0) & (pc[:, 0] < 320) & (pc[:, 1] >= 0) & (pc[:, 1] < 320) & (pc[:, 2] >= 0) & (pc[:, 2] < NZ)
        if np.any(ib):
            tree_clouds.setdefault(key, []).append(pc[ib] * sp)
    kd_stems = {k: cKDTree(np.vstack(v)) for k, v in tree_clouds.items() if isinstance(k, int)}

    tips = []
    for tid, (_, p) in tubes.items():
        if len(p) < 10: continue
        res = trace_chain(tid, len(p) - 3)
        if res is None: continue
        si, chain = res
        arr = np.array([x[2] for x in chain])
        xt = arr[-1]
        if not (14 <= xt[0] <= 305 and 14 <= xt[1] <= 305 and 32 <= xt[2] <= NZ - 3): continue
        diffs = np.linalg.norm(np.diff(arr, axis=0) * sp, axis=1)
        arc = float(diffs.sum())
        if arc < 44.0: continue
        seg_vals = []
        ok_lum = True
        for seg_i in range(len(arr) - 1):
            ns = max(1, int(math.ceil(diffs[seg_i] / 0.35)))
            for j in range(ns + 1):
                q = arr[seg_i] + (j / ns) * (arr[seg_i + 1] - arr[seg_i])
                iz, iy, ix = int(round(q[2])), int(round(q[1])), int(round(q[0]))
                v_loc = float(dec_vol[max(0, iz - 1):min(NZ, iz + 2), max(0, iy - 1):min(320, iy + 2), max(0, ix - 1):min(320, ix + 2)].max())
                if v_loc < 52.0:
                    ok_lum = False; break
                seg_vals.append(v_loc)
            if not ok_lum: break
        if not ok_lum: continue
        d_oth = min((float(kd.query(arr * sp)[0].min()) for os_i, kd in kd_stems.items() if os_i != si), default=999.0)
        if d_oth < 0.60: continue
        tips.append((si, tid, xt, arc, chain, arr, min(seg_vals), float(np.median(seg_vals))))

    kept_tips = []
    for it in sorted(tips, key=lambda x: -x[3]):
        if all(np.linalg.norm((it[2] - kp[2]) * sp) >= 4.8 for kp in kept_tips):
            kept_tips.append(it)

    sis_cands, diff_cands = [], []
    for i in range(len(kept_tips)):
        for j in range(i + 1, len(kept_tips)):
            s1, _, xt1, _, c1, arr1, _, _ = kept_tips[i]
            s2, _, xt2, _, c2, arr2, _, _ = kept_tips[j]
            if s1 == s2:
                set2 = {(x[0], x[1]): idx2 for idx2, x in enumerate(c2)}
                last_sh = None
                for idx1, x in enumerate(c1):
                    if (x[0], x[1]) in set2:
                        last_sh = (idx1, set2[(x[0], x[1])], x[2])
                if last_sh is None: continue
                i1, i2, bif_xyz = last_sh
                if not (7.0 <= bif_xyz[2] <= NZ - 10): continue
                arm1_pts, arm2_pts = arr1[i1:], arr2[i2:]
                arm1_len = float(np.linalg.norm(np.diff(arm1_pts, axis=0) * sp, axis=1).sum()) if len(arm1_pts) > 1 else 0.0
                arm2_len = float(np.linalg.norm(np.diff(arm2_pts, axis=0) * sp, axis=1).sum()) if len(arm2_pts) > 1 else 0.0
                if arm1_len < 15.0 or arm2_len < 15.0: continue
                far1 = arm1_pts[np.linalg.norm((arm1_pts - bif_xyz) * sp, axis=1) >= 4.0]
                far2 = arm2_pts[np.linalg.norm((arm2_pts - bif_xyz) * sp, axis=1) >= 4.0]
                if len(far1) < 3 or len(far2) < 3: continue
                re_kiss = float(cKDTree(far2 * sp).query(far1 * sp)[0].min())
                if re_kiss < 1.8: continue
                sis_cands.append((i, j, s1, s2, bif_xyz, re_kiss))
            else:
                min_traj = float(cKDTree(arr2 * sp).query(arr1 * sp)[0].min())
                if min_traj <= 18.0:
                    diff_cands.append((i, j, s1, s2, None, min_traj))

    deg = {k: 0 for k in range(len(kept_tips))}
    sel_sis = []
    for it in sorted(sis_cands, key=lambda x: -x[4][2]):
        if deg[it[0]] < 2 and deg[it[1]] < 2 and len(sel_sis) < 9:
            sel_sis.append(it); deg[it[0]] += 1; deg[it[1]] += 1
            rekiss_mins_all.append(it[5])
    sel_diff = []
    for it in sorted(diff_cands, key=lambda x: x[5]):
        if deg[it[0]] < 3 and deg[it[1]] < 3 and len(sel_diff) < 5:
            sel_diff.append(it); deg[it[0]] += 1; deg[it[1]] += 1
    raw_pairs = sel_sis + sel_diff

    # Retain only probes participating in at least 1 pair (or keep all kept_tips so global forest context is complete!)
    # Keeping all kept_tips in distal_probes gives complete cortical arbor context!
    for kt in kept_tips:
        lumen_mins_all.append(kt[6])
        lumen_meds_all.append(kt[7])

    # Shuffle Frame-0 anchor IDs A01..A{K}, distal probe IDs P01..P{M}, and pair order Q01..Q{L}!
    anc_perm = list(rng.permutation(len(anc_raw)))
    raw_anc_to_aid = {}
    anchors_pub = {}
    anc_shuffled_xyz = []
    for new_a, r_idx in enumerate(anc_perm, 1):
        aid = f"A{new_a:02d}"
        raw_anc_to_aid[r_idx] = aid
        ax, ay, _ = anc_raw[r_idx]
        anchors_pub[aid] = [int(round(ax)), int(round(ay)), 0]
        anc_shuffled_xyz.append(anc_raw[r_idx])

    probe_perm = list(rng.permutation(len(kept_tips)))
    raw_tip_to_pid = {}
    probes_pub = {}
    for new_p, t_idx in enumerate(probe_perm, 1):
        pid = f"P{new_p:02d}"
        raw_tip_to_pid[t_idx] = pid
        tx, ty, tz = kept_tips[t_idx][2]
        probes_pub[pid] = [int(round(tx)), int(round(ty)), int(round(tz))]

    pair_perm = list(rng.permutation(len(raw_pairs)))
    pairs_pub = {}
    pairs_for_eval = []
    for new_q, q_idx in enumerate(pair_perm, 1):
        i_raw, j_raw, s1_raw, s2_raw, gt_bif, _ = raw_pairs[q_idx]
        # Randomly swap probe_a / probe_b order too so index order leaks zero info!
        if rng.integers(0, 2) == 1:
            i_raw, j_raw, s1_raw, s2_raw = j_raw, i_raw, s2_raw, s1_raw
        qid = f"{sid}_Q{new_q:02d}"
        pa_id = raw_tip_to_pid[i_raw]
        pb_id = raw_tip_to_pid[j_raw]
        pairs_pub[qid] = {"probe_a": pa_id, "probe_b": pb_id}
        gt_predictions[qid] = {
            "stem_a": raw_anc_to_aid[s1_raw],
            "stem_b": raw_anc_to_aid[s2_raw],
            "bif_xyz": [round(float(gt_bif[0]), 2), round(float(gt_bif[1]), 2), round(float(gt_bif[2]), 2)] if gt_bif is not None else None,
        }
        pairs_for_eval.append((i_raw, j_raw, s1_raw, s2_raw, gt_bif, None))

    public_scans[sid] = {
        "video": f"scans/{sid}.mp4",
        "resolution_xyz": [320, 320, NZ],
        "voxel_spacing_mm": [round(float(sp[0]), 4), round(float(sp[1]), 4), round(float(sp[2]), 4)],
        "frame_0_anchors": anchors_pub,
        "distal_probes": probes_pub,
        "query_pairs": pairs_pub,
    }

    # --- Evaluate ALL 7 Anti-CV / Vesselness / Orientation Baselines on this scan ---
    # 1. Zero-image sidecar geometry
    anc_mm = np.array(anc_raw) * sp
    ok_zero = 0
    for i_r, j_r, s1_r, s2_r, gt_bif, _ in pairs_for_eval:
        xt1, xt2 = kept_tips[i_r][2], kept_tips[j_r][2]
        b1 = int(np.argmin(np.linalg.norm(anc_mm - xt1 * sp, axis=1)))
        b2 = int(np.argmin(np.linalg.norm(anc_mm - xt2 * sp, axis=1)))
        if b1 == s1_r and b2 == s2_r:
            if gt_bif is None and b1 != b2:
                ok_zero += 1
            elif gt_bif is not None and b1 == b2:
                mid = 0.5 * (anc_raw[b1] + 0.5 * (xt1 + xt2))
                if float(np.linalg.norm((mid - gt_bif) * sp)) <= BIF_TOL_MM:
                    ok_zero += 1
    baseline_hits["zero_image_sidecar_nearest_anchor_midpoint"] += ok_zero

    # 2. 2D slice-by-slice peak tracker
    p2d_routes = []
    for kt in kept_tips:
        cx, cy, cz = float(kt[2][0]), float(kt[2][1]), int(round(kt[2][2]))
        traj = [(cx, cy, cz)]
        for zs_i in range(cz - 1, -1, -1):
            ix, iy = int(round(cx)), int(round(cy))
            patch = dec_vol[zs_i, max(0, iy - 4):min(320, iy + 5), max(0, ix - 4):min(320, ix + 5)]
            py_l, px_l = np.unravel_index(int(np.argmax(patch)), patch.shape)
            cx = float(max(0, ix - 4) + px_l)
            cy = float(max(0, iy - 4) + py_l)
            traj.append((cx, cy, zs_i))
        traj = traj[::-1]  # z=0 .. cz
        b_idx = int(np.argmin(np.linalg.norm(anc_mm - np.array([traj[0][0], traj[0][1], 0.0]) * sp, axis=1)))
        p2d_routes.append((b_idx, np.array(traj, dtype=float)))
    ok_2d = 0
    for i_r, j_r, s1_r, s2_r, gt_bif, _ in pairs_for_eval:
        b1, t1 = p2d_routes[i_r]
        b2, t2 = p2d_routes[j_r]
        if b1 != s1_r or b2 != s2_r: continue
        if gt_bif is None and b1 != b2:
            ok_2d += 1
        elif gt_bif is not None and b1 == b2:
            z_max_c = int(min(t1[-1, 2], t2[-1, 2]))
            split_z = 0
            for zz_c in range(z_max_c + 1):
                if np.linalg.norm((t1[zz_c, :2] - t2[zz_c, :2]) * sp[:2]) <= 2.5:
                    split_z = zz_c
                else:
                    break
            pred_b = 0.5 * (t1[split_z] + t2[split_z])
            if float(np.linalg.norm((pred_b - gt_bif) * sp)) <= BIF_TOL_MM:
                ok_2d += 1
    baseline_hits["2d_slice_peak_tracker"] += ok_2d

    # 3. 3D 26-CC multi-threshold segmentation
    best_cc = 0
    for thr in (65, 85, 105, 125):
        lbl, _ = label(dec_vol >= thr, structure=np.ones((3, 3, 3), int))
        anc_lbls = [int(lbl[0, int(round(a[1])), int(round(a[0]))]) for a in anc_raw]
        ok_cc = 0
        for i_r, j_r, s1_r, s2_r, gt_bif, _ in pairs_for_eval:
            xt1, xt2 = kept_tips[i_r][2], kept_tips[j_r][2]
            l1 = int(lbl[int(round(xt1[2])), int(round(xt1[1])), int(round(xt1[0]))])
            l2 = int(lbl[int(round(xt2[2])), int(round(xt2[1])), int(round(xt2[0]))])
            m1 = [ai for ai, al in enumerate(anc_lbls) if al > 0 and al == l1]
            m2 = [ai for ai, al in enumerate(anc_lbls) if al > 0 and al == l2]
            p1 = m1[0] if len(m1) == 1 else -1
            p2 = m2[0] if len(m2) == 1 else -1
            if p1 == s1_r and p2 == s2_r and gt_bif is None and p1 != p2:
                ok_cc += 1
        best_cc = max(best_cc, ok_cc)
    baseline_hits["3d_26cc_multithreshold_segmentation"] += best_cc

    # 4, 5, 6. Naive Intensity, Raw Frangi, and Tophat+Frangi+Ridge Dijkstra
    fr = compute_frangi_both(dec_vol, sp)
    base_th, tub_th = fr["tophat"]
    _, tub_raw = fr["raw"]
    ridge = np.clip(base_th / np.maximum(grey_dilation(base_th, size=(3, 3, 3)), 1.0), 0.0, 1.0)
    active = dec_vol >= 42.0
    node_id = np.full((NZ, 320, 320), -1, dtype=np.int32)
    pts = np.argwhere(active)
    node_id[pts[:, 0], pts[:, 1], pts[:, 2]] = np.arange(len(pts), dtype=np.int32)
    sc_thr = (tub_th ** 1.2) * ((np.clip(base_th, 0, 180) / 180.0) ** 1.5) * (ridge ** 2.0)
    sc_raw = (tub_raw ** 1.2) * ((np.clip(dec_vol, 0, 180) / 180.0) ** 1.5)
    cost_defs = {
        "naive_3d_intensity_dijkstra": 1.0 / (1e-3 + (dec_vol[pts[:, 0], pts[:, 1], pts[:, 2]] / 255.0) ** 2.5),
        "multiscale_anisotropic_frangi_dijkstra": 1.0 / (1e-6 + sc_raw[pts[:, 0], pts[:, 1], pts[:, 2]] ** 2.5),
        "tophat_anisotropic_frangi_ridge_dijkstra": 1.0 / (1e-6 + sc_thr[pts[:, 0], pts[:, 1], pts[:, 2]] ** 2.5),
    }
    rows, cols = [], []
    w_map = {k: [] for k in cost_defs}
    for dz_i in (-1, 0, 1):
        for dy_i in (-1, 0, 1):
            for dx_i in (-1, 0, 1):
                if (dz_i, dy_i, dx_i) <= (0, 0, 0): continue
                zz, yy, xx = pts[:, 0] + dz_i, pts[:, 1] + dy_i, pts[:, 2] + dx_i
                inb = (zz >= 0) & (zz < NZ) & (yy >= 0) & (yy < 320) & (xx >= 0) & (xx < 320)
                u = np.nonzero(inb)[0]; v = node_id[zz[inb], yy[inb], xx[inb]]
                ok = v >= 0; u, v = u[ok], v[ok]
                ds = math.hypot(dx_i * sp[0], dy_i * sp[1], dz_i * sp[2])
                rows.extend([u, v]); cols.extend([v, u])
                for k, cf in cost_defs.items():
                    w = 0.5 * (cf[u] + cf[v]) * ds
                    w_map[k].extend([w, w])
    rr, cc = np.concatenate(rows), np.concatenate(cols)

    def snap(xyz_i):
        px, py, pz = int(round(xyz_i[0])), int(round(xyz_i[1])), int(round(xyz_i[2]))
        best_v, bn = -1.0, 0
        for dz_i in (-1, 0, 1):
            for dy_i in (-1, 0, 1):
                for dx_i in (-1, 0, 1):
                    cz, cy, cx = pz + dz_i, py + dy_i, px + dx_i
                    if 0 <= cz < NZ and 0 <= cy < 320 and 0 <= cx < 320 and node_id[cz, cy, cx] >= 0:
                        if dec_vol[cz, cy, cx] > best_v:
                            best_v, bn = float(dec_vol[cz, cy, cx]), int(node_id[cz, cy, cx])
        return bn

    sn = np.array([snap(a) for a in anc_raw], dtype=np.int32)
    pnodes = [snap(it[2]) for it in kept_tips]
    for k in cost_defs:
        G = coo_matrix((np.concatenate(w_map[k]), (rr, cc)), shape=(len(pts), len(pts))).tocsr()
        dm, pm = dijkstra(G, directed=False, indices=pnodes, return_predecessors=True)
        routes = []
        for qi in range(len(kept_tips)):
            bk = int(np.argmin(dm[qi, sn]))
            snode, pnode = int(sn[bk]), int(pnodes[qi])
            nds, cur = [], snode
            while cur != pnode and cur >= 0:
                nds.append(cur); cur = int(pm[qi, cur])
            nds.append(pnode)
            routes.append((bk, nds))
        ok = 0
        for i_r, j_r, s1_r, s2_r, gt_bif, _ in pairs_for_eval:
            b1, r1 = routes[i_r]
            b2, r2 = routes[j_r]
            if b1 != s1_r or b2 != s2_r: continue
            if gt_bif is None and b1 != b2:
                ok += 1
            elif gt_bif is not None and b1 == b2:
                s_r2 = set(r2)
                sh = [nd for nd in r1 if nd in s_r2]
                if sh:
                    lz = pts[sh[-1]]
                    pred_bif = np.array([float(lz[2]), float(lz[1]), float(lz[0])])
                    if float(np.linalg.norm((pred_bif - gt_bif) * sp)) <= BIF_TOL_MM:
                        ok += 1
        baseline_hits[k] += ok

    # 7. Structure-Tensor Orientation-Penalized Dijkstra
    ok_orient = eval_orientation_line_graph(dec_vol, sp, anc_raw, kept_tips, pairs_for_eval)
    baseline_hits["structure_tensor_orientation_dijkstra"] += ok_orient

    tot_pairs += len(raw_pairs); tot_sis += len(sel_sis); tot_diff += len(sel_diff); tot_probes += len(kept_tips)
    prov_subjects.append({
        "scan_id": sid,
        "kitware_subject": sname,
        "mha_item_id": mha_id,
        "tre_item_id": tre_id,
        "crop_zyx": [[int(z0_eff), int(z1_eff)], [Y0, Y1], [X0, X1]],
        "voxel_spacing_mm": [round(float(sp[0]), 4), round(float(sp[1]), 4), round(float(sp[2]), 4)],
        "mp4_kib": round(out_mp4.stat().st_size / 1024.0, 1),
        "num_frame0_anchors": len(anc_raw),
        "num_arterial_stems": len(cstems),
        "num_distal_probes": len(kept_tips),
        "num_query_pairs": len(raw_pairs),
        "num_sister_pairs": len(sel_sis),
        "num_separate_stem_pairs": len(sel_diff),
    })

    # Render QC panel: top row = Frame z=0 (strict_zero_face check), bottom row = Axial MIP with anchors (cyan), probes (gold), Y-bifurcations (magenta)
    f0_rgb = np.stack([dec_vol[0].astype(np.uint8)] * 3, axis=-1)
    mip_rgb = np.stack([dec_vol.max(axis=0).astype(np.uint8)] * 3, axis=-1)
    im_top = Image.fromarray(f0_rgb)
    im_bot = Image.fromarray(mip_rgb)
    drw = ImageDraw.Draw(im_bot)
    for ax, ay, _ in anc_raw:
        drw.ellipse((ax - 2, ay - 2, ax + 2, ay + 2), outline=(60, 200, 255), width=1)
    for kt in kept_tips:
        px, py, _ = kt[2]
        drw.rectangle((px - 3, py - 3, px + 3, py + 3), outline=(255, 200, 40), width=1)
    for _, _, _, _, bxyz, _ in sel_sis:
        bx, by, _ = bxyz
        drw.ellipse((bx - 4, by - 4, bx + 4, by + 4), outline=(255, 60, 220), width=2)
    panel = Image.new("RGB", (320, 640))
    panel.paste(im_top, (0, 0))
    panel.paste(im_bot, (0, 320))
    qc_panels.append(panel)
    print(f"[{sid}={sname}] MP4={out_mp4.stat().st_size//1024}KB anc={len(anc_raw)} probes={len(kept_tips)} pairs={len(raw_pairs)} ({len(sel_sis)} sis + {len(sel_diff)} diff) | OrientDijk={ok_orient}/{len(raw_pairs)}")

qc_full = Image.new("RGB", (320 * len(qc_panels), 640))
for idx_p, pan in enumerate(qc_panels):
    qc_full.paste(pan, (320 * idx_p, 0))
qc_full.save(WORK / "qc_biftree_v2.png")

min_matched = int(math.ceil(MIN_MATCHED_RATIO * tot_pairs))
print(f"\n=== FINAL COHORT: {tot_pairs} pairs ({tot_sis} sis + {tot_diff} diff) across {tot_probes} probes | pass >= {min_matched}/{tot_pairs} ===")
for k, v in baseline_hits.items():
    print(f"  {k:44s}: {v:2d}/{tot_pairs} ({100*v/tot_pairs:5.1f}%) -> reward={int(v >= min_matched)}")

# Write /workspace/probes.json
(TASK / "environment/assets/probes.json").write_text(
    json.dumps({"scans": public_scans}, indent=2) + "\n",
    encoding="utf-8",
    newline="\n",
)

# Write tests/gt.json
(TASK / "tests/gt.json").write_text(
    json.dumps(
        {
            "min_matched_pairs": min_matched,
            "bif_xyz_tol_mm": BIF_TOL_MM,
            "voxel_spacing_by_scan": {sid: public_scans[sid]["voxel_spacing_mm"] for sid, _, _, _ in COHORT},
            "predictions": gt_predictions,
        },
        indent=2,
    ) + "\n",
    encoding="utf-8",
    newline="\n",
)

# Write solution/solve.sh (Harbor --agent oracle delivery script)
oracle_payload = json.dumps({"predictions": gt_predictions}, indent=2)
solve_sh = (
    "#!/usr/bin/env bash\n"
    "# Harbor reference oracle delivery script (excluded from agent container image).\n"
    "set -euo pipefail\n"
    'workspace="${VLE_WORKSPACE_DIR:-/workspace}"\n'
    'mkdir -p "$workspace"\n'
    "cat <<'EOF' > \"$workspace/answer.json\"\n"
    f"{oracle_payload}\n"
    "EOF\n"
)
(TASK / "solution/solve.sh").write_text(solve_sh, encoding="utf-8", newline="\n")

# Write authoring/provenance.json (< 2000 chars!)
prov_obj = {
    "dataset": "UNC CASILab / ITKTubeTK 3T Brain TOF-MRA Database of Healthy Volunteers",
    "citation": "Bullitt et al., Acad Radiol 12:1232-1240 (2005); Insight Journal Handle 1926/594",
    "url": "https://data.kitware.com/#collection/591086ee8d777f16d01e0724",
    "license": "CC-BY-4.0 (https://www.insight-journal.org/browse/publication/314)",
    "selection_rule": "Deterministic anatomical extraction on 4 subjects (Normal-002/003/006/010; intracranial slices z_raw>=34 strictly above orbits/face for strict_zero_face). Retains single-entry arterial trees (|B(C)|=1 on z=0, >=2.3mm stem separation), distal cortical twigs (z>=32, arc>=44mm, unbroken MP4 lumen >=52/255), clean sister Y-bifurcations (arms >=15mm, post-split separation >=1.8mm), and proximate separate-stem pairs without solver-error filtering.",
    "subjects": prov_subjects,
}
(TASK / "authoring/provenance.json").write_text(json.dumps(prov_obj, indent=2) + "\n", encoding="utf-8", newline="\n")

# Write authoring/anti_cv_and_solvability_audit.json (< 2000 chars!)
audit_obj = {
    "total_query_pairs": tot_pairs,
    "sister_bifurcation_pairs": tot_sis,
    "separate_stem_pairs": tot_diff,
    "min_matched_required": min_matched,
    "bif_xyz_tol_mm": BIF_TOL_MM,
    "post_mp4_physical_solvability_proof": {
        "single_entry_tree_uniqueness": f"{tot_probes}/{tot_probes} probes belong to |B(C)|=1 trees crossing z=0 once (>=2.3mm anchor separation)",
        "min_3x3x3_lumen_intensity_u8": round(float(min(lumen_mins_all)), 1),
        "median_lumen_vs_parenchyma_u8": [round(float(np.median(lumen_meds_all)), 1), round(float(np.median(bg_meds_all)), 1)],
        "min_sister_post_split_separation_mm": round(float(min(rekiss_mins_all)), 2),
    },
    "anti_shortcut_and_classical_cv_baselines": {
        k: {"matched": v, "total": tot_pairs, "accuracy": round(v / tot_pairs, 4), "reward": int(v >= min_matched)}
        for k, v in baseline_hits.items()
    },
}
(TASK / "authoring/anti_cv_and_solvability_audit.json").write_text(json.dumps(audit_obj, indent=2) + "\n", encoding="utf-8", newline="\n")
print("provenance.json chars:", len((TASK / "authoring/provenance.json").read_text(encoding="utf-8")))
print("audit.json chars     :", len((TASK / "authoring/anti_cv_and_solvability_audit.json").read_text(encoding="utf-8")))
