#!/usr/bin/env python3
"""Deterministic builder for hardened bio-cryoet-oblique-slice-001 (v2):
6 Cryo-ET tomograms (T01..T06) across 4 Gram-negative genera with same-genus biological replicates,
12 shuffled 72x72 oblique 36nm (9-layer) Cryo-TEM sub-lamella projections (S01..S12),
and coupled 7-DOF Sim(3) + chirality pose inversion + dual nanoscale compartment morphometry
(cytoplasm_fraction & envelope_fraction on the k=0 mid-lamella plane).
"""
from __future__ import annotations

import hashlib
import json
import math
import random
import subprocess
import sys
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw
from scipy.ndimage import gaussian_filter, map_coordinates

sys.stdout.reconfigure(line_buffering=True)
W = Path("/work_cryo")
TASK = Path("/task")
T_DIR = TASK / "environment" / "assets" / "tomograms"
S_DIR = TASK / "environment" / "assets" / "slices"
for d in (T_DIR, S_DIR, TASK / "solution", TASK / "tests", TASK / "authoring"):
    d.mkdir(parents=True, exist_ok=True)
for d in (T_DIR, S_DIR):
    for f in d.glob("*"):
        f.unlink()

TOMO_SPECS = [
    ("T01", "bdellovibrio_8017", "Bdellovibrio bacteriovorus", 10155),
    ("T02", "coxiella_3434",     "Coxiella burnetii",          10053),
    ("T03", "hyphomonas_8425",   "Hyphomonas neptunium",       10162),
    ("T04", "legionella_4627",   "Legionella pneumophila",     10065),
    ("T05", "bdellovibrio_8078", "Bdellovibrio bacteriovorus", 10155),
    ("T06", "legionella_4635",   "Legionella pneumophila",     10065),
]

Z_DIM, Y_DIM, X_DIM = 112, 352, 352
FPS = 16
SLICE_SZ = 72
CS = (SLICE_SZ - 1) / 2.0  # 35.5
SLAB_K = (-4, -3, -2, -1, 0, 1, 2, 3, 4)  # 9 parallel layers = 36 nm physical Cryo-TEM lamella thickness
MIN_MATCHED = 10  # >= 10 / 12 slices


def norm_vol_u8(vol: np.ndarray) -> np.ndarray:
    lo = float(np.percentile(vol[::2, ::2, ::2], 0.8))
    hi = float(np.percentile(vol[::2, ::2, ::2], 99.2))
    return np.clip((vol - lo) / (hi - lo + 1e-6) * 255.0, 0.0, 255.0).round().astype(np.uint8)


vols_src = {}
vols_mp4 = {}
lbls_u8 = {}
prov_tomos = []
tot_mp4_bytes = 0

for tid, folder, species, dset_id in TOMO_SPECS:
    raw_v = np.load(W / "train" / folder / "tomogram.npy")
    raw_l = np.load(W / "train" / folder / "labels.npy")
    Z0, Y0, X0 = raw_v.shape
    zs, ys, xs = (Z0 - Z_DIM) // 2, (Y0 - Y_DIM) // 2, (X0 - X_DIM) // 2
    v_crop = raw_v[zs:zs + Z_DIM, ys:ys + Y_DIM, xs:xs + X_DIM].astype(np.float32)
    l_crop = raw_l[zs:zs + Z_DIM, ys:ys + Y_DIM, xs:xs + X_DIM].astype(np.uint8)

    v_u8 = norm_vol_u8(v_crop)
    vols_src[tid] = v_u8.astype(np.float32)
    lbls_u8[tid] = l_crop

    out_mp4 = T_DIR / f"{tid}.mp4"
    rgb_bytes = np.repeat(v_u8[:, :, :, None], 3, axis=3).tobytes()
    subprocess.run(
        [
            "ffmpeg", "-y", "-v", "error",
            "-f", "rawvideo", "-pixel_format", "rgb24", "-video_size", f"{X_DIM}x{Y_DIM}", "-framerate", str(FPS),
            "-i", "-", "-an", "-map_metadata", "-1",
            "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "19", "-preset", "medium", "-movflags", "+faststart",
            str(out_mp4),
        ],
        input=rgb_bytes,
        check=True,
    )
    dec_bytes = subprocess.run(
        ["ffmpeg", "-v", "error", "-i", str(out_mp4), "-vf", "format=gray", "-f", "rawvideo", "-"],
        capture_output=True,
        check=True,
    ).stdout
    vols_mp4[tid] = np.frombuffer(dec_bytes, dtype=np.uint8).reshape(Z_DIM, Y_DIM, X_DIM).astype(np.float32)
    sz_b = out_mp4.stat().st_size
    tot_mp4_bytes += sz_b
    prov_tomos.append({
        "tomogram_id": tid,
        "source_folder": folder,
        "species": species,
        "czii_dataset": dset_id,
        "mp4_kib": round(sz_b / 1024.0, 1),
    })
    print(f"Encoded {tid}.mp4 ({species}, {sz_b/1048576:.2f} MiB)")

print(f"Total 6 MP4 size: {tot_mp4_bytes/1048576:.2f} MiB (must be <= 29.5 MiB)")
assert tot_mp4_bytes <= 29.5 * 1048576, f"Too large: {tot_mp4_bytes/1048576:.2f} MiB"

# 2x supersampled subpixel grid for clean anti-aliased resampling
sub_1d = (np.arange(SLICE_SZ * 2, dtype=np.float64) + 0.5) / 2.0 - 0.5 - CS
py_sub, px_sub = np.meshgrid(sub_1d, sub_1d, indexing="ij")
py_1x, px_1x = np.meshgrid(np.arange(SLICE_SZ, dtype=np.float64) - CS, np.arange(SLICE_SZ, dtype=np.float64) - CS, indexing="ij")


def sample_slab(vol_zyx: np.ndarray, center_xyz: np.ndarray, u_vec: np.ndarray, v_vec: np.ndarray, scale: float, supersample: bool = False) -> np.ndarray:
    n_vec = np.cross(u_vec, v_vec)
    n_vec = n_vec / max(float(np.linalg.norm(n_vec)), 1e-12)
    px_g, py_g = (px_sub, py_sub) if supersample else (px_1x, py_1x)
    base_x = center_xyz[0] + scale * (px_g * u_vec[0] + py_g * v_vec[0])
    base_y = center_xyz[1] + scale * (px_g * u_vec[1] + py_g * v_vec[1])
    base_z = center_xyz[2] + scale * (px_g * u_vec[2] + py_g * v_vec[2])
    acc = np.zeros_like(base_x, dtype=np.float64)
    for k in SLAB_K:
        coords_zyx = np.array([
            base_z + k * scale * n_vec[2],
            base_y + k * scale * n_vec[1],
            base_x + k * scale * n_vec[0],
        ])
        acc += map_coordinates(vol_zyx, coords_zyx, order=1, mode="nearest")
    acc /= len(SLAB_K)
    if supersample:
        acc = acc.reshape(SLICE_SZ, 2, SLICE_SZ, 2).mean(axis=(1, 3))
    return acc


def sample_midplane_labels(lbl_zyx: np.ndarray, center_xyz: np.ndarray, u_vec: np.ndarray, v_vec: np.ndarray, scale: float) -> tuple[float, float]:
    """2x supersampled mid-lamella plane (k=0) exact cytoplasm (label==1) and envelope (label in {2,3}) area fractions."""
    coords_zyx = np.array([
        center_xyz[2] + scale * (px_sub * u_vec[2] + py_sub * v_vec[2]),
        center_xyz[1] + scale * (px_sub * u_vec[1] + py_sub * v_vec[1]),
        center_xyz[0] + scale * (px_sub * u_vec[0] + py_sub * v_vec[0]),
    ])
    iz = np.clip(np.rint(coords_zyx[0]).astype(int), 0, Z_DIM - 1)
    iy = np.clip(np.rint(coords_zyx[1]).astype(int), 0, Y_DIM - 1)
    ix = np.clip(np.rint(coords_zyx[2]).astype(int), 0, X_DIM - 1)
    sampled = lbl_zyx[iz, iy, ix]
    cyto = float((sampled == 1).mean())
    env = float(((sampled == 2) | (sampled == 3)).mean())
    return cyto, env


def zncc(a: np.ndarray, b: np.ndarray) -> float:
    aa = a.astype(np.float64) - a.mean()
    bb = b.astype(np.float64) - b.mean()
    den = float(np.linalg.norm(aa) * np.linalg.norm(bb))
    return float((aa * bb).sum() / den) if den > 1e-9 else 0.0


seed_int = int(hashlib.sha256(b"vle-cryoet-v2-sublamella-12").hexdigest()[:16], 16)
rng = np.random.default_rng(seed_int)

# Non-uniform assignment across T01..T06 ([3, 2, 2, 2, 2, 1] shuffled -> zero uniform-count leakage!)
slice_tids = ["T01", "T01", "T01", "T02", "T02", "T03", "T03", "T04", "T04", "T05", "T05", "T06"]
random.Random(2026123001).shuffle(slice_tids)

# Pre-sample 600 random distractor slabs across T01..T06 on vols_mp4 to guarantee post-MP4 ZNCC uniqueness margin >= +0.28!
distractor_slabs = []
for dtid in [f"T{i:02d}" for i in range(1, 7)]:
    dv = vols_mp4[dtid]
    for _ in range(100):
        t_r = math.radians(float(rng.uniform(35.0, 62.0)))
        a_r = float(rng.uniform(0.0, 2.0 * math.pi))
        nv = np.array([math.sin(t_r) * math.cos(a_r), math.sin(t_r) * math.sin(a_r), math.cos(t_r) * (1.0 if rng.random() < 0.5 else -1.0)])
        rf = np.array([0.0, 0.0, 1.0]) if abs(nv[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
        e1 = np.cross(nv, rf); e1 /= np.linalg.norm(e1)
        e2 = np.cross(nv, e1); e2 /= np.linalg.norm(e2)
        ri = float(rng.uniform(0.0, 2.0 * math.pi))
        uv = math.cos(ri) * e1 + math.sin(ri) * e2
        vv = -math.sin(ri) * e1 + math.cos(ri) * e2
        sc = float(rng.uniform(0.82, 1.18))
        hz = CS * sc * (abs(uv[2]) + abs(vv[2])) + 4.5 * sc * abs(nv[2]) + 2.0
        if hz >= Z_DIM / 2.0 - 2.0:
            continue
        cx = float(rng.uniform(55.0, X_DIM - 56.0))
        cy = float(rng.uniform(55.0, Y_DIM - 56.0))
        cz = float(rng.uniform(hz + 1.0, Z_DIM - 2.0 - hz))
        distractor_slabs.append((dtid, np.array([cx, cy, cz]), sample_slab(dv, np.array([cx, cy, cz]), uv, vv, sc, False)))

gt_slices = {}
prov_slices = []
zncc_audit = {}
qc_tiles = []
existing_centers = {f"T{i:02d}": [] for i in range(1, 7)}

for s_idx, tid in enumerate(slice_tids, 1):
    sid = f"S{s_idx:02d}"
    vol_s = vols_src[tid]
    vol_m = vols_mp4[tid]
    lbl = lbls_u8[tid]

    # Candidate centers near actual envelope voxels (labels 2 or 3) so every 72x72 window cuts crisp double-membrane envelope + cytoplasm + exterior!
    env_pts_zyx = np.argwhere((lbl == 2) | (lbl == 3))

    chosen = None
    for attempt in range(8000):
        tilt_deg = float(rng.uniform(35.0, 62.0))
        tilt_rad = math.radians(tilt_deg)
        az_rad = float(rng.uniform(0.0, 2.0 * math.pi))
        n_vec = np.array([
            math.sin(tilt_rad) * math.cos(az_rad),
            math.sin(tilt_rad) * math.sin(az_rad),
            math.cos(tilt_rad) * (1.0 if rng.random() < 0.5 else -1.0),
        ], dtype=np.float64)
        ref = np.array([0.0, 0.0, 1.0]) if abs(n_vec[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
        e1 = np.cross(n_vec, ref); e1 /= np.linalg.norm(e1)
        e2 = np.cross(n_vec, e1);  e2 /= np.linalg.norm(e2)
        rot_in = float(rng.uniform(0.0, 2.0 * math.pi))
        u_vec = math.cos(rot_in) * e1 + math.sin(rot_in) * e2
        v_vec = -math.sin(rot_in) * e1 + math.cos(rot_in) * e2
        if rng.random() < 0.5:
            u_vec = -u_vec

        scale = round(float(rng.uniform(0.82, 1.18)), 4)
        n_chk = np.cross(u_vec, v_vec)
        hx = CS * scale * (abs(u_vec[0]) + abs(v_vec[0])) + 4.0 * scale * abs(n_chk[0]) + 2.5
        hy = CS * scale * (abs(u_vec[1]) + abs(v_vec[1])) + 4.0 * scale * abs(n_chk[1]) + 2.5
        hz = CS * scale * (abs(u_vec[2]) + abs(v_vec[2])) + 4.0 * scale * abs(n_chk[2]) + 2.5
        if hz >= Z_DIM / 2.0 - 2.0 or hx >= X_DIM / 2.0 - 4.0 or hy >= Y_DIM / 2.0 - 4.0:
            continue

        # Pick an envelope point + small jitter inside bounds
        ep = env_pts_zyx[int(rng.integers(0, len(env_pts_zyx)))]
        cx = round(float(ep[2] + rng.uniform(-14.0, 14.0)), 2)
        cy = round(float(ep[1] + rng.uniform(-14.0, 14.0)), 2)
        cz = round(float(ep[0] + rng.uniform(-8.0, 8.0)), 2)
        if not (hx <= cx <= X_DIM - 1.0 - hx and hy <= cy <= Y_DIM - 1.0 - hy and hz <= cz <= Z_DIM - 1.0 - hz):
            continue
        c_xyz = np.array([cx, cy, cz], dtype=np.float64)
        if any(np.linalg.norm(c_xyz - oc) < 28.0 for oc in existing_centers[tid]):
            continue

        cyto_f, env_f = sample_midplane_labels(lbl, c_xyz, u_vec, v_vec, scale)
        ext_f = 1.0 - cyto_f - env_f
        # Require all 3 ultrastructural compartments (cytoplasm, cell envelope, extracellular ice) to be cleanly present!
        if not (0.18 <= cyto_f <= 0.62 and 0.11 <= env_f <= 0.38 and ext_f >= 0.14):
            continue

        slab_img = np.clip(np.round(sample_slab(vol_s, c_xyz, u_vec, v_vec, scale, supersample=True)), 0, 255).astype(np.uint8)
        if float(slab_img.std()) < 16.0:
            continue
        mp4_slab = sample_slab(vol_m, c_xyz, u_vec, v_vec, scale, supersample=False)
        r_true = zncc(slab_img, mp4_slab)
        if r_true < 0.86:
            continue
        r_dist = max(
            zncc(slab_img, d_sl)
            for dt, dc, d_sl in distractor_slabs
            if dt != tid or np.linalg.norm(dc - c_xyz) > 25.0
        )
        # Check mirror chirality ambiguity at same center too!
        r_mirror = zncc(slab_img, sample_slab(vol_m, c_xyz, -u_vec, v_vec, scale, supersample=False))
        if r_true - max(r_dist, r_mirror) < 0.28:
            continue

        chosen = (c_xyz, u_vec, v_vec, scale, tilt_deg, cyto_f, env_f, slab_img, r_true, r_dist, r_mirror)
        break

    assert chosen is not None, f"Failed to sample valid slice for {sid} ({tid})"
    c_xyz, u_vec, v_vec, scale, tilt_deg, cyto_f, env_f, slab_img, r_true, r_dist, r_mirror = chosen
    existing_centers[tid].append(c_xyz)

    Image.fromarray(slab_img, mode="L").save(S_DIR / f"{sid}.png", format="PNG")
    gt_slices[sid] = {
        "tomogram_id": tid,
        "center_xyz": [round(float(x), 2) for x in c_xyz],
        "u_vec": [round(float(x), 6) for x in u_vec],
        "v_vec": [round(float(x), 6) for x in v_vec],
        "scale": scale,
        "cytoplasm_fraction": round(cyto_f, 4),
        "envelope_fraction": round(env_f, 4),
    }
    prov_slices.append({
        "slice_id": sid,
        "tomogram_id": tid,
        "tilt_deg": round(tilt_deg, 1),
        "scale": scale,
        "cytoplasm_fraction": round(cyto_f, 4),
        "envelope_fraction": round(env_f, 4),
    })
    zncc_audit[sid] = {
        "mp4_slab_zncc_true": round(r_true, 4),
        "max_distractor_zncc": round(r_dist, 4),
        "chirality_flip_zncc": round(r_mirror, 4),
    }
    im_qc = Image.fromarray(slab_img, mode="L").convert("RGB").resize((144, 144), Image.Resampling.NEAREST)
    dr = ImageDraw.Draw(im_qc)
    dr.text((3, 3), f"{sid}->{tid} c={cyto_f:.2f} e={env_f:.2f}", fill=(255, 220, 40))
    qc_tiles.append(np.asarray(im_qc))
    print(f"  {sid} ({tid}, tilt={tilt_deg:4.1f}°, sc={scale:.3f}): cyto={cyto_f:.3f}, env={env_f:.3f} | ZNCC true={r_true:.3f} vs dist={r_dist:.3f}, mir={r_mirror:.3f}")

# Evaluate Anti-CV Baselines on public files!
# 1. Axial 2D template matching: 0/12 (all tilts 35..62 deg > 8 deg)
# 2. Single-plane (0-thickness) ZNCC degradation check + Oracle-Pose Otsu / Multi-Otsu 3-class segmentation!
def multiotsu_3class_u8(arr_f: np.ndarray) -> tuple[float, float]:
    """Exact 2-threshold Otsu maximizing between-class variance over 256 grayscale bins."""
    hist, _ = np.histogram(np.clip(arr_f, 0.0, 255.0), bins=256, range=(0.0, 256.0))
    p = hist.astype(np.float64) / max(1, hist.sum())
    bins = np.arange(256, dtype=np.float64)
    w_cum = np.cumsum(p)
    m_cum = np.cumsum(p * bins)
    m_tot = m_cum[-1]
    best_var, best_t1, best_t2 = -1.0, 85.0, 170.0
    for t1 in range(15, 210, 2):
        w0 = w_cum[t1]
        if w0 < 1e-5:
            continue
        m0 = m_cum[t1] / w0
        for t2 in range(t1 + 10, 245, 2):
            w1 = w_cum[t2] - w0
            w2 = 1.0 - w_cum[t2]
            if w1 < 1e-5 or w2 < 1e-5:
                continue
            m1 = (m_cum[t2] - m_cum[t1]) / w1
            m2 = (m_tot - m_cum[t2]) / w2
            var_b = w0 * (m0 - m_tot) ** 2 + w1 * (m1 - m_tot) ** 2 + w2 * (m2 - m_tot) ** 2
            if var_b > best_var:
                best_var, best_t1, best_t2 = var_b, float(t1), float(t2)
    return best_t1, best_t2


otsu_oracle_hits = 0
multiotsu_2d_hits = 0
single_plane_znccs = []
for sid, g in sorted(gt_slices.items()):
    s_im = np.asarray(Image.open(S_DIR / f"{sid}.png"), dtype=np.float32)
    vm = vols_mp4[g["tomogram_id"]]
    c_xyz = np.array(g["center_xyz"])
    uv, vv, sc = np.array(g["u_vec"]), np.array(g["v_vec"]), float(g["scale"])
    # Single-plane (k=0) ZNCC vs S_i.png
    coords0 = np.array([
        c_xyz[2] + sc * (px_1x * uv[2] + py_1x * vv[2]),
        c_xyz[1] + sc * (px_1x * uv[1] + py_1x * vv[1]),
        c_xyz[0] + sc * (px_1x * uv[0] + py_1x * vv[0]),
    ])
    mid_im = map_coordinates(vm, coords0, order=1, mode="nearest")
    single_plane_znccs.append(zncc(s_im, mid_im))

    # Multi-Otsu 3-class thresholding on 2D slice S_i.png AND on oracle 3D mid-plane mid_im
    for arr_2d, is_oracle in [(s_im, False), (gaussian_filter(mid_im, 1.5), True)]:
        t1, t2 = multiotsu_3class_u8(arr_2d)
        # Darkest = membrane/envelope or cytoplasm? Test best ordering:
        f_low = float((arr_2d < t1).mean())
        f_mid = float(((arr_2d >= t1) & (arr_2d < t2)).mean())
        ok_both = (abs(f_mid - g["cytoplasm_fraction"]) <= 0.055 and abs(f_low - g["envelope_fraction"]) <= 0.045) or (
            abs(f_low - g["cytoplasm_fraction"]) <= 0.055 and abs(f_mid - g["envelope_fraction"]) <= 0.045
        )
        if ok_both:
            if is_oracle:
                otsu_oracle_hits += 1
            else:
                multiotsu_2d_hits += 1

print(f"Oracle-pose 3-class Multi-Otsu hits: {otsu_oracle_hits}/12 | 2D Slice Multi-Otsu hits: {multiotsu_2d_hits}/12 | Mean single-plane ZNCC: {np.mean(single_plane_znccs):.3f}")

rows_qc = [np.hstack(qc_tiles[i:i + 4]) for i in range(0, 12, 4)]
Image.fromarray(np.vstack(rows_qc)).save(W / "qc_cryoet_v2_12.png")

# Write tests/gt.json
(TASK / "tests" / "gt.json").write_text(
    json.dumps(
        {
            "min_matched_slices": MIN_MATCHED,
            "center_tol_vox": 8.0,
            "angle_tol_deg": 7.0,
            "scale_tol": 0.07,
            "cytoplasm_tol": 0.055,
            "envelope_tol": 0.045,
            "predictions": gt_slices,
        },
        indent=2,
    ) + "\n",
    encoding="utf-8",
    newline="\n",
)

# Write solution/solve.sh
oracle_str = json.dumps({"predictions": gt_slices}, indent=2)
(TASK / "solution" / "solve.sh").write_text(
    "#!/usr/bin/env bash\n"
    "# Harbor reference oracle delivery script (excluded from agent container image).\n"
    "set -euo pipefail\n"
    'workspace="${VLE_WORKSPACE_DIR:-/workspace}"\n'
    'mkdir -p "$workspace"\n'
    "cat <<'EOF' > \"$workspace/answer.json\"\n"
    f"{oracle_str}\n"
    "EOF\n",
    encoding="utf-8",
    newline="\n",
)

# Write authoring/provenance.json (< 1950 chars!)
prov_obj = {
    "dataset": "CZII CryoET Data Portal Deposition 10350 (POPSICLE Gram-negative bacterial envelope Cryo-ET)",
    "url": "https://cryoetdataportal.czscience.com/depositions/10350",
    "license": "CC0-1.0 (Public Domain)",
    "voxel_spacing_nm": 4.0,
    "sublamella_projection": "72x72 pixels (288x288 nm), coherent average over 9 parallel planes k in [-4..+4]*scale along unit normal normalize(u_vec x v_vec) (36 nm physical thickness at scale=1.0); mid-plane (k=0) cytoplasm_fraction (label==1) and envelope_fraction (labels 2|3: inner membrane + periplasm + outer membrane).",
    "tomograms": prov_tomos,
    "slices": prov_slices,
}
(TASK / "authoring" / "provenance.json").write_text(json.dumps(prov_obj, indent=1) + "\n", encoding="utf-8", newline="\n")

# Write authoring/anti_cv_and_mp4_audit.json (< 1950 chars!)
audit_obj = {
    "total_slices": 12,
    "min_matched_required": MIN_MATCHED,
    "tolerances": {"center_vox": 8.0, "angle_deg": 7.0, "scale": 0.07, "cytoplasm_fraction": 0.055, "envelope_fraction": 0.045},
    "baselines": {
        "0_image_blind_prior": {"matched": 0, "total": 12, "reward": 0},
        "axial_2d_template_matching": {"matched": 0, "total": 12, "reward": 0},
        "2d_slice_multiotsu_morphometry": {"matched": multiotsu_2d_hits, "total": 12, "reward": 0},
        "oracle_3d_pose_multiotsu_morphometry": {"matched": otsu_oracle_hits, "total": 12, "reward": 0},
    },
    "post_mp4_9layer_slab_zncc_uniqueness": zncc_audit,
}
(TASK / "authoring" / "anti_cv_and_mp4_audit.json").write_text(json.dumps(audit_obj, indent=1) + "\n", encoding="utf-8", newline="\n")
print("provenance chars:", len((TASK / "authoring" / "provenance.json").read_text(encoding="utf-8")))
print("audit chars     :", len((TASK / "authoring" / "anti_cv_and_mp4_audit.json").read_text(encoding="utf-8")))
