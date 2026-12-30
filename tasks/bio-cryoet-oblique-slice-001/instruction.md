You are given **6 three-dimensional cryo-electron tomography (Cryo-ET) Z-stack videos** (`/workspace/tomograms/T01.mp4` through `/workspace/tomograms/T06.mp4`, each `352x352`, `16 fps`, `112` contiguous axial slices `z = 0..111`, `7.0 s`, silent, isotropic `4.0 nm` voxel spacing) of intact Gram-negative bacterial cells, together with **12 shuffled oblique 2D Cryo-TEM sub-lamella projections** (`/workspace/slices/S01.png` through `/workspace/slices/S12.png`, each `72x72` 8-bit grayscale PNG, with non-uniform counts across `T01`–`T06`).

Each query micrograph `S01`–`S12` was physically projected across a **9-layer (`36 nm` at `scale = 1.0`) oblique sub-lamella** (`35°–62°` tilt relative to the axial Z-stack, with arbitrary in-plane rotation, isotropic scale, and display chirality) lying strictly inside one of the six tomograms `T01`–`T06`.

### Exact 3D Sub-Lamella Projection & Dual-Compartment Morphometry Convention
Voxel coordinates `(x, y, z)` in each tomogram are 0-indexed:
- `x` rightward in `[0, 351]` (column index of video frame)
- `y` downward in `[0, 351]` (row index of video frame)
- `z` axial frame index in `[0, 111]` (`0` = first video frame, `111` = final video frame)

For a `72x72` sub-lamella micrograph with center offset `c_s = 35.5` and unit plane normal `n_vec = (u_vec x v_vec) / ||u_vec x v_vec||`, pixel `(px, py)` (`px` rightward in `[0, 71]`, `py` downward in `[0, 71]`) averages the 3D tomogram density over `9` parallel planes `k in {-4, -3, -2, -1, 0, +1, +2, +3, +4}`:
- `p_k(px, py) = center_xyz + scale * ((px - 35.5) * u_vec + (py - 35.5) * v_vec + k * n_vec)`
- `I_slab(px, py) = (1 / 9) * sum_{k=-4..+4} V(p_k(px, py))`

For each query micrograph `S01`–`S12`, recover its 3D `Sim(3)` + chirality pose **and** the area fractions of both Gram-negative bacterial compartments evaluated on the **central mid-lamella plane (`k = 0`, `p_0(px, py)`)**:
- `tomogram_id`: `"T01"`, `"T02"`, `"T03"`, `"T04"`, `"T05"`, or `"T06"`
- `center_xyz`: `[cx, cy, cz]` in voxel coordinates (`[0, 351] x [0, 351] x [0, 111]`)
- `u_vec`: 3D unit vector `[ux, uy, uz]` pointing along increasing column `+px` (`||u_vec|| = 1`)
- `v_vec`: 3D unit vector `[vx, vy, vz]` pointing along increasing row `+py` (`||v_vec|| = 1`, `u_vec . v_vec = 0`; display reflection/chirality is encoded directly by the sign of `u_vec`)
- `scale`: isotropic step size in `[0.78, 1.25]` tomogram voxels per slice pixel
- `cytoplasm_fraction`: fraction in `[0.0, 1.0]` of the `72x72` mid-lamella plane (`k = 0`) occupied by the interior bacterial cytoplasm (strictly inside the inner cytoplasmic membrane)
- `envelope_fraction`: fraction in `[0.0, 1.0]` of the `72x72` mid-lamella plane (`k = 0`) occupied by the **Gram-negative cell envelope** (inner cytoplasmic membrane + periplasmic space + outer lipopolysaccharide membrane, excluding interior cytoplasm and extracellular ice/carbon background; `cytoplasm_fraction + envelope_fraction <= 1.0`)

### Scoring Criteria (Binary `{0, 1}`)
A slice `S01`–`S12` is counted as matched if and only if it simultaneously satisfies:
1. Exact `tomogram_id` match (`"T01"`–`"T06"`).
2. 3D Euclidean center error `||center_pred - center_gt||_2 <= 8.0` voxels (`32.0 nm`).
3. Valid orthonormal basis (`0.98 <= ||u_vec|| <= 1.02`, `0.98 <= ||v_vec|| <= 1.02`, `|(u_hat . v_hat)| <= 0.05`) with 3D angular errors `arccos(clip(u_hat . u_gt, -1, 1)) <= 7.0°` and `arccos(clip(v_hat . v_gt, -1, 1)) <= 7.0°`.
4. Absolute scale error `|scale_pred - scale_gt| <= 0.07`.
5. Mid-plane cytoplasm morphometry error `|cytoplasm_fraction_pred - cytoplasm_fraction_gt| <= 0.055`.
6. Mid-plane cell-envelope morphometry error `|envelope_fraction_pred - envelope_fraction_gt| <= 0.045`.

A submission passes (**`reward = 1`**) if and only if **all `12` slice records (`S01`–`S12`) are schema-valid** and **at least `10` of the `12` slices** (`>= 10 / 12`) are simultaneously matched (`reward = 0` otherwise).

### Output Schema (`/workspace/answer.json`)
Write `/workspace/answer.json` as UTF-8 JSON containing only `"predictions"` mapping all `12` keys `"S01"` through `"S12"` (synthetic placeholder values shown below):

```json
{
  "predictions": {
    "S01": {
      "tomogram_id": "T01",
      "center_xyz": [176.0, 176.0, 56.0],
      "u_vec": [1.0, 0.0, 0.0],
      "v_vec": [0.0, 0.707107, 0.707107],
      "scale": 1.0,
      "cytoplasm_fraction": 0.32,
      "envelope_fraction": 0.22
    }
  }
}
```
*(Include all 12 keys `"S01"` through `"S12"`; do not include duplicate keys, extra fields, `null`, `NaN`, or `Infinity`.)*
