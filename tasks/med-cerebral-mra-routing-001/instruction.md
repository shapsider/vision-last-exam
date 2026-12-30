You are given **4 three-dimensional 3T Time-of-Flight Magnetic Resonance Angiography (3D TOF-MRA) intracranial axial brain scan videos** (`/workspace/scans/S1.mp4` through `/workspace/scans/S4.mp4`, each `320x320`, `16 fps`, `92` contiguous axial slices `z = 0..91` progressing from inferior `z = 0` to superior `z = 91`, `5.75 s`, silent) together with `/workspace/probes.json`.

### Anatomical & Coordinate Specification
In each 3D TOF-MRA scan (`S1`–`S4`), voxel coordinates `[x, y, z]` are 0-indexed:
- `x` rightward in `[0, 319]` (column index of video frame)
- `y` downward in `[0, 319]` (row index of video frame)
- `z` axial frame index in `[0, 91]` (`z = 0` is the first video frame superior to the Circle of Willis; `z = 91` is the superior cortical convexity)
- Physical voxel spacing is anisotropic `[0.5134, 0.5134, 0.8000]` mm (`dx, dy, dz`), recorded in `/workspace/probes.json`.

For each scan `S1`–`S4`, `/workspace/probes.json` provides:
1. **`frame_0_anchors`** (`S1`: `"A01"`–`"A84"`, `S2`: `"A01"`–`"A106"`, `S3`: `"A01"`–`"A87"`, `S4`: `"A01"`–`"A71"`, shuffled): unbiased bright vascular cross-sections on the inferior entry slice `z = 0`. **Neuroradiological constraint:** In non-contrast 3D TOF-MRA, `frame_0_anchors` pools **both** ascending intracranial arterial trunks (ACA, MCA, PCA stems) **and** bright venous distractors (dural venous sinuses, superficial cortical veins, and deep cerebral veins). Cortical arteries frequently cross over or course alongside veins and adjacent arterial trunks (`X-crossings`) without intraluminal confluence.
2. **`distal_probes`** (`56` distal cortical arterial tips: `S1` `P01`–`P11`, `S2` `P01`–`P20`, `S3` `P01`–`P11`, `S4` `P01`–`P14`): `[x, y, z]` integer coordinates (`z` in `[32, 89]`), each belonging to a continuous arterial tree entering `z = 0` at a unique arterial anchor.
3. **`query_pairs`** (`42` coupled branch pairs: `S1_Q01`–`S1_Q09`, `S2_Q01`–`S2_Q14`, `S3_Q01`–`S3_Q07`, `S4_Q01`–`S4_Q12`): `{"probe_a": "P..", "probe_b": "P.."}` within each scan. Shared probes couple stem and junction assignments globally across each scan's vascular forest.

### Task & Scoring Criteria (Binary `{0, 1}`)
Reconstruct the continuous retrograde 3D intraluminal arterial trees from `distal_probes` down to `z = 0`—distinguishing true **3D arterial Y-bifurcations** (`1` parent arterial lumen dividing into `2` daughter arterial branches) from non-communicating **3D X-crossings** (arteries passing over/under cortical veins, dural venous sinuses, or neighboring arterial trunks). For every query pair ID across `S1`–`S4` (`42` total), report:
1. **`stem_a`**: exact string ID from that scan's `frame_0_anchors` (`"A01"`, `"A02"`, ...) for the feeding arterial entry stem of `probe_a` at `z = 0`.
2. **`stem_b`**: exact string ID from that scan's `frame_0_anchors` for the feeding arterial entry stem of `probe_b` at `z = 0`.
3. **`bif_xyz`**:
   - If `stem_a == stem_b` (co-arborizing sister branches from the same Frame-0 arterial stem): a 3-element list `[x_bif, y_bif, z_bif]` of finite numbers (`x_bif` in `[0, 319]`, `y_bif` in `[0, 319]`, `z_bif` in `[0, 91]`) giving the voxel coordinates of their **Lowest Common Ancestor (most distal shared) 3D arterial Y-bifurcation**.
   - If `stem_a != stem_b` (branches fed by two distinct Frame-0 arterial stems): `null`.

*(Schema rule: predictions where `stem_a == stem_b` has `bif_xyz = null`, or where `stem_a != stem_b` has non-`null` `bif_xyz`, are schema-invalid and receive `reward = 0`.)*

A query pair is counted as matched if and only if:
- `stem_a` and `stem_b` both match the ground-truth Frame-0 feeding arterial stems for `probe_a` and `probe_b`, **and**
- When `stem_a != stem_b`, `bif_xyz` is `null`; when `stem_a == stem_b`, physical 3D Euclidean distance under anisotropic voxel spacing `(dx, dy, dz) = (0.5134, 0.5134, 0.8000)` mm satisfies:
  `sqrt(((x_pred - x_gt) * dx)^2 + ((y_pred - y_gt) * dy)^2 + ((z_pred - z_gt) * dz)^2) <= 4.5` mm.

A submission passes (**`reward = 1`**) if and only if **all `42` query pair records are schema-valid** and **at least `34` of the `42` pairs** (`>= 34 / 42`) are simultaneously matched (`reward = 0` otherwise).

### Output Schema (`/workspace/answer.json`)
Write `/workspace/answer.json` as UTF-8 JSON containing only the top-level key `"predictions"` mapping all `42` query pair IDs (synthetic placeholder values shown below):

```json
{
  "predictions": {
    "S1_Q01": {
      "stem_a": "A01",
      "stem_b": "A01",
      "bif_xyz": [160.0, 160.0, 45.0]
    },
    "S1_Q02": {
      "stem_a": "A02",
      "stem_b": "A05",
      "bif_xyz": null
    }
  }
}
```
*(Include all 42 query pair IDs from `/workspace/probes.json` under `"predictions"`; do not include duplicate keys, extra fields, `NaN`, or `Infinity`.)*
