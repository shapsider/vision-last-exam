You are given **12 silent, early-truncated brightfield time-lapse microscopy videos** (`/workspace/clips/clip_01.mp4` through `/workspace/clips/clip_12.mp4`, each `320x320`, `10 fps`, `90` frames / `9.0 s`, zero audio) capturing individual live bovine IVF embryos cultured in single-embryo MIRI time-lapse microwells.

Each original recording spans ~183–200 hours of biological development from Day 0 (zygote) through Day 7 (terminal developmental outcome), captured at 5- to 10-minute intervals (`991` to `2,198` raw frames depending on batch acquisition interval). Every clip provided in `/workspace/clips/` has been **uniformly resampled to 90 frames over the first 45% of its recording (~82–90 hours / ~Day 3.4–3.8 pre-compaction cleavage window, strictly prior to morula compaction and blastocyst cavitation/expansion)** and cropped to the interior circular microwell with all overlays removed. All 12 embryos undergo active early cleavage during the observed window (there are no trivial non-cleaving single-cell controls).

By analyzing subtle early morphokinetic cues visible within the pre-compaction cleavage window — including first/second/third cleavage synchrony, blastomere size symmetry, cytoplasmic fragmentation/extrusion, and pre-compaction blastomere packing — predict whether each embryo ultimately develops into an expanding/hatching blastocyst (`"blastocyst"`) or fails and degenerates (`"degenerate"`) by Day 7.

- Input videos: `/workspace/clips/clip_01.mp4` through `/workspace/clips/clip_12.mp4`
- Output file: `/workspace/answer.json`

Write a JSON object to `/workspace/answer.json` with this exact schema (keys must be exact `"clip_01"` through `"clip_12"` and values must be exact lowercase `"blastocyst"` or `"degenerate"`):

```json
{
  "predictions": {
    "clip_01": "<blastocyst|degenerate>",
    "clip_02": "<blastocyst|degenerate>",
    "clip_03": "<blastocyst|degenerate>",
    "clip_04": "<blastocyst|degenerate>",
    "clip_05": "<blastocyst|degenerate>",
    "clip_06": "<blastocyst|degenerate>",
    "clip_07": "<blastocyst|degenerate>",
    "clip_08": "<blastocyst|degenerate>",
    "clip_09": "<blastocyst|degenerate>",
    "clip_10": "<blastocyst|degenerate>",
    "clip_11": "<blastocyst|degenerate>",
    "clip_12": "<blastocyst|degenerate>"
  }
}
```
