You are given three-channel high-content fluorescence microscopy fields of view (`640x512` RGB PNG) of MCF-7 breast cancer cells perturbed by small-molecule compounds spanning six distinct pharmacological Mechanisms of Action (MOAs), anonymized as groups `A`, `B`, `C`, `D`, `E`, and `F`.

In every image, the three fluorescence channels are mapped directly to the RGB channels (each channel independently percentile-normalized per image to remove plate-level illumination bias):
- **Red (`R`)**: F-actin cytoskeleton (phalloidin staining)
- **Green (`G`)**: Beta-tubulin microtubules
- **Blue (`B`)**: Nuclear DNA (DAPI staining)

Three labeled reference fields of view are provided for each MOA group (`A_1.png`–`A_3.png` through `F_1.png`–`F_3.png`). Fifteen unlabeled query fields of view (`q_01.png` through `q_15.png`) are drawn from **chemically distinct compounds (globally disjoint from all reference compounds) and, within each MOA class, from different experimental plates than that class's reference fields** (with non-uniform class counts across queries, randomly shuffled).

Classify every query field of view (`q_01` through `q_15`) into its corresponding MOA group (`"A"`, `"B"`, `"C"`, `"D"`, `"E"`, or `"F"`).

- Labeled reference images:
  - Group A: `/workspace/reference/A_1.png` through `/workspace/reference/A_3.png`
  - Group B: `/workspace/reference/B_1.png` through `/workspace/reference/B_3.png`
  - Group C: `/workspace/reference/C_1.png` through `/workspace/reference/C_3.png`
  - Group D: `/workspace/reference/D_1.png` through `/workspace/reference/D_3.png`
  - Group E: `/workspace/reference/E_1.png` through `/workspace/reference/E_3.png`
  - Group F: `/workspace/reference/F_1.png` through `/workspace/reference/F_3.png`
- Unlabeled query images: `/workspace/queries/q_01.png` through `/workspace/queries/q_15.png`
- Output file: `/workspace/answer.json`

Write a JSON object to `/workspace/answer.json` with this exact schema:

```json
{
  "predictions": {
    "q_01": "<A|B|C|D|E|F>",
    "q_02": "<A|B|C|D|E|F>",
    "q_03": "<A|B|C|D|E|F>",
    "q_04": "<A|B|C|D|E|F>",
    "q_05": "<A|B|C|D|E|F>",
    "q_06": "<A|B|C|D|E|F>",
    "q_07": "<A|B|C|D|E|F>",
    "q_08": "<A|B|C|D|E|F>",
    "q_09": "<A|B|C|D|E|F>",
    "q_10": "<A|B|C|D|E|F>",
    "q_11": "<A|B|C|D|E|F>",
    "q_12": "<A|B|C|D|E|F>",
    "q_13": "<A|B|C|D|E|F>",
    "q_14": "<A|B|C|D|E|F>",
    "q_15": "<A|B|C|D|E|F>"
  }
}
```
