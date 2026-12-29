You are given high-resolution (`512x512` RGB PNG) three-channel laser-scanning confocal immunofluorescence microscopy images from the Human Protein Atlas (HPA) capturing human cells stained for **six distinct, exclusively intranuclear subcellular protein compartments** (validated single-location proteins with Enhanced or Supported HPA reliability), anonymized as groups `A`, `B`, `C`, `D`, `E`, and `F`.

In every image, the three fluorescence channels are mapped directly to RGB (with independent per-channel percentile normalization per image to remove antibody exposure brightness bias):
- **Green (`G`)**: Target protein of interest (antibody-labeled)
- **Blue (`B`)**: Nuclear DNA (DAPI staining)
- **Red (`R`)**: Microtubules (cytoskeletal reference)

All **34 images** (18 labeled references + 16 unlabeled queries) represent **34 globally distinct human protein genes** (zero gene overlap and zero antibody overlap across the entire dataset). Three labeled reference images are provided per intranuclear compartment (`A_1.png`–`A_3.png` through `F_1.png`–`F_3.png`). The 16 unlabeled query images (`q_01.png` through `q_16.png`) are randomly shuffled with **non-uniform class counts** across groups `A`–`F`.

Classify every query image (`q_01` through `q_16`) into its corresponding intranuclear subcellular compartment (`"A"`, `"B"`, `"C"`, `"D"`, `"E"`, or `"F"`) based on the spatial topology and fine-grained distribution of the green target-protein signal relative to the blue DAPI-stained nuclei.

- Labeled reference images:
  - Group A: `/workspace/reference/A_1.png` through `/workspace/reference/A_3.png`
  - Group B: `/workspace/reference/B_1.png` through `/workspace/reference/B_3.png`
  - Group C: `/workspace/reference/C_1.png` through `/workspace/reference/C_3.png`
  - Group D: `/workspace/reference/D_1.png` through `/workspace/reference/D_3.png`
  - Group E: `/workspace/reference/E_1.png` through `/workspace/reference/E_3.png`
  - Group F: `/workspace/reference/F_1.png` through `/workspace/reference/F_3.png`
- Unlabeled query images: `/workspace/queries/q_01.png` through `/workspace/queries/q_16.png`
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
    "q_15": "<A|B|C|D|E|F>",
    "q_16": "<A|B|C|D|E|F>"
  }
}
```
