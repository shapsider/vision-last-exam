You are given high-resolution (`384x384` RGB PNG, 40x brightfield) H&E-stained human breast cancer histopathology tissue patches centered on individual 10x Genomics Visium spatial transcriptomics capture spots. Each patch belongs to one of five mutually distinct, objectively sequenced molecular microenvironment states defined by canonical spatial gene-expression modules (high-depth UMI sequencing, purity margin >= +2.4 standard deviations over all other modules), anonymized as groups `A`, `B`, `C`, `D`, and `E`.

All patches are independently percentile white-balanced per RGB channel to remove slide-level staining intensity bias.

- **Labeled reference patches** (3 per molecular state, 15 total) are extracted from **tissue Section 1** at spatially disjoint locations (`>= 750` full-resolution pixels apart):
  - Group A: `/workspace/reference/A_1.png` through `/workspace/reference/A_3.png`
  - Group B: `/workspace/reference/B_1.png` through `/workspace/reference/B_3.png`
  - Group C: `/workspace/reference/C_1.png` through `/workspace/reference/C_3.png`
  - Group D: `/workspace/reference/D_1.png` through `/workspace/reference/D_3.png`
  - Group E: `/workspace/reference/E_1.png` through `/workspace/reference/E_3.png`
- **Unlabeled query patches** (15 total, randomly shuffled, with non-uniform class counts across groups) are extracted from an **independent physical tissue section (Section 2)** at spatially disjoint locations:
  - `/workspace/queries/q_01.png` through `/workspace/queries/q_15.png`

Infer the underlying spatial transcriptomics molecular state (`"A"`, `"B"`, `"C"`, `"D"`, or `"E"`) of every query patch (`q_01` through `q_15`) purely from its H&E cellular and stromal microarchitecture.

Write a JSON object to `/workspace/answer.json` with this exact schema:

```json
{
  "predictions": {
    "q_01": "<A|B|C|D|E>",
    "q_02": "<A|B|C|D|E>",
    "q_03": "<A|B|C|D|E>",
    "q_04": "<A|B|C|D|E>",
    "q_05": "<A|B|C|D|E>",
    "q_06": "<A|B|C|D|E>",
    "q_07": "<A|B|C|D|E>",
    "q_08": "<A|B|C|D|E>",
    "q_09": "<A|B|C|D|E>",
    "q_10": "<A|B|C|D|E>",
    "q_11": "<A|B|C|D|E>",
    "q_12": "<A|B|C|D|E>",
    "q_13": "<A|B|C|D|E>",
    "q_14": "<A|B|C|D|E>",
    "q_15": "<A|B|C|D|E>"
  }
}
```
