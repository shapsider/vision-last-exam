#!/usr/bin/env bash
# Harbor reference oracle delivery script (excluded from agent container image).
set -euo pipefail
workspace="${VLE_WORKSPACE_DIR:-/workspace}"
mkdir -p "$workspace"
cat <<'EOF' > "$workspace/answer.json"
{
  "predictions": {
    "S01": {
      "tomogram_id": "T02",
      "center_xyz": [
        225.01,
        300.04,
        61.6
      ],
      "u_vec": [
        0.452372,
        0.597398,
        -0.662175
      ],
      "v_vec": [
        -0.516828,
        0.780708,
        0.35126
      ],
      "scale": 0.8602,
      "cytoplasm_fraction": 0.2087,
      "envelope_fraction": 0.3163
    },
    "S02": {
      "tomogram_id": "T05",
      "center_xyz": [
        171.02,
        104.5,
        64.67
      ],
      "u_vec": [
        0.815909,
        -0.354695,
        0.456601
      ],
      "v_vec": [
        0.5669,
        0.646,
        -0.511182
      ],
      "scale": 0.9459,
      "cytoplasm_fraction": 0.3046,
      "envelope_fraction": 0.2062
    },
    "S03": {
      "tomogram_id": "T04",
      "center_xyz": [
        130.04,
        184.66,
        71.01
      ],
      "u_vec": [
        0.124648,
        -0.980376,
        0.152725
      ],
      "v_vec": [
        -0.824607,
        -0.016755,
        0.565457
      ],
      "scale": 0.8842,
      "cytoplasm_fraction": 0.284,
      "envelope_fraction": 0.3576
    },
    "S04": {
      "tomogram_id": "T04",
      "center_xyz": [
        242.29,
        126.1,
        79.1
      ],
      "u_vec": [
        0.263337,
        -0.788271,
        0.556132
      ],
      "v_vec": [
        -0.791641,
        -0.50603,
        -0.342401
      ],
      "scale": 0.8252,
      "cytoplasm_fraction": 0.4503,
      "envelope_fraction": 0.2531
    },
    "S05": {
      "tomogram_id": "T01",
      "center_xyz": [
        82.95,
        56.1,
        46.6
      ],
      "u_vec": [
        0.923752,
        -0.382855,
        0.010231
      ],
      "v_vec": [
        0.318178,
        0.752281,
        -0.576919
      ],
      "scale": 0.927,
      "cytoplasm_fraction": 0.4691,
      "envelope_fraction": 0.3591
    },
    "S06": {
      "tomogram_id": "T05",
      "center_xyz": [
        92.99,
        96.93,
        64.83
      ],
      "u_vec": [
        0.663415,
        0.606952,
        -0.437596
      ],
      "v_vec": [
        -0.630983,
        0.139465,
        -0.763157
      ],
      "scale": 0.859,
      "cytoplasm_fraction": 0.2739,
      "envelope_fraction": 0.2231
    },
    "S07": {
      "tomogram_id": "T02",
      "center_xyz": [
        152.4,
        212.36,
        49.88
      ],
      "u_vec": [
        0.942751,
        0.106545,
        -0.316019
      ],
      "v_vec": [
        0.324385,
        -0.512952,
        0.794767
      ],
      "scale": 1.0446,
      "cytoplasm_fraction": 0.2198,
      "envelope_fraction": 0.1611
    },
    "S08": {
      "tomogram_id": "T03",
      "center_xyz": [
        240.74,
        144.43,
        40.46
      ],
      "u_vec": [
        0.054649,
        0.990236,
        -0.128244
      ],
      "v_vec": [
        -0.677812,
        -0.057521,
        -0.732982
      ],
      "scale": 0.9159,
      "cytoplasm_fraction": 0.3756,
      "envelope_fraction": 0.1801
    },
    "S09": {
      "tomogram_id": "T01",
      "center_xyz": [
        152.8,
        65.65,
        48.74
      ],
      "u_vec": [
        -0.355741,
        0.919851,
        -0.165294
      ],
      "v_vec": [
        0.548533,
        0.062307,
        -0.833804
      ],
      "scale": 0.9489,
      "cytoplasm_fraction": 0.2196,
      "envelope_fraction": 0.1698
    },
    "S10": {
      "tomogram_id": "T03",
      "center_xyz": [
        297.71,
        220.5,
        41.56
      ],
      "u_vec": [
        -0.072032,
        0.489716,
        -0.868901
      ],
      "v_vec": [
        -0.992186,
        -0.124162,
        0.012274
      ],
      "scale": 0.942,
      "cytoplasm_fraction": 0.3608,
      "envelope_fraction": 0.2756
    },
    "S11": {
      "tomogram_id": "T06",
      "center_xyz": [
        179.17,
        88.67,
        67.74
      ],
      "u_vec": [
        -0.360911,
        0.74496,
        0.561051
      ],
      "v_vec": [
        0.743499,
        0.593007,
        -0.309116
      ],
      "scale": 0.8988,
      "cytoplasm_fraction": 0.2984,
      "envelope_fraction": 0.181
    },
    "S12": {
      "tomogram_id": "T01",
      "center_xyz": [
        166.41,
        224.59,
        70.29
      ],
      "u_vec": [
        -0.864775,
        -0.30978,
        0.395223
      ],
      "v_vec": [
        -0.072847,
        0.856111,
        0.511633
      ],
      "scale": 0.999,
      "cytoplasm_fraction": 0.3282,
      "envelope_fraction": 0.1676
    }
  }
}
EOF
