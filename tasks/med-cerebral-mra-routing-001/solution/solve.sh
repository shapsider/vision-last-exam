#!/usr/bin/env bash
# Harbor reference oracle delivery script (excluded from agent container image).
set -euo pipefail
workspace="${VLE_WORKSPACE_DIR:-/workspace}"
mkdir -p "$workspace"
cat <<'EOF' > "$workspace/answer.json"
{
  "predictions": {
    "S1_Q01": {
      "stem_a": "A84",
      "stem_b": "A71",
      "bif_xyz": null
    },
    "S1_Q02": {
      "stem_a": "A71",
      "stem_b": "A71",
      "bif_xyz": [
        70.53,
        134.74,
        44.93
      ]
    },
    "S1_Q03": {
      "stem_a": "A71",
      "stem_b": "A71",
      "bif_xyz": [
        56.27,
        126.93,
        21.94
      ]
    },
    "S1_Q04": {
      "stem_a": "A71",
      "stem_b": "A71",
      "bif_xyz": [
        56.27,
        126.93,
        21.94
      ]
    },
    "S1_Q05": {
      "stem_a": "A65",
      "stem_b": "A65",
      "bif_xyz": [
        251.42,
        225.87,
        34.65
      ]
    },
    "S1_Q06": {
      "stem_a": "A77",
      "stem_b": "A77",
      "bif_xyz": [
        250.96,
        139.14,
        41.92
      ]
    },
    "S1_Q07": {
      "stem_a": "A71",
      "stem_b": "A84",
      "bif_xyz": null
    },
    "S1_Q08": {
      "stem_a": "A71",
      "stem_b": "A84",
      "bif_xyz": null
    },
    "S1_Q09": {
      "stem_a": "A07",
      "stem_b": "A52",
      "bif_xyz": null
    },
    "S2_Q01": {
      "stem_a": "A01",
      "stem_b": "A01",
      "bif_xyz": [
        143.9,
        115.64,
        30.74
      ]
    },
    "S2_Q02": {
      "stem_a": "A73",
      "stem_b": "A73",
      "bif_xyz": [
        208.2,
        109.89,
        51.14
      ]
    },
    "S2_Q03": {
      "stem_a": "A68",
      "stem_b": "A68",
      "bif_xyz": [
        192.94,
        110.1,
        74.86
      ]
    },
    "S2_Q04": {
      "stem_a": "A90",
      "stem_b": "A68",
      "bif_xyz": null
    },
    "S2_Q05": {
      "stem_a": "A68",
      "stem_b": "A68",
      "bif_xyz": [
        241.39,
        114.64,
        47.63
      ]
    },
    "S2_Q06": {
      "stem_a": "A01",
      "stem_b": "A01",
      "bif_xyz": [
        140.46,
        86.91,
        22.28
      ]
    },
    "S2_Q07": {
      "stem_a": "A73",
      "stem_b": "A68",
      "bif_xyz": null
    },
    "S2_Q08": {
      "stem_a": "A01",
      "stem_b": "A01",
      "bif_xyz": [
        143.9,
        115.64,
        30.74
      ]
    },
    "S2_Q09": {
      "stem_a": "A90",
      "stem_b": "A68",
      "bif_xyz": null
    },
    "S2_Q10": {
      "stem_a": "A68",
      "stem_b": "A90",
      "bif_xyz": null
    },
    "S2_Q11": {
      "stem_a": "A68",
      "stem_b": "A68",
      "bif_xyz": [
        241.39,
        114.64,
        47.63
      ]
    },
    "S2_Q12": {
      "stem_a": "A68",
      "stem_b": "A73",
      "bif_xyz": null
    },
    "S2_Q13": {
      "stem_a": "A01",
      "stem_b": "A01",
      "bif_xyz": [
        140.46,
        86.91,
        22.28
      ]
    },
    "S2_Q14": {
      "stem_a": "A68",
      "stem_b": "A68",
      "bif_xyz": [
        241.39,
        114.64,
        47.63
      ]
    },
    "S3_Q01": {
      "stem_a": "A28",
      "stem_b": "A28",
      "bif_xyz": [
        47.09,
        112.22,
        27.74
      ]
    },
    "S3_Q02": {
      "stem_a": "A28",
      "stem_b": "A55",
      "bif_xyz": null
    },
    "S3_Q03": {
      "stem_a": "A55",
      "stem_b": "A28",
      "bif_xyz": null
    },
    "S3_Q04": {
      "stem_a": "A42",
      "stem_b": "A77",
      "bif_xyz": null
    },
    "S3_Q05": {
      "stem_a": "A46",
      "stem_b": "A46",
      "bif_xyz": [
        162.5,
        85.18,
        37.35
      ]
    },
    "S3_Q06": {
      "stem_a": "A77",
      "stem_b": "A20",
      "bif_xyz": null
    },
    "S3_Q07": {
      "stem_a": "A42",
      "stem_b": "A77",
      "bif_xyz": null
    },
    "S4_Q01": {
      "stem_a": "A42",
      "stem_b": "A70",
      "bif_xyz": null
    },
    "S4_Q02": {
      "stem_a": "A70",
      "stem_b": "A70",
      "bif_xyz": [
        168.63,
        118.34,
        42.23
      ]
    },
    "S4_Q03": {
      "stem_a": "A17",
      "stem_b": "A17",
      "bif_xyz": [
        235.73,
        181.63,
        32.36
      ]
    },
    "S4_Q04": {
      "stem_a": "A42",
      "stem_b": "A70",
      "bif_xyz": null
    },
    "S4_Q05": {
      "stem_a": "A17",
      "stem_b": "A17",
      "bif_xyz": [
        235.73,
        181.63,
        32.36
      ]
    },
    "S4_Q06": {
      "stem_a": "A17",
      "stem_b": "A17",
      "bif_xyz": [
        277.01,
        201.48,
        62.05
      ]
    },
    "S4_Q07": {
      "stem_a": "A42",
      "stem_b": "A70",
      "bif_xyz": null
    },
    "S4_Q08": {
      "stem_a": "A17",
      "stem_b": "A17",
      "bif_xyz": [
        253.69,
        189.38,
        25.34
      ]
    },
    "S4_Q09": {
      "stem_a": "A70",
      "stem_b": "A70",
      "bif_xyz": [
        168.63,
        118.34,
        42.23
      ]
    },
    "S4_Q10": {
      "stem_a": "A70",
      "stem_b": "A42",
      "bif_xyz": null
    },
    "S4_Q11": {
      "stem_a": "A70",
      "stem_b": "A42",
      "bif_xyz": null
    },
    "S4_Q12": {
      "stem_a": "A17",
      "stem_b": "A17",
      "bif_xyz": [
        253.69,
        189.38,
        25.34
      ]
    }
  }
}
EOF
