#!/usr/bin/env bash
set -euo pipefail

workspace="${VLE_WORKSPACE_DIR:-/workspace}"
mkdir -p "$workspace"

cat <<'EOF' > "$workspace/answer.json"
{
  "predictions": {
    "q_01": "A",
    "q_02": "B",
    "q_03": "F",
    "q_04": "D",
    "q_05": "D",
    "q_06": "C",
    "q_07": "F",
    "q_08": "C",
    "q_09": "E",
    "q_10": "B",
    "q_11": "F",
    "q_12": "A",
    "q_13": "D",
    "q_14": "E",
    "q_15": "E",
    "q_16": "C"
  }
}
EOF
