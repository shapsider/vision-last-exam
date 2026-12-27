#!/usr/bin/env bash
set -euo pipefail

workspace="${VLE_WORKSPACE_DIR:-/workspace}"
mkdir -p "$workspace"

cat <<'EOF' > "$workspace/answer.json"
{
  "predictions": {
    "q_01": "A",
    "q_02": "E",
    "q_03": "B",
    "q_04": "C",
    "q_05": "D",
    "q_06": "C",
    "q_07": "F",
    "q_08": "E",
    "q_09": "A",
    "q_10": "D",
    "q_11": "F",
    "q_12": "B",
    "q_13": "E",
    "q_14": "C",
    "q_15": "A"
  }
}
EOF
