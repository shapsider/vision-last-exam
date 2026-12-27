#!/usr/bin/env bash
set -euo pipefail

workspace="${VLE_WORKSPACE_DIR:-/workspace}"
mkdir -p "$workspace"

cat <<'EOF' > "$workspace/answer.json"
{
  "predictions": {
    "q_01": "A",
    "q_02": "C",
    "q_03": "B",
    "q_04": "D",
    "q_05": "C",
    "q_06": "E",
    "q_07": "A",
    "q_08": "C",
    "q_09": "E",
    "q_10": "D",
    "q_11": "B",
    "q_12": "E",
    "q_13": "B",
    "q_14": "A",
    "q_15": "A"
  }
}
EOF
