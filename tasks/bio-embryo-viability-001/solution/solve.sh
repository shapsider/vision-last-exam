#!/usr/bin/env bash
set -euo pipefail

workspace="${VLE_WORKSPACE_DIR:-/workspace}"
mkdir -p "$workspace"

cat <<'EOF' > "$workspace/answer.json"
{
  "predictions": {
    "clip_01": "blastocyst",
    "clip_02": "degenerate",
    "clip_03": "blastocyst",
    "clip_04": "degenerate",
    "clip_05": "blastocyst",
    "clip_06": "blastocyst",
    "clip_07": "blastocyst",
    "clip_08": "degenerate",
    "clip_09": "blastocyst",
    "clip_10": "degenerate",
    "clip_11": "degenerate",
    "clip_12": "degenerate"
  }
}
EOF
