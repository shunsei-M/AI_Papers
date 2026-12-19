#!/usr/bin/env bash
# Shallow-clone pinned reference repositories listed in REPOS_MANIFEST.yaml
# into AI_Paper_01/references/_external/ (gitignored).

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
EXT_DIR="${SCRIPT_DIR}/_external"
mkdir -p "${EXT_DIR}"

clone_or_skip() {
  local name="$1"
  local url="$2"
  local ref="$3"
  local dest="${EXT_DIR}/${name}"
  if [ -d "${dest}" ]; then
    echo "[skip] ${name} already exists at ${dest}"
  else
    echo "[clone] ${name} (${ref}) -> ${dest}"
    git clone --depth 1 --branch "${ref}" "${url}" "${dest}"
  fi
}

clone_or_skip "M2026F"             "https://github.com/vitroid/M2026F.git"             "v1.0"
clone_or_skip "vdwp"               "https://github.com/vitroid/vdwp.git"               "M2026C-v3"
clone_or_skip "M2026C"             "https://github.com/vitroid/M2026C.git"             "v3.0"
clone_or_skip "M2026D"             "https://github.com/vitroid/M2026D.git"             "v1.0"
clone_or_skip "M2026"              "https://github.com/vitroid/M2026.git"              "v2.0"
clone_or_skip "agent-native-paper" "https://github.com/vitroid/agent-native-paper.git" "main"
clone_or_skip "GenIce3"            "https://github.com/genice-dev/GenIce3.git"         "3.1.3"
clone_or_skip "cycless"            "https://github.com/vitroid/cycless.git"            "main"
clone_or_skip "iceorbit"           "https://github.com/vitroid/iceorbit.git"           "main"
clone_or_skip "easy-voro"          "https://github.com/vitroid/easy-voro.git"          "main"

echo "Done. All reference repositories are available under: ${EXT_DIR}"
