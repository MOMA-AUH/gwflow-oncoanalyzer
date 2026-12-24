#!/usr/bin/env bash
# Build the intended working-tree sources into a fresh output directory.
set -euo pipefail
out=$(python -c 'from pathlib import Path; import sys; print(Path(sys.argv[1]).resolve())' "${1:?output directory required}")
temporary=$(mktemp -d)
source_tree="$temporary/source"
trap 'rm -rf -- "$temporary"' EXIT
repo=$(cd "$(dirname "$0")/.." && pwd)
cd "$repo"
mkdir -p "$source_tree/src" "$out"
cp pyproject.toml README.md LICENSE "$source_tree/"
cp -R conda-recipe "$source_tree/"
cp -R src/gwflow_oncoanalyzer "$source_tree/src/"
find "$source_tree" -type d -name __pycache__ -prune -exec rm -rf {} +
manifest="$source_tree/src/gwflow_oncoanalyzer/image-manifest.json"
python - "$manifest" <<'PY'
import json
import sys
from pathlib import Path
path = Path(sys.argv[1])
if json.loads(path.read_text()) != {}:
    sys.exit("The source manifest must be empty")
PY
cat > "$temporary/condarc" <<'YAML'
conda_build:
  pkg_format: 2
anaconda_upload: false
YAML
channels=(-c MOMA-AUH -c gwforg -c conda-forge)
if [[ -n "${GWFLOW_LOCAL_CHANNEL:-}" ]]; then
    channels=(-c "file://$GWFLOW_LOCAL_CHANNEL" "${channels[@]}")
fi
CONDARC="$temporary/condarc" conda build --no-anaconda-upload --override-channels \
  "${channels[@]}" --output-folder "$temporary/channel" "$source_tree/conda-recipe"
packages=("$temporary"/channel/noarch/*.conda)
test "${#packages[@]}" -eq 1
cp "${packages[0]}" "$out/"
