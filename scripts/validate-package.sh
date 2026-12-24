#!/usr/bin/env bash
# Use a new prefix for each run. Resolve dependencies and verify the installed record.
set -euo pipefail
package=$(realpath "${1:?expected Conda file required}")
work=$(realpath -m "${2:?fresh working directory required}")
gwflow_version=${3:?exact gwflow version required}
mode=${4:-local}
repo=$(cd "$(dirname "$0")/.." && pwd)
mkdir "$work"
prefix="$work/env"
channels=(--override-channels -c MOMA-AUH -c gwforg -c conda-forge)
filename=$(basename "$package" .conda)
build=${filename##*-}
version_build=${filename#gwflow-oncoanalyzer-}
version=${version_build%-*}
if [[ "$mode" == channel ]]; then
    # A fresh package cache requires Conda to download and verify the channel bytes.
    export CONDA_PKGS_DIRS="$work/pkgs"
    conda create -y -p "$prefix" "${channels[@]}" "python=3.12" "gwflow==$gwflow_version" \
      "MOMA-AUH::gwflow-oncoanalyzer=$version=$build"
    cmp "$CONDA_PKGS_DIRS/$filename.conda" "$package"
else
    test "$mode" = local
    if [[ -n "${GWFLOW_LOCAL_CHANNEL:-}" ]]; then
        channels=(-c "file://$GWFLOW_LOCAL_CHANNEL" "${channels[@]}")
    fi
    mkdir -p "$work/channel/noarch"
    cp "$package" "$work/channel/noarch/"
    conda index "$work/channel"
    conda create -y -p "$prefix" -c "file://$work/channel" "${channels[@]}" \
      "python=3.12" "gwflow==$gwflow_version" "gwflow-oncoanalyzer=$version=$build"
fi
unset PYTHONPATH
cd "$work"
# Run the tests from a fresh prefix reconstructed from the explicit lock.
conda list --explicit --sha256 -p "$prefix" > environment.lock
prefix="$work/replay"
conda create -y -p "$prefix" --file environment.lock
conda list --explicit --sha256 -p "$prefix" > replay.lock
diff -u <(grep -v '^#' environment.lock | sort) <(grep -v '^#' replay.lock | sort)
conda run -p "$prefix" python "$repo/scripts/verify-install.py" "$package" "$gwflow_version" "$mode"
conda run --no-capture-output -p "$prefix" python -m unittest discover -s "$repo/tests/unit" -v 2>&1 | tee unit.log
conda run --no-capture-output -p "$prefix" python "$repo/tests/integration/run_local.py" \
  --workdir "$work/fixture" 2>&1 | tee fixture.log
test -s "$work/fixture/fixture-evidence.json"
