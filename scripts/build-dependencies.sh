#!/usr/bin/env bash
# Build the tool repositories' existing images and packages for development CI.
set -euo pipefail
sources=$(realpath "$1")
scratch=$(realpath -m "$2")
export GWFLOW_LOCAL_CHANNEL="$scratch/shared"
mkdir -p "$GWFLOW_LOCAL_CHANNEL/noarch"
build_dependency() {
    local package=$1
    bash "$sources/$package/scripts/build-package.sh" "$GWFLOW_LOCAL_CHANNEL/noarch"
    local version=0.1.0
    case "$package" in
        gwflow-hmftools-redux|gwflow-hmftools-qsee|gwflow-hmftools-pave|gwflow-hmftools-cuppa|gwflow-hmftools-lilac|gwflow-hmftools-peach|gwflow-hmftools-virusinterpreter|gwflow-hmftools-virusbreakend) version=0.1.1 ;;
        gwflow-hmftools-esvee|gwflow-hmftools-linx|gwflow-hmftools-sage|gwflow-hmftools-orange) version=0.1.2 ;;
        gwflow-hmftools-purple) version=0.1.3 ;;
    esac
    test -f "$GWFLOW_LOCAL_CHANNEL/noarch/$package-$version-py_0.conda"
}
build_dependency gwflow-genomics
conda index "$GWFLOW_LOCAL_CHANNEL"
for tool in peach lilac virusbreakend virusinterpreter redux bamtools cobalt amber sage pave esvee linx qsee chord sigs cuppa orange purple; do
    package="gwflow-hmftools-$tool"
    GITHUB_SHA=$(git -C "$sources/$package" rev-parse HEAD) \
        python "$sources/$package/scripts/runtime_image.py" ci "$scratch/$tool"
    build_dependency "$package"
done
conda index "$GWFLOW_LOCAL_CHANNEL"
