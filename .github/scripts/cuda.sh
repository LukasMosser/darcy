#!/usr/bin/env bash
# Linux x86_64 archives and hashes from NVIDIA's CUDA 12.8.1 manifest.
# https://developer.download.nvidia.com/compute/cuda/redist/redistrib_12.8.1.json
set -euo pipefail
toolkit="$RUNNER_TEMP/cuda"
mkdir -p "$toolkit"
install_component() {
    local name=$1 version=$2 digest=$3
    local archive="$name-linux-x86_64-$version-archive.tar.xz"
    curl --fail --silent --show-error --location --proto '=https' --retry 3 \
        "https://developer.download.nvidia.com/compute/cuda/redist/$name/linux-x86_64/$archive" \
        -o "$RUNNER_TEMP/$archive"
    printf '%s  %s\n' "$digest" "$RUNNER_TEMP/$archive" | sha256sum --check
    tar -xJf "$RUNNER_TEMP/$archive" --strip-components=1 -C "$toolkit"
}
install_component cuda_nvcc 12.8.93 9961b3484b6b71314063709a4f9529654f96782ad39e72bf1e00f070db8210d3
install_component cuda_cccl 12.8.90 0740e9e01e4f15e17c5ab8d68bba4f8ec0eb6b84edccba4ac45112d2d2174e4b
install_component cuda_cudart 12.8.90 8d566b5fe745c46842dc16945cf36686227536decd2302c372be86da37faca68
install_component libcublas 12.8.4.1 21718957c2cf000bacd69d36c95708a2319199e39e056f8b4f0f68e3b9f323bb
# The redistributables use lib, while build.rs expects a toolkit-style lib64.
if [[ ! -d "$toolkit/lib64" ]]; then
    ln -s lib "$toolkit/lib64"
fi
"$toolkit/bin/nvcc" --version
echo "CUDA_HOME=$toolkit" >> "$GITHUB_ENV"
