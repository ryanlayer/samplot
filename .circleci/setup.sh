#!/bin/bash

set -euo pipefail
: "${BASH_ENV:?CircleCI must set BASH_ENV}"

miniforge_version=26.9.4-2
case "$(uname -s):$(uname -m)" in
    Linux:x86_64)
        platform=Linux-x86_64
        digest=bbaf16b3897da24c4be50315934ba74848f617b4495982841d6a0a60e0edbbdf
        checksum=(sha256sum --check)
        ;;
    Darwin:arm64)
        platform=MacOSX-arm64
        digest=fb567612b76f4ef46de326f04425dbe381b6afc6a66c545f5043255a5ef34258
        checksum=(shasum --algorithm 256 --check)
        ;;
    *)
        printf 'Unsupported Samplot CI platform: %s\n' "$(uname -sm)" >&2
        exit 1
        ;;
esac

installation=$(mktemp -d "${TMPDIR:-/tmp}/samplot-ci.XXXXXXXX")
asset="Miniforge3-$miniforge_version-$platform.sh"
installer="$installation/$asset"
trap 'rm -f "$installer"' EXIT

curl --fail --silent --show-error --location --retry 3 \
    "https://github.com/conda-forge/miniforge/releases/download/$miniforge_version/$asset" \
    --output "$installer"
printf '%s  %s\n' "$digest" "$installer" | "${checksum[@]}"
bash "$installer" -b -p "$installation/miniforge"

# Matplotlib <3.7 requires an older Python than the installer base may provide.
environment="$installation/samplot"
"$installation/miniforge/bin/conda" create --yes --no-default-packages \
    --override-channels --strict-channel-priority -c conda-forge -c bioconda \
    --prefix "$environment" python=3.11 pip setuptools wheel --file requirements.txt

printf 'source %q\nconda activate %q\n' \
    "$installation/miniforge/etc/profile.d/conda.sh" "$environment" >> "$BASH_ENV"
