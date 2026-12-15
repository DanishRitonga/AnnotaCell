#!/usr/bin/env bash
# Install the local post-commit hook that syncs the payload to the HF Space.

set -euo pipefail

root="$(git rev-parse --show-toplevel)"
src="$root/scripts/hooks/post-commit"
dst="$root/.git/hooks/post-commit"

if [[ -e "$dst" && ! -L "$dst" ]]; then
    echo "refusing to overwrite existing hook: $dst" >&2
    echo "merge it manually or remove it first" >&2
    exit 1
fi

install -m 0755 "$src" "$dst"
echo "installed $dst"
