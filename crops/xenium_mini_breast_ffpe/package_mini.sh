#!/usr/bin/env bash
# Zips a built fixture reproducibly (UTC, pinned mtimes, sorted entries) and
# prints its sha256. <build_dir> contains xenium_mini_breast_ffpe/.
#
#   bash package_mini.sh <build_dir> <output.zip>
set -euo pipefail

SRC=${1:?usage: package_mini.sh <build_dir> <output.zip>}
OUT=${2:?usage: package_mini.sh <build_dir> <output.zip>}
NAME=xenium_mini_breast_ffpe
STAMP=${MINI_ZIP_MTIME:-2026-10-27 00:00:00}

[ -d "$SRC/$NAME" ] || { echo "[package_mini] no $NAME/ under $SRC" >&2; exit 1; }
OUT="$(cd "$(dirname "$OUT")" && pwd)/$(basename "$OUT")"

export TZ=UTC
stage=$(mktemp -d)
trap 'rm -rf "$stage"' EXIT

cp -r "$SRC/$NAME" "$stage/"
find "$stage" -exec touch -d "$STAMP" {} +
rm -f "$OUT"
( cd "$stage" && find "$NAME" -print | LC_ALL=C sort | zip -X -q "$OUT" -@ )

printf '%s\n' "$OUT"
printf 'size   : %s bytes\n' "$(wc -c < "$OUT" | tr -d ' ')"
printf 'sha256 : %s\n' "$(sha256sum "$OUT" | cut -d' ' -f1)"
