#!/usr/bin/env bash
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
zlib_path=""
for candidate in /lib64/libz.so.1 /usr/lib64/libz.so.1 /lib/x86_64-linux-gnu/libz.so.1 /usr/lib/x86_64-linux-gnu/libz.so.1; do
  if [[ -r "$candidate" ]]; then zlib_path="$candidate"; break; fi
done
if [[ -z "$zlib_path" ]]; then
  echo "zlib runtime not found" >&2
  exit 1
fi
g++ -O3 -DNDEBUG -std=c++17 -Wall -Wextra -Wpedantic \
  "$here/caller.cpp" -o "$here/hearthstone" "$zlib_path"
