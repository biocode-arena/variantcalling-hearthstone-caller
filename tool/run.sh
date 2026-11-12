#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 4 ]]; then
  echo "usage: $0 <reads.bam> <ref.fa> <out.vcf> <threads>" >&2
  exit 2
fi
here="$(cd "$(dirname "$0")" && pwd)"
if [[ ! -x "$here/hearthstone" ]]; then
  echo "caller binary is absent; run build.sh first" >&2
  exit 1
fi
exec "$here/hearthstone" "$1" "$2" "$3"
