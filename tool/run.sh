#!/usr/bin/env bash
# usage: run.sh <manifest.tsv> <out.fa> <threads>
set -euo pipefail
if [ "$#" -lt 2 ]; then echo "usage: run.sh <manifest.tsv> <out.fa> <threads>" >&2; exit 2; fi
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
[ -x "$here/bin/marquetry" ] || bash "$here/build.sh" >&2
exec "$here/bin/marquetry" "$1" "$2" "${3:-1}"
