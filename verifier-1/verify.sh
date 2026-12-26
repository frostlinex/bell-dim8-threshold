#!/bin/sh
# Reproduce all four checks. No downloads or third-party packages.
set -eu
cd "$(dirname "$0")"
workspace=$(mktemp -d "$PWD/check.XXXXXX")
trap 'rm -f "$workspace/local" && rmdir "$workspace"' EXIT
export PYTHONDONTWRITEBYTECODE=1
nice -n 12 "${CXX:-c++}" -std=c++17 -Wall -Wextra -O3 local.cpp -o "$workspace/local"
nice -n 12 python3 local.py "$workspace/local"
nice -n 12 python3 check.py
nice -n 12 python3 born.py
nice -n 12 python3 evidence.py
