#!/bin/sh
# Run the original verifier and both independent verifiers end-to-end.
# Requires Python 3.10+ (standard library only, assertions enabled) and a C++17 compiler.
set -eu
ROOT=$(cd "$(dirname "$0")" && pwd)

echo "=== 1/3 Proposal verifier ==="
(cd "$ROOT/proposal" && PYTHONDONTWRITEBYTECODE=1 python3 verify.py && PYTHONDONTWRITEBYTECODE=1 python3 extension.py)

echo "=== 2/3 Independent verifier 1 (Gray-code 89-orbit exact check + Born + LHV + KL bounds) ==="
sh "$ROOT/verifier-1/verify.sh"

echo "=== 3/3 Independent verifier 2 (no-symmetry all-858,300 check + closure lemma + raw search) ==="
sh "$ROOT/verifier-2/run.sh"

echo "=== ALL VERIFIERS PASSED ==="
