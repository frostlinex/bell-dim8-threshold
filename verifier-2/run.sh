#!/bin/sh
# Independent verifier written directly from PROPOSAL.md. About a minute on 8 cores. No packages needed.
set -e
cd "$(dirname "$0")"; T=$(mktemp -d); cp *.cpp *.hpp *.py "$T"; cd "$T"
for f in orbits allpairs2 lhv ext tail lemma raw; do c++ -std=c++17 -O3 -march=native -w $f.cpp -o $f & done; wait
echo "--- exact quantum tables"; python3 quantum.py 32 499 1000 & python3 quantum.py 16 1 2 & wait
echo "--- lemma per-mark maxima, noise"; python3 steps.py
echo "--- local models"; ./lhv; ./ext; ./tail; python3 lhv_check.py; python3 ext_check.py; python3 extall.py
echo "--- group, orbits, unpruned classical maximum"; ./orbits 8 | head -6
echo "--- no-closure checks"; ./lemma 10 & ./raw 4 10 & wait
echo "--- every closure pair, no symmetry"; ./allpairs2 8
rm -rf "$T"
