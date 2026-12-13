#!/bin/bash
# Runs the Ward-identity checks W1-W6c; run W6b separately.
set -e
cd -- "$(dirname -- "$0")"
for s in W1_algebra.py W2_ward.py W3_superblocks.py W3b_remaining.py W4_gff_decomposition.py W5_dgtz_tree.py W6_tree_superblocks.py W6c_twisted_unmixing.py; do
  echo "==================== $s ===================="
  t0=$(date +%s); python3 "$s" 2>&1; t1=$(date +%s)
  echo "[$s: $((t1-t0)) s]"
done
