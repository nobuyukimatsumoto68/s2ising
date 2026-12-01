#!/bin/bash -l
set -u

# Combine the existing Lscaling_claude.dat (L16/24/32) with the per-arm batch parts
# (L48/64) into ONE sorted file Lscaling_all_claude.dat. Uses noclobber: if the
# output already exists it REFUSES to overwrite (per project rule: no destructive
# overwrite in scripts) -- remove it yourself and re-run, or point OUT= elsewhere.
# Rows sorted by arm, channel, l, L so each V-vs-1/L^2 series is contiguous.

REPO=/projectnb/qfe/nmatsum/s2ising
cd "$REPO"

OUT="${OUT:-$REPO/Lscaling_all_claude.dat}"
PARTS="$REPO/lscaling_parts_claude"

if [ -e "$OUT" ]
then
  echo "REFUSING: $OUT already exists."
  echo "Remove it yourself (rm '$OUT') and re-run, or set OUT=<newpath>."
  exit 1
fi

# how many parts landed
np=$(ls "$PARTS"/part_L*_claude.dat 2>/dev/null | wc -l)
echo "combining Lscaling_claude.dat + $np part files -> $OUT"

set -o noclobber
{
  echo "# L  invL2  channel  arm  l  tlFrob_full  tlFrob_BC  err"
  cat "$REPO/Lscaling_claude.dat" "$PARTS"/part_L*_claude.dat 2>/dev/null \
    | grep -v '^#' \
    | sort -k4,4 -k3,3 -k5,5n -k1,1n
} > "$OUT"

echo "wrote $(grep -vc '^#' "$OUT") data rows to $OUT"
echo "L values present:"
grep -v '^#' "$OUT" | awk '{print $1}' | sort -un | tr '\n' ' '
echo
