#!/bin/sh
# Sweep N for the transient ladder benchmark; one results file per N.
JULIA=${JULIA:-julia}
for spec in "100 5" "200 5" "500 5" "1000 3" "2000 3" "5000 2" "10000 1" "20000 1"; do
  set -- $spec
  python benchmark/three_way/transient.py --sections "$1" --reps "$2" --julia "$JULIA" >/dev/null
  echo "done $1"
done
