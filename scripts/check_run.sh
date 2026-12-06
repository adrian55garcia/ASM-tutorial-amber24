#!/bin/bash
# Quick health check of a running / finished ASM calculation.
# Run it from the folder where the string was launched:  bash /path/to/scripts/check_run.sh [N_replicas]
N=${1:-90}

echo "== String header of the first replica (number of CVs and nodes)"
grep -A4 -i "string method" 1.out 2>/dev/null | head -8

echo; echo "== Replicas with 'vlimit exceeded' (atoms moving too fast -> structure about to explode)"
for i in $(seq 1 $N); do
  [ -f $i.out ] || continue
  n=$(grep -c "vlimit exceeded" $i.out)
  [ "$n" -gt 0 ] && echo "  replica $i: $n warnings, last: $(grep 'vlimit exceeded' $i.out | tail -n 1)"
done

echo; echo "== Progress"
ls results/*.string 2>/dev/null | sed 's|.*/||; s|\.string||' | grep -E '^[0-9]+$' | sort -n | tail -1 | \
  awk '{print "  last string snapshot: step "$1}'
ls results/*_final.PMF 2>/dev/null | sed 's|.*/||; s|_final.PMF||' | sort -n | tail -1 | \
  awk '{print "  last PMF-stage file:  step "$1}'
tail -n 1 results/convergence.dat 2>/dev/null | awk '{print "  last string RMSD: "$2" amu^1/2 A at step "$1}'
