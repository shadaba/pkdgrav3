#!/bin/bash
# Where the time goes in the runs of a side-by-side job (side2.pbs), from pkdgrav3's own log, per round and variant:
#   wall = elapsed time from /usr/bin/time; sub-steps = "Calculating Gravity" lines;
#   gravity, SIDM passes ("Smooth" and "ReSmooth Calculated"), domain decomposition, tree builds = sums of their
#   "Wallclock" lines (with the number of calls and the time per call); drift = "Drift took" lines;
#   other = wall - all of these (start-up, output, P(k) and anything pkdgrav3 does not time);
#   max RSS = /usr/bin/time's maximum resident set size (the largest process, i.e. one rank);
#   record = the particle size from the "Particles:" line.
# Then the last snapshot of every run against the first one (and against REF, if given): bitwise identical or not.
# Usage: side_phases.sh <run dir of the job, e.g. $SIDM_ROOT/runs_swarm/test5_side_pad> [REF snapshot]
B=${1:?usage: side_phases.sh RUNDIR [REF]}
REF=$2
cd "$B" || exit 1
for x in [0-9]*/; do
  x=${x%/}
  for d in $x/*/; do
    f=$(ls $d*/run.log 2> /dev/null | head -1)
    [ -n "$f" ] || continue
    t=$(dirname $f)/time.log
    w=$(grep -o "Elapsed (wall clock) time.*" $t | awk -F': ' '{ n = split($2, a, ":"); s = 0; for (i = 1; i <= n; i++) s = s * 60 + a[i]; print s }')
    rss=$(grep -h "Maximum resident" $t | awk '{ print $NF }')
    rec=$(grep -m1 -o "Particles: [0-9]* bytes" $f | awk '{ print $2 }')
    awk -v w=${w:-0} -v name="round $x $(basename $d)" -v rss=${rss:-0} -v rec=${rec:-0} '
      /Calculating Gravity, Step:/ { ns++ }
      /Gravity Calculated, Wallclock:/ { split($0, a, /Wallclock: | secs/); g += a[2] }
      /Smooth Calculated, Wallclock:/ { split($0, a, /Wallclock: | secs/); sm += a[2] }
      /Domain Decomposition complete, Wallclock:/ { split($0, a, /Wallclock: | secs/); dd += a[2]; nd++ }
      /Tree built, Wallclock:/ { split($0, a, /Wallclock: | secs/); tb += a[2]; nt++ }
      /^Drift took/ { dr += $3 }
      END {
        o = w - g - sm - dd - tb - dr
        printf "%s: record %d B, wall %d s, sub-steps %d | gravity %.0f | SIDM passes %.0f | domain %.0f (%d calls, %.1f ms) | tree %.0f (%d, %.1f ms) | drift %.0f | other %.0f (%.1f ms per sub-step) | max RSS %d kB\n",
               name, rec, w, ns, g, sm, dd, nd, nd ? 1000 * dd / nd : 0, tb, nt, nt ? 1000 * tb / nt : 0, dr, o, ns ? 1000 * o / ns : 0, rss
      }' $f
  done
done
echo "last snapshots, bitwise (cmp):"
first=$REF
for s in $(for d in [0-9]*/*/*/; do ls -d $d*.[0-9][0-9][0-9][0-9][0-9] 2> /dev/null | sort | tail -1; done); do
  if [ -z "$first" ]; then
    first=$s
    echo "  reference $s"
  elif cmp -s "$first" "$s"; then
    echo "  $s identical to $first"
  else
    echo "  $s DIFFERS from $first: $(cmp "$first" "$s" 2>&1 | head -1)"
  fi
done
