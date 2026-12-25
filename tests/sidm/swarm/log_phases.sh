#!/bin/bash
# Where the time goes in pkdgrav3 runs anywhere (pipeline runs too), from their own logs; same sums as side_phases.sh:
#   log_phases.sh NAME=<run.log>[:<time.log>] ...        (time.log default: time.log next to run.log)
# wall and max RSS (the largest process, i.e. one rank) from /usr/bin/time's log; gravity, SIDM passes ("Smooth" and
# "ReSmooth Calculated"), domain decomposition, tree builds: sums of their "Wallclock" lines; drift: "Drift took";
# other = wall - all of these; record: the "Particles:" line; scatter events: the last SIDM "total".
# Rung 0 (every particle active: the same work in runs of the same ICs): calls, time, Gflop (sum of the rounded
# "Total Gflop" values) and Gflop/s. Then the rung-0 time of the k-th call onwards in blocks of BLOCK calls (default
# 200), each run against the run named by PAIRS: "B/A ..." with A, B run numbers in argument order (default: every
# run against run 1).
BLOCK=${BLOCK:-200}
[ $# -gt 0 ] || { echo "usage: log_phases.sh NAME=run.log[:time.log] ..."; exit 1; }
args=()
for a in "$@"; do
  name=${a%%=*}; rest=${a#*=}; log=${rest%%:*}; tl=${rest#*:}
  [ "$tl" = "$rest" ] && tl=$(dirname "$log")/time.log
  w=$(grep -o "Elapsed (wall clock) time.*" "$tl" 2> /dev/null | awk -F': ' '{ n = split($2, a, ":"); s = 0; for (i = 1; i <= n; i++) s = s * 60 + a[i]; print s }')
  rss=$(grep -h "Maximum resident" "$tl" 2> /dev/null | awk '{ print $NF }')
  args+=("name=$name" "w=${w:-0}" "rss=${rss:-0}" "$log")
done
awk -v B="$BLOCK" -v pairs="${PAIRS:-}" '
  FNR == 1 { k++; N[k] = name; W[k] = w; R[k] = rss; r0 = 0 }
  /Particles: [0-9]+ bytes/ && !(k in rec) { match($0, /Particles: [0-9]+/); rec[k] = substr($0, RSTART + 11, RLENGTH - 11) }
  /^Calculating Gravity, Step:/ { ns[k]++; r0 = ($0 ~ /\(rung 0\)/) }
  /Gravity Calculated, Wallclock:/ {
    split($0, a, /Wallclock: | secs/); t = a[2]; g[k] += t
    if (r0) { n0[k]++; t0[k] += t; split($0, b, /Total Gflop:/); f0[k] += b[2]; T0[k, n0[k]] = t } }
  /Smooth Calculated, Wallclock:/ { split($0, a, /Wallclock: | secs/); sm[k] += a[2] }
  /Domain Decomposition complete, Wallclock:/ { split($0, a, /Wallclock: | secs/); dd[k] += a[2]; nd[k]++ }
  /Tree built, Wallclock:/ { split($0, a, /Wallclock: | secs/); tb[k] += a[2]; nt[k]++ }
  /^Drift took/ { dr[k] += $3 }
  /^SIDM: active/ { match($0, /\(total [0-9]+\)/); ev[k] = substr($0, RSTART + 7, RLENGTH - 8) }
  END {
    for (i = 1; i <= k; i++) {
      o = W[i] - g[i] - sm[i] - dd[i] - tb[i] - dr[i]
      printf "%d %s: record %d B, wall %d s, sub-steps %d | gravity %.0f | SIDM passes %.0f | domain %.0f (%d calls, %.1f ms) | tree %.0f (%d, %.1f ms) | drift %.0f | other %.0f (%.1f ms per sub-step) | max RSS %d kB%s\n",
             i, N[i], rec[i], W[i], ns[i], g[i], sm[i], dd[i], nd[i], nd[i] ? 1000 * dd[i] / nd[i] : 0, tb[i], nt[i],
             nt[i] ? 1000 * tb[i] / nt[i] : 0, dr[i], o, ns[i] ? 1000 * o / ns[i] : 0, R[i], (i in ev) ? ", scatter events " ev[i] : ""
      printf "  rung 0: %d calls, %.0f s, %.0f Gflop, %.1f Gflop/s\n", n0[i], t0[i], f0[i], t0[i] ? f0[i] / t0[i] : 0
    }
    if (pairs == "") for (i = 2; i <= k; i++) pairs = pairs " " i "/1"
    np = split(pairs, P, " ")
    if (np == 0) exit
    m = n0[1]; for (i = 2; i <= k; i++) if (n0[i] < m) m = n0[i]
    printf "rung-0 time per block of %d calls (in order), ratios %s:\n", B, pairs
    for (s = 1; s <= m; s += B) {
      e = s + B - 1; if (e > m) e = m
      line = sprintf("  calls %4d-%4d:", s, e)
      for (i = 1; i <= k; i++) { S[i] = 0; for (c = s; c <= e; c++) S[i] += T0[i, c]; line = line sprintf(" %7.1f", S[i]) }
      line = line " s |"
      for (q = 1; q <= np; q++) { split(P[q], ab, "/"); line = line sprintf(" %.3f", S[ab[2]] ? S[ab[1]] / S[ab[2]] : 0) }
      print line
    }
  }' "${args[@]}"
