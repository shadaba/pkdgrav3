#!/bin/bash
# Wall-clock time of the SIDM neighbour passes in a pkdgrav3 log, by pass and by number of active particles.
# Usage: sidm_pass_times.sh run.log
# The passes of one SIDM sub-step are the "Smooth/ReSmooth Calculated, Wallclock" lines between the end of a gravity
# call and its "SIDM: active N ..." line: the first is the gather pass (SMX_SIDM_PROPOSE_GATHER), then the kNN pass
# ("Smooth", only when some active particle found too few neighbours), the scatter pass, and two passes per later
# round (repropose, scatter).
awk '
  /^Calculating Gravity/ { inS = 0 }
  /Gravity Calculated/ { inS = 1; k = 0; delete T; delete K }
  inS && /ReSmooth Calculated, Wallclock|^Smooth Calculated, Wallclock/ {
    t = $0; sub(/.*Wallclock: /, "", t); sub(/ .*/, "", t); k++; T[k] = t + 0; K[k] = ($0 ~ /^Smooth/) ? "knn" : "re" }
  /^SIDM: active/ { n = $3; b = (n < 1000) ? 0 : (n < 10000) ? 1 : (n < 100000) ? 2 : 3
    j = 1; G[b] += T[j]; nG[b]++; j++
    if (K[j] == "knn") { N[b] += T[j]; nN[b]++; j++ }
    S[b] += T[j]; nS[b]++; j++
    for (; j <= k; j++) { R[b] += T[j]; nR[b]++ }
    A[b] += n; ns[b]++ }
  END { split("<1e3 1e3-1e4 1e4-1e5 >1e5", lab, " ")
    for (b = 0; b <= 3; b++) if (ns[b]) {
      printf "actives %-8s sub-steps %5d mean %7.0f | gather %6.1f s (%5.1f ms) | kNN %5.1f s in %4d (%4.1f ms) | scatter %5.1f s (%4.1f ms) | later rounds %5.1f s in %5d (%4.1f ms)\n",
        lab[b+1], ns[b], A[b]/ns[b], G[b], 1e3*G[b]/nG[b], N[b], nN[b], (nN[b] ? 1e3*N[b]/nN[b] : 0), S[b], 1e3*S[b]/nS[b], R[b], nR[b], (nR[b] ? 1e3*R[b]/nR[b] : 0)
      g += G[b]; nn += N[b]; s += S[b]; r += R[b] }
    printf "total: gather %.1f s, kNN %.1f s, scatter %.1f s, later rounds %.1f s; all %.1f s\n", g, nn, s, r, g + nn + s + r }' "$1"
