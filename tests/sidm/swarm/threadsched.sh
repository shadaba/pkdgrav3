#!/bin/bash
# Per-thread scheduler probes for a running pkdgrav3 job, on the node it runs on (sourced by sched128.pbs).
#   busy_threads PID     TIDs of the threads of PID using > 50% of a CPU over 3 s, main thread first
#   idle_cpus N          the N CPUs with the most idle time over 5 s (comma list, from /proc/stat)
#   pin_threads LIST     pin each busy thread of every rank to its own CPU from LIST (taskset -p, per thread)
#   sample OUT NSAMP     NSAMP 1-s samples: for each thread of every rank its CPU; running tasks on every CPU
#                        (all users); every CPU's clock (/proc/cpuinfo); schedstat (run, run-queue wait) at the
#                        start and end. sample_summary OUT prints one line per busy thread.
# Ranks are the processes named pkdgrav3 of this user; the rank number is OMPI_COMM_WORLD_RANK (or PMIX_RANK).
# MDL (bDedicated): the main thread is the MPI thread; the workers are created in order, so their TIDs ascend.

ranks() { pgrep -u $(id -u) -x pkdgrav3; }
rank_of() { tr '\0' '\n' < /proc/$1/environ 2>/dev/null | awk -F= '$1 == "OMPI_COMM_WORLD_RANK" || $1 == "PMIX_RANK" { print $2; exit }'; }
ticks() { for t in /proc/$1/task/[0-9]*; do awk -v t=${t##*/} '{ s = $0; sub(/^.*\) /, "", s); split(s, a, " "); print t, a[12] + a[13] }' $t/stat 2>/dev/null; done; }
busy_threads() {
  ticks $1 > /tmp/busy.$$.a; sleep 3; ticks $1 > /tmp/busy.$$.b
  awk -v main=$1 -v T=${BUSY_TICKS:-150} 'NR == FNR { a[$1] = $2; next } ($1 in a) && $2 - a[$1] > T { print ($1 == main ? 0 : 1), $1 }' \
    /tmp/busy.$$.a /tmp/busy.$$.b | sort -k1,1n -k2,2n | awk '{ printf "%s%s", (NR > 1 ? " " : ""), $2 } END { print "" }'
  rm -f /tmp/busy.$$.a /tmp/busy.$$.b
}
idle_cpus() {
  grep '^cpu[0-9]' /proc/stat > /tmp/idle.$$.a; sleep 5; grep '^cpu[0-9]' /proc/stat > /tmp/idle.$$.b
  awk 'NR == FNR { a[$1] = $5 + $6; next } { print substr($1, 4), $5 + $6 - a[$1] }' /tmp/idle.$$.a /tmp/idle.$$.b |
    sort -k2,2nr -k1,1n | head -$1 | awk '{ printf "%s%s", (NR > 1 ? "," : ""), $1 } END { print "" }'
  rm -f /tmp/idle.$$.a /tmp/idle.$$.b
}
pin_threads() {
  local cpus=(${1//,/ }) i=0 p t
  for p in $(ranks); do
    for t in $(busy_threads $p); do taskset -p -c ${cpus[$i]} $t > /dev/null && echo -n " $t->${cpus[$i]}"; i=$((i + 1)); done
  done; echo
}
sample() {   # OUT NSAMP
  local out=$1 p t k
  : > $out
  echo "# $(date +%T) $(hostname); SMT siblings of cpu0: $(cat /sys/devices/system/cpu/cpu0/topology/thread_siblings_list)" >> $out
  for p in $(ranks); do echo "rank $p $(rank_of $p) busy $(busy_threads $p)" >> $out; done
  snap() { for p in $(ranks); do for t in /proc/$p/task/[0-9]*; do echo "sched$1 $p ${t##*/} $(cat $t/schedstat 2>/dev/null)"
      awk -v n=$1 -v p=$p -v t=${t##*/} '{ s = $0; sub(/^.*\) /, "", s); split(s, a, " "); print "stat" n, p, t, a[8], a[10], a[12], a[13] }' $t/stat 2>/dev/null
      awk -v n=$1 -v p=$p -v t=${t##*/} '/^voluntary_ctxt_switches/ { v = $2 } /^nonvoluntary_ctxt_switches/ { print "csw" n, p, t, v, $2 }' $t/status 2>/dev/null
    done; done >> $out; }
  echo "time0 $(date +%s%N)" >> $out; snap 0
  for k in $(seq $2); do
    awk -v k=$k 'FNR == 1 { f = FILENAME; sub(/\/stat$/, "", f); n = split(f, q, "/") }
      { s = $0; c = s; sub(/^[^(]*\(/, "", c); sub(/\) .*$/, "", c); sub(/^.*\) /, "", s); split(s, a, " ")
        if (a[1] == "R") print "run", k, q[3], q[5], a[37], c }' /proc/[0-9]*/task/[0-9]*/stat 2>/dev/null >> $out
    awk -v k=$k '/^processor/ { c = $3 } /^cpu MHz/ { printf "mhz %d %d %.0f\n", k, c, $4 }' /proc/cpuinfo >> $out
    for p in $(ranks); do for t in /proc/$p/task/[0-9]*; do
      awk -v k=$k -v p=$p -v t=${t##*/} '{ s = $0; sub(/^.*\) /, "", s); split(s, a, " "); print "cpu", k, p, t, a[37], a[1] }' $t/stat 2>/dev/null
    done; done >> $out
    sleep 1
  done
  echo "time1 $(date +%s%N)" >> $out; snap 1
}
sample_summary() {   # OUT: per busy thread: rank, role (mpi, w<i> = worker i of the rank, global index g), CPU time
  # and run-queue wait as % of the window, CPUs used, samples sharing its CPU with another running task (ours /
  # others, most frequent other), mean clock of its CPU
  awk '$1 == "rank" { rk[$2] = ($3 == "busy" ? "?" : $3); wi = 0
        for (i = ($3 == "busy" ? 4 : 5); i <= NF; i++) { pid[$i] = $2; busy[$i] = 1; if ($i == $2) role[$i] = "mpi"; else { role[$i] = "w" wi; widx[$i] = wi++ } }
        nwr[$2] = wi }
    $1 == "time0" { t0 = $2 } $1 == "time1" { t1 = $2 }
    $1 == "sched0" { r0[$3] = $4; w0[$3] = $5 } $1 == "sched1" { r1[$3] = $4; w1[$3] = $5 }
    $1 == "stat0" { mf0[$3] = $4; ut0[$3] = $6; st0[$3] = $7 } $1 == "stat1" { mf1[$3] = $4; ut1[$3] = $6; st1[$3] = $7; hs = 1 }
    $1 == "csw0" { iv0[$3] = $5 } $1 == "csw1" { iv1[$3] = $5 }
    $1 == "run" && $6 != "awk" { who[$2 " " $5] = who[$2 " " $5] " " $4 ":" $6 }   # awk: this sampler
    $1 == "mhz" { mhz[$2 " " $3] = $4 }
    $1 == "cpu" { on[$4 " " $2] = $5; seen[$4] = seen[$4] (index(seen[$4], "," $5 ",") ? "" : "," $5 ","); ns = ($2 > ns ? $2 : ns) }
    END { dt = t1 - t0
      for (t in busy) {
        p = pid[t]; r = rk[p]; g = (role[t] == "mpi" || r == "?" ? "-" : r * nwr[p] + widx[t])
        shared_ours = 0; shared_other = 0; delete oth; mh = 0; nm = 0
        for (k = 1; k <= ns; k++) { c = on[t " " k]; if (c == "") continue
          mh += mhz[k " " c]; nm++
          n = split(who[k " " c], L, " "); o = 0; u = 0
          for (i = 1; i <= n; i++) { split(L[i], x, ":"); if (x[1] == t) continue; if (x[1] in busy) u = 1; else { o = 1; oth[x[2]]++ } }
          shared_ours += u; shared_other += o }
        best = ""; bn = 0; for (c in oth) if (oth[c] > bn) { bn = oth[c]; best = c }
        s = seen[t]; gsub(/,,/, ",", s); gsub(/^,|,$/, "", s)
        printf "rank %s %-4s g=%-3s tid %-8s cpu %5.1f%%  wait %5.1f%%  cpus %-14s shared: ours %2d others %2d %-14s of %2d samples  clock %4.0f MHz\n",
          r, role[t], g, t, 100 * (r1[t] - r0[t]) / dt, 100 * (w1[t] - w0[t]) / dt, s, shared_ours, shared_other, (best ? "(" best ")" : ""), nm, (nm ? mh / nm : 0)
        if (hs) printf "rank %s %-4s g=%-3s   user %5.1f%%  sys %5.1f%%  minor faults %7.0f/s  involuntary switches %6.0f/s\n", r, role[t], g,
          1e9 * (ut1[t] - ut0[t]) / dt, 1e9 * (st1[t] - st0[t]) / dt, 1e9 * (mf1[t] - mf0[t]) / dt, 1e9 * (iv1[t] - iv0[t]) / dt
      } }' $1 | sort -k2,2n -k3,3 -s
  awk '$1 == "mhz" { s += $4; n++; if ($4 < mn || !mn) mn = $4; if ($4 > mx) mx = $4 } END { printf "all CPUs clock: mean %.0f MHz, min %.0f, max %.0f\n", s / n, mn, mx }' $1
}
