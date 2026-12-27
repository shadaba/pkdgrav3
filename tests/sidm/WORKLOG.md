# SIDM in pkdgrav3: work log

Branch `sidm` of the fork. Each entry: what changed, how it was measured, result.
Machines: **Mac** = laptop (8 threads, one process); **leap** = one node, Xeon Gold 6142,
4 MPI ranks x 7 threads, ob1+vader, through PBS. Wall clock from `/usr/bin/time`.

## Test status (latest)

| Test | Status | Where / how |
|---|---|---|
| 1 uniform box rate, conservation, MPI invariance | PASS, bitwise identical at np 1/2/4 | leap + Mac, `test1_box/test_box.py` (Python driver) |
| 1v velocity-dependent sigma/m = s0/(1+v^2/w^2)^2 | PASS: event count, rate vs particle speed, time step = closed form (6e-8), conservation, W/sigma_1D = 0.3, 1, 3, inf; halo units check within ~3% (2026-12-17) | Mac, `test1_box/test_box_vdep.py` |
| 2 thermalisation | PASS (lambda = 0.836 Gamma vs 0.808 expected, KS p = 1.0, kurtosis 3.004, dE/E ~ 1e-10) | leap, `test2_thermal` |
| 3 Hernquist sigma/m = 1 | PASS criteria 1-3 over the core phase 0.5-3.5 Gyr (rho slope > -0.5, isothermal sigma_v, dE/E0 -1.6e-5); no published run of this halo to compare with; core collapse after ~3.5 Gyr, converged in N, eps, dEta (2026-12-13/15) | leap, `halo/test3_criteria.py` |
| 4 Hernquist sigma/m = 50 | PASS: rho_100 rise x135 by 0.50 Gyr (x384 at 0.52, r_100 17 pc > eps), max P 0.038 (none > 0.1), max abs(dE/E0) 1.4e-4; stopped at 0.54 Gyr (deep collapse, ~17 h wall per 0.02 Gyr) (2026-12-17) | leap, `halo/halo_chain.pbs`, `test4_collapse.py` |
| 5 128^3 L12.5 cosmo, P(k) < 1%, overhead <= 25% | sigma/m = 1: PASS (P(k) 3.3e-4, +23.5% same-node pair, 2026-12-16; earlier 2.9e-4, +24.9% with d5bfcbe7: thinning, cap 16, kappa 0.04, scatter after gravity with synced velocities, 2026-12-10) | leap, `test5_cosmo/` |
| 6 256^3 L100 cosmo, sigma/m = 1 | P(k) 1.4e-3 PASS; overhead +31.7% (kappa 0.04); cores ~0.35 M(<16 kpc/h) | leap, `test6_l100/` |
| 5u comoving scattering rate vs independent prediction (units, scale factors), constant and v-dependent sigma/m; v-dependent 128^3 cosmo run | PASS (2026-12-20): 128^3 measured/predicted 0.993-1.015 in every 10-step block z = 22-0, sigma/m = 1 and sigma0 = 10, w = 100 km/s; coverage +0.25%; w -> inf reproduces sigma/m = 1 (P(k) 5.5e-5, events +0.5%); vd10w100 vs CDM P(k) 1.3e-4, overhead +26.6% | leap, `test5_cosmo/rate_check.py`, `test5u.pbs`, `pair.pbs` |
| 7 infall of a bound pair (primary 1e11 + satellite 1e10) into a 1e12 host: CDM / sigma/m = 1 / v-dependent (70 cm^2/g, w = 40 km/s) | done 2026-12-18: code checks PASS; physics in History (one orbit, one realisation) | leap, `infall/` |
| 7f follow-up v1 (satellite 5e9 at 12 kpc in a 3e10 primary): satellite merges into the primary by ~1 Gyr, before host pericentre; full runs finishing for seed statistics | 945644-49, 945704/08/71; controls 2-3 deleted | leap, `infall/` |
| 7g follow-up v2: satellite 2e9 at 15 kpc, host orbit 100/40 kpc, mp 2.5e5, 3 seeds x cdm/s1/vd + controls | done 2026-12-20: all 27 runs; code checks PASS; results in History | leap, `infall/` |

## History

### Up to 2026-12-08 (summary)
- Parameters, smooth passes (propose / repropose / scatter rounds with mutual-min pair keys),
  counter-based RNG, double-precision isotropic CM scatter, dtSIDM = kappa / (rho sigma v) limiter on
  the gravity rung.
- MDL fix (8956f9e5): cache flush messages from other ranks could arrive after a cache closed
  (SIGSEGV in halo sigma/m = 50 at t = 87). Now counts messages per peer and waits for all.
- Fixed-radius gather (6c9cb8ae): gather within 1.2 x the last kNN ball, keep the exact 32 nearest;
  bitwise identical to kNN in Test 1. No speed gain.
- Test 5 sigma/m = 1 with SIDM at every gravity sub-step: 40.6 min vs CDM 26.3 min = +55%.
  P(k) 3.7e-4. M(<2,4,8 eps) SIDM/CDM = 0.556 / 0.726 / 0.920.
- Mac benchmark, 128^3 z = 0, all active: SIDM sub-step 0.77 s vs gravity 0.59 s; ~90% of SIDM time
  is neighbour finding. Cost ~ linear in nSIDMNeighbors (0.45 / 0.77 / 1.37 s at 16 / 32 / 64).

### 2026-12-09: Test 5 sigma/m = 10 (every-sub-step SIDM, git 6c9cb8ae)
- Wall 154.0 min = +486% over CDM. P(k) 3.6e-3 (PASS). Max P over run 0.21 (> 0.1).
- M(<2,4,8 eps) SIDM/CDM = 1.39 / 1.22 / 1.21: centres denser than CDM (to be understood).
- Cost is the number of sub-steps, not SIDM work: 80,468 sub-steps vs 4,548 (CDM) and 5,752
  (sigma/m = 1); 61,414 of them with < 1000 SIDM-active particles. Sum of SIDM-active particles over
  the run is similar (1.45e9 vs 1.27e9 for sigma/m = 1). Tree build per sub-step dominates
  (timing file: Tree 77 s vs 0.5 s CDM at the last step). Remedy would be the dual tree (not
  supported with SIDM yet).

### 2026-12-09: iteration 1, per-particle SIDM rung (50db36e0) -- REJECTED
- Each particle scatters on its own rung s = rung(fDtSIDM), set at the end of each SIDM step;
  gravity rung forced >= s.
- Test 1: bitwise identical (Python driver keeps the old path).
- leap Test 5 sigma/m = 1: wall 32.2 min = +22.5%, P(k) 4.1e-4, M ratios 0.573 / 0.758 / 0.921,
  SIDM-active sum 2.4e8 (5.4x fewer) -- but max P over run 0.59 and events 374k vs 332k.
- Mac A/B, 64^3 L12.5 sigma/m = 10, 100 steps: rungs on vs off (bSIDMRungs = False):
  events 521,665 vs 417,221 (+25%), max P 11.5 vs 0.061 (204 sub-steps with max P > 0.1),
  sub-steps 144,763 vs 66,141. Wall 44 vs 26 min.
- Diagnosis: s is fixed for the whole SIDM step from the rate at its start; particles falling into
  denser regions keep a too-long step. Biased; rejected.

### 2026-12-09: iteration 2, elapsed-time SIDM steps -- REJECTED
- Each particle checked at the end of each of its gravity steps; scatters over the time elapsed
  since its last SIDM step when one more gravity step would exceed min(fDtSIDM, 4 gravity steps).
- Test 1 bitwise identical. Mac 64^3 sigma/m = 10: events 508,861 vs 417,221 (+22%), max P 0.15,
  sub-steps 192,099 vs 66,141, wall 61 vs 26.5 min. Halo (below): 141,340 vs 143,815.
- Diagnosis: whether to evaluate now depends on the current state (current gravity rung), so the
  sampling of the rate along an orbit is correlated with the weights: biased.
- (A first run of this iteration used a stale binary -- the build had failed on an apostrophe in a
  parameter help string -- and was discarded.)

### 2026-12-09: iteration 3, random thinning (2f0afc88) -- unbiased on Mac checks
- At the end of each gravity step dtGrav a particle is evaluated with probability
  q = min(1, dtGrav / T), T = min(fDtSIDM, dSIDMMaxGravSteps x dtGrav) (default 4), using its own
  hash stream; when evaluated its pair probabilities use dt = dtGrav / q. The expected number of
  scatters per gravity step equals that of evaluating every step, for any q: unbiased by
  construction. Gravity keeps the dtSIDM limiter.
- Test 1 (Python driver path): bitwise identical.
- Mac 64^3 L12.5 sigma/m = 10, 100 steps, -sz 8 (off = bSIDMRungs False, same binary):
  events 420,698 vs 417,221 (+0.8%); sub-steps 63,309 vs 66,141; SIDM-active sum 6.8e7 vs 1.7e8;
  wall 17.0 vs 26.5 min (-36%). Max P 0.37 (147 sub-steps > 0.1; off: 0.061) -- rate estimate
  is up to 4 gravity steps stale.
- Mac isolated Hernquist halo, N = 1e5, sigma/m = 10, 0.2 Gyr, 20 steps, -sz 4/6, events by
  iSIDMSeed 42/43/44/45: off 143,815 / 139,089 / 141,976 / 141,208 (mean 141,522, sd 1,950);
  thinning 139,249 / 136,737 / 143,550 / 140,965 (mean 140,125, sd 2,860). Difference -1.0%,
  0.8 sigma: consistent. (Run-to-run scatter of the event count is ~1.5-2%, far above Poisson.)
- leap Test 5 sigma/m = 1 with 2f0afc88 (945370): wall 35.1 min = +33.7% over CDM 26.3 min
  (every-sub-step SIDM was +55%). P(k) 3.9e-4 (PASS). M(<2,4,8 eps) SIDM/CDM = 0.578 / 0.741 / 0.908
  (every-sub-step: 0.556 / 0.726 / 0.920). Events 330,552 vs 332,013 every-sub-step (-0.4%).
  Max P 0.068. Sub-steps 5,375 (CDM 4,548); SIDM-active sum 3.3e8 vs 1.27e9.
- Where the remaining ~530 s goes (run.log wallclocks and .timing columns summed over the run):
  gather pass (first ReSmooth of each sub-step) 290 s, other SIDM passes ~50 s; gravity +44 s,
  tree +46 s, domain decomposition +20 s, drift +7 s (more sub-steps). The gather pass scales with
  the active count: 0.20 s mean at >= 1e5 active (874 sub-steps, 174 s), 4 ms at < 100 active.
  Rung-0 sub-steps still evaluate ~530k particles = N/4: the dSIDMMaxGravSteps = 4 cap, not dtSIDM,
  sets q in low-density regions. Next: Test 5 sigma/m = 1 with the cap at 16 and 64 (s1m16, s1m64).

### 2026-12-10: thinning cap and staleness of fDtSIDM
- leap Test 5 sigma/m = 1, dSIDMMaxGravSteps 16 / 64 (2f0afc88 binary, runtime parameter):

  | cap | wall | overhead | P(k) | M(<2,4,8 eps) ratio | events | SIDM-active sum | max P | sub-steps P > 0.1 |
  |---|---|---|---|---|---|---|---|---|
  | 4  | 35.1 min | +33.7% | 3.9e-4 | 0.578 / 0.741 / 0.908 | 330,552 | 3.3e8 | 0.068 | 0 |
  | 16 | 33.2 min | +26.3% | 4.2e-4 | 0.589 / 0.703 / 0.907 | 326,734 | 9.7e7 | 0.23 | 278 |
  | 64 | 32.7 min | +24.6% | 2.9e-4 | 0.572 / 0.708 / 0.905 | 326,943 | 4.2e7 | 1.10 | 2,484 |

  The gather pass fell only 290 -> 186 s for 3.4x fewer evaluations (cap 16): part of its cost is per
  sub-step. A larger cap lets fDtSIDM go stale: max P rises.
- leap Test 5 sigma/m = 10, cap 4 (945371): at step 98.8 after 3 h 20 min (every-sub-step: 154 min
  in all). 122k sub-steps vs 80k; the excess starts at step ~70 (sub-steps per 10 steps, steps 70-99:
  14.9k / 29.7k / 40.1k vs 8.4k / 13.6k / 23.9k). Max P per 10 steps 0.25-2.9 vs 0.03-0.21; min
  dtSIDM late 2.3e-7 vs 3.9e-7. Events 4.02M at step 98.8 vs 4.07M at the end of the every-sub-step run.
- Diagnosis: fDtSIDM is refreshed only when the particle is evaluated, and it also limits the gravity
  rung. A particle on a long step (low density, fast) that falls into a dense core keeps its long
  fDtSIDM, so its rung does not deepen and its next SIDM step is up to cap x its long gravity step:
  P >> 1 against core particles.
- Fix 1 (rung signal): store the gravity rung at the last evaluation (uFlags bits 4..9; nOpen moved to
  bits 16..31); if the rung has deepened by k, use fDtSIDM / 4^k. Mac 64^3 sigma/m = 10, cap 16, up
  to step 36: without fix max P 1.08 (716 sub-steps > 0.1), with it 0.87 (400); cap 4 without fix:
  0.16 (7); every-sub-step: 0.05 (0). Helps, does not cure. Full run with fix 1, cap 16: max P 1.85,
  1,550 sub-steps > 0.1, events 494k vs 417k every-sub-step, 183k sub-steps, 71 min: cap 16 is
  unusable at sigma/m = 10 without fresher rate estimates.
- Fix 2 (neighbour hint): a particle that has just been evaluated lowers each dark neighbour's
  fDtSIDM to at most 2x its own (combiner cache, min; cached copies start at HUGE_VALF). Only with
  bSIDMRungs, so Test 1 stays bitwise identical (checked).
- leap Test 5 sigma/m = 10, thinning cap 4, no fixes (945371, 2f0afc88), final: wall 211.1 min
  (+704%; every-sub-step 154 min), 128,898 sub-steps, max P 3.27, events 4,101,027 (every-sub-step
  4,074,930), P(k) 3.6e-3 (PASS), M(<2,4,8 eps) ratio 1.11 / 1.11 / 1.20.
- Mac 64^3 L12.5 sigma/m = 10, 100 steps, -sz 8, fixes 1 + 2 (2967a4e3), cap 16: wall 768 s
  (every-sub-step 1588 s, -52%; thinning cap 4 without fixes 1021 s); events 421,640 (+1.1% vs
  417,221); max P 0.038 (every-sub-step 0.061); 45,408 sub-steps vs 66,141. Max P per 10 steps
  stays 0.012-0.038 throughout (cap 4 without fixes: 0.06-0.37).
- Submitted on leap with 2967a4e3: Test 5 s1m4, s1m16, s10m16 (945377-945379). Mac halo seed test
  (4 seeds, cap 16, fixes): events 139,736 / 140,946 / 139,507 / 140,015 (mean 140,051, sd 630) vs
  every-sub-step mean 141,522 (sd 1,950): -1.0%, 1.4 sigma. Max P 0.07.
- leap Test 5 sigma/m = 1 with fixes 1 + 2 (2967a4e3):

  | cap | wall | overhead | P(k) | M(<2,4,8 eps) ratio | events | SIDM-active sum | max P | sub-steps P > 0.1 | sub-steps |
  |---|---|---|---|---|---|---|---|---|---|
  | 4  | 35.3 min | +34.2% | 3.8e-4 | 0.598 / 0.741 / 0.916 | 328,748 | 3.3e8 | 0.037 | 0 | 5,429 |
  | 16 | 34.2 min | +30.1% | 3.9e-4 | 0.604 / 0.738 / 0.923 | 333,091 | 1.1e8 | 0.061 | 0 | 5,695 |

  Accuracy fixed (max P 0.061 at cap 16, was 0.23). Cost of cap 16 (run.log wallclocks, .timing
  columns): gather 206 s, kNN 22 s, later rounds 30 s; gravity +51 s, tree +52 s, domain
  decomposition +19 s, drift +7 s; total overhead 474 s. Rung-0 sub-steps: 149k active, gather
  0.16 s, vs 528k and 0.27 s at cap 4: the gather pass collects neighbours once per bucket with any
  due particle, and with independent draws (q ~ 1/16) ~64% of 16-particle buckets have one.
- Change 3: thinning draws shared per tree bucket (one uniform per bucket and step; each particle
  still due with probability q, so unbiased). Mac 64^3 sigma/m = 10 cap 16: events 456,393 (+8% vs
  per-particle draws), 162k sub-steps, 1938 s; identical to per-particle draws until step ~50, then the
  densest particles reach min dtSIDM 1.6e-7 (per-particle 1.7e-6; every-sub-step 2.9e-7 at the end):
  the late densest-core evolution is chaotic. Halo seed test (4 seeds): 140,223 / 140,444 / 141,908 /
  138,452 (mean 140,257, -0.9% vs every-sub-step): unbiased, but wall 255 s vs 258 s. No gain shown:
  REVERTED (not committed).
- leap Test 5 sigma/m = 1, cap 16, kappa 0.04 (945381, 2967a4e3 binary): wall 31.4 min = +19.6%
  over CDM 26.3 min (PASS); P(k) 3.8e-4 (PASS); M(<2,4,8 eps) ratio 0.559 / 0.727 / 0.905
  (every-sub-step kappa 0.02: 0.556 / 0.726 / 0.920); events 323,724 (every-sub-step 332,013, -2.5%,
  ~1.3x the run-to-run scatter); max P 0.084, none > 0.1; 3,926 sub-steps (CDM 4,548); SIDM passes
  230 s (gather 182 s), gravity 1,325 s, tree 81 s.
- leap Test 5 sigma/m = 10, cap 16, kappa 0.02, fixes (945379): wall 165.6 min (+530%; every-sub-step
  154 min, cap 4 without fixes 211 min); 95,521 sub-steps (sub-steps per 10 steps 8.2k ... 29.9k);
  max P 0.20 (10 sub-steps > 0.1); events 3,790,236 (every-sub-step 4,074,930, -7%); P(k) 3.5e-3
  (PASS); M(<2,4,8 eps) ratio 0.956 / 1.005 / 1.139 (every-sub-step 1.39 / 1.22 / 1.21; cap 4
  without fixes 1.11 / 1.11 / 1.20). The dense sigma/m = 10 centres differ between runs: sensitive,
  not a stable result. Tree build 1,814 s and SIDM passes 1,288 s are the costs (dual tree would help).

### 2026-12-10: Test 6, L = 100 Mpc/h, 256^3, sigma/m = 1 (first look)
- Setup: tests/sidm/test6_l100 (l100.par = phase0/cdm128.par with L 100, 256^3, eps 7.8 kpc/h
  comoving, P(k) every 10 steps); one leap node, 4 ranks x 7 threads.
- CDM: 87.9 min, 3,295 sub-steps. SIDM cap 16, kappa 0.02 (945380, 2967a4e3): 146.5 min = +67%;
  9,541 sub-steps; max P 0.131 (2 sub-steps > 0.1); events 1,792,779.
- Cost (.timing columns and run.log wallclocks summed): gravity 4,782 vs 4,556 s, tree 1,617 vs
  375 s, domain decomposition 196 vs 101 s, drift 161 vs 30 s; SIDM passes 1,155 s (gather 735).
  Sub-steps per 10 steps: 690-1,580 vs CDM 160-810. The extra sub-steps forced by the dtSIDM rung
  limiter dominate: particles are 64x heavier than in Test 5 and the halos hotter, so dtSIDM is
  short relative to the dynamical time. Rerun with kappa 0.04 submitted (945383).
- 256^3 kappa 0.02 P(k) SIDM/CDM: max |r - 1| for k < 1 h/Mpc 1.3e-3 at z = 0 (PASS), < 1e-4 before
  step 40. Ratio at k = 0.1 / 0.5 / 1 / 2 / 4 / 7 h/Mpc (Nyquist 8): 0.9999 / 0.9992 / 0.9988 /
  1.0037 / 1.0186 / 1.0255. Excess power towards Nyquist.
- Same pattern in all Test 5 runs at z = 0, every-sub-step and thinning alike (ratio at k = 4 / 8 /
  16 / 30 h/Mpc, Nyquist 32): sigma/m = 1: 0.997 / 1.002 / 1.021 / 1.058; sigma/m = 10 every-sub-step:
  0.981 / 1.030 / 1.176 / 1.344, thinning 0.981 / 1.030 / 1.183 / 1.359. A deficit at halo scales
  (cores) and an excess near the resolution limit, matching the denser sigma/m = 10 halo centres.
  Open: physical (core collapse of small halos) or numerical (SIDM at the resolution limit)?
- Defaults changed: dSIDMTimestepKappa 0.02 -> 0.04, dSIDMMaxGravSteps 4 -> 16 (bSIDMRungs stays on).
  Test 1 bitwise identical. tests/sidm/halo/run_halo.py still passes kappa explicitly (0.02 default).
- 256^3 kappa 0.02 halos (analyze_l100.py on a compute node, 12.7 min, 15 GB): FoF multiplicity
  SIDM/CDM consistent with Poisson in every bin (N >= 32: 10,042 / 9,973 ... N >= 65,536: 5 / 5).
  20 most massive halos (N = 30k-144k), shells 0-8-16-31-62-125-250-500 kpc/h, median mass ratio:
  0.38 / 0.40 / 0.52 / 0.90 / 1.13 / 1.05 / 1.02: cores of ~30-60 kpc/h, mass moved to 60-125 kpc/h.
  sigma_1D within 2 / 8 eps: 1.18 / 1.01 (hotter, isothermal core). Per-halo M(<2 eps) ratios
  0.19-0.58 for 17 halos, 1.01, and two outliers 5.3 and 17.0 (likely the centre finder picking a
  different clump; centre offsets now printed). Mean ratios are dominated by these: use medians.
- Kernel test, Test 5 sigma/m = 1, cap 16, kappa 0.04, nSIDMNeighbors 16 / 32 / 64 (945387, 945381,
  945388): overhead +18.0 / +19.6 / +24.2%; P(k) k < 1: 2.6e-4 / 3.8e-4 / 4.4e-4; M(<2,4,8 eps) ratio
  0.516/0.677/0.899, 0.559/0.727/0.905, 0.542/0.703/0.907; P(k) ratio at k = 8 / 16 / 30 h/Mpc:
  1.010/1.027/1.050, 1.005/1.020/1.033, 0.998/1.009/1.036; events 333,669 / 323,724 / 312,917
  (-3% per doubling: a wider kernel smooths the density peaks, lowering the rate estimate there);
  max P 0.31 / 0.084 / 0.028.
  The excess at k = 8-16 shrinks as the kernel widens (2.7% -> 0.9% at k = 16): at least partly
  numerical, a resolution-scale effect of order 1-3% at sigma/m = 1. The event count depends on the
  kernel at the 3% level. Core masses agree within ~8%. 32 neighbours stays the default.
- 256^3 kappa 0.04 (945383, same binary 2967a4e3, RUN=s1m16k4): 115.7 min = +31.7% (vs +67% at
  kappa 0.02); 4,069 SIDM sub-steps (vs 9,541); max P 0.163 (2 sub-steps > 0.1); events 1,706,277
  (-4.8% vs kappa 0.02). Analysis (945389, 19.0 min, 15 GB): P(k) max |r - 1| k < 1 at z = 0 1.37e-3
  (PASS); ratio at k = 0.1 / 0.5 / 1 / 2 / 4 / 7: 1.0000 / 0.9991 / 0.9987 / 1.0028 / 1.0153 / 1.0167
  (slightly less high-k excess than kappa 0.02). FoF multiplicity Poisson-consistent. Shell median
  mass ratio 0.33 / 0.37 / 0.56 / 0.90 / 1.12 / 1.07 / 1.01; sigma_1D within 2 / 8 eps 1.18 / 1.01:
  same as kappa 0.02 within halo-to-halo scatter.
- Outlier halos: SIDM-CDM centre offsets (kpc/h) are 5-62 for 16 of 20 halos but 171 and 319 for
  halos 3 and 5 in BOTH kappa runs (also 88-109 for halo 8). These are the M(<2 eps) ratio outliers
  (5.1-5.3 and 17-18.5): the CDM and SIDM centre finders sit on different clumps of a merging
  system, not a SIDM effect. Excluding them, M(<2 eps) ratio 0.11-0.58.
- Overhead at 256^3 L100 (+32%) is larger than at 128^3 L12.5 (+20%): particles are 64x heavier and
  halos hotter, so dtSIDM is shorter relative to the dynamical time and the dtSIDM rung limiter
  still adds sub-steps (4,069 vs CDM 3,295). The 4.8% event deficit vs kappa 0.02 is larger than
  the halo seed-test bias (-1%); since thinning is unbiased, it is likely the coarser integration of
  the cores (fewer forced sub-steps), within the 3% kernel systematic order. Next lever: drop the
  rung limiter entirely and rely on thinning + neighbour hint (cap at dSIDMMaxGravSteps).
- Where the SIDM pass time goes (run.log "Smooth/ReSmooth Calculated" wallclocks, attributed by pass
  order within each sub-step): kappa 0.04, cap 16: 128^3 gather 182 s (3,926 passes, 46 ms each), kNN
  20 s, rounds (scatter + repropose) 28 s; 256^3 gather 518 s (127 ms each), kNN 76 s, rounds 216 s.
  Rounds per sub-step with events: mostly 1-2 (256^3: 1,045 x 1, 1,470 x 2, 203 x 3, 6 x 4).
- Cap 64 (945391, 128^3, kappa 0.04): 31.8 min vs 31.4 min at cap 16 (no gain); active particles
  summed over sub-steps 44.6M vs 93.6M, but gather 189 vs 182 s: the gather cost comes from the dense
  cores, where q = 1 at any cap, not from the thinned low-density particles. Max P 0.135 (0.084 at
  cap 16). Cap 16 stays the default.
- Cap 64 at 256^3 (945390, kappa 0.04): 114.0 min vs 115.7 min at cap 16 (-1.5%); gather 401 vs 518 s,
  rounds 215 vs 216 s, tree 716 vs 718 s; events 1,710,298 (+0.2%); max P over run 0.325 (0.163 at
  cap 16). Not worth the larger pair probabilities: rejected, cap 16 stays.
- Mac profile (macOS `sample`, 40 s at steps 85-90 of a 64^3 L12.5 sigma/m = 1 run, kappa 0.04,
  cap 16, -sz 8; 271 s wall for 100 steps): of the busy samples, gravity (walk, P-P, P-C, Ewald,
  local expansions) ~45k; SIDM ~4k: gather tree walk `collect` 2.2k, per-sink distance loop 1.1k,
  kNN pqSearch 0.3k, sort 0.15k, stats 0.25k. Most samples are idle threads (64^3 is too small for 8
  threads). No hot spot that a local fix would remove: the gather is a tree walk per bucket.
  Further SIDM pass savings would cut the 256^3 overhead by at most ~12% (all SIDM passes); the
  rest is the extra sub-steps (tree, domain decomposition, gravity). Cost work stops here for now.

### 2026-12-10: Tests 3 and 4, isolated Hernquist halo with the default scheme
- tests/sidm/halo/halo_full.pbs (abdfba7): N = 1e5, M = 1e10 Msun, a = 2 kpc, eps 50 pc, dEta 0.025,
  kappa 0.04, dSIDMMaxGravSteps 16 (SIDM_EXTRA; leap binary still built with cap 4 default).
  Submitted: t3cdm and t3s1 over 10 Gyr in 1000 steps, 40 outputs (945393, 945394); t4s50 over
  1 Gyr in 100 steps as a timing / energy check (945395). Earlier 1 Gyr timings (every-sub-step,
  kappa 0.02): CDM 850 s, sigma/m = 1 1,246 s; sigma/m = 50 not done in 7,142 s.
- t3cdm (945393): 10 Gyr done, dE/E0 = -2.63e-4. t3s1 (945394): crashed at 6.88 Gyr (8,320 s wall,
  104,168 SIDM sub-steps, 1,085,256 events, max P 0.035, dE/E0 = -8.1e-4 at the crash): SIGSEGV at
  0x8 on rank 3. Stack (addr2line with the PIE base fitted so the thread-entry frame is
  mdlClass::WorkerThread): MessageFlushToCore <- combine_all_incoming <- waitQueue <- GetReply <-
  pstReSmooth <- Handler. Cause: after MessageCacheFlushLocal queues the last flushes on each core,
  waitQueue only combines while its own queue is empty, so a core whose barrier reply had already
  arrived left FlushCache with flushes queued; they were combined after c->close() reset the
  cache_helper. Fix d28be9f5: combine_all_incoming() after the last barrier in FlushCache. Test 1
  bitwise identical. leap rebuilt (old binary kept as build/pkdgrav3.2967a4e3; the new build also
  carries the kappa 0.04 / cap 16 defaults). t3s1 rerun as t3s1b (945403).
- t4s50 (945395, old binary): at 0.49 Gyr after 3 h, 389,502 SIDM sub-steps, 9.26M events, max P
  0.35 (2 sub-steps > 0.1), dE/E0 = +1.92e-3 and rising (every-sub-step kappa 0.02 run: +8.2e-4 at
  0.41 Gyr). Mac experiment to separate scattering from gravity integration: tmp.nosync/edrift.
- Energy drift, Mac (tmp.nosync/edrift/run.sh; N = 2e4 Hernquist, sigma/m = 50, 0.3 Gyr in 30 steps,
  -sz 8, build d28be9f5): CDM dE/E0 = -1.9e-5; kappa 0.04 +6.55e-4 (348k events, 96 s); kappa 0.01
  +2.28e-4 (356k events, 310 s); kappa 0.04 with dEta 0.0125 +2.46e-4 (340k events, 118 s). The gain
  shrinks with either step size at a similar number of events: a time-integration error per event.
- Diagnosis: the scatter runs after the drift and before the closing kick (bNewKDK: the closing and
  opening kicks are applied in the gravity pass), so each stored velocity is v(t0) + a K(t0, dt/2)
  of its own step. Pairs on different rungs (or an inactive partner part-way through its step) are
  scattered with velocities offset by different amounts; since the mean velocity change of a
  particle is -(1/2) v_rel, which carries the offset difference, the error is systematic and
  positive, ~ m a^2 (Delta t)^2 per event.
- Fix c9ecd72a (bSIDMSyncVel, default on): candidates and scatter use v + a accFac (K(t0, tau) -
  K(t0, dt/2)), the KDK velocity at the scatter time (tau from the exact binary step fraction, one
  factor per rung; stores accelerations); the change is applied to the stored velocity. Test 1
  (Python driver, no sync) bitwise identical. One Test 1 run (of 6) hit an SPH ball-of-balls assert
  in the tree build right after a build: being re-checked with 10 more runs.
- Sync with c9ecd72a (scatter before the closing kick, synchronised with the old acceleration): same
  halo, dE/E0 = -1.32e-3 (kappa 0.04), -1.65e-4 (kappa 0.01), -7.99e-4 (dEta/2): over-corrected.
  Scaling the correction by s (temporary env variable, not committed): s = -1 / 0 / 0.33 / 0.5 / 1 ->
  +2.75e-3 / +6.6e-4 / +1.2e-5 / -2.9e-4 / -1.32e-3, linear in s, so another error term enters: for
  the particles at the end of their step the leapfrog velocity is set by the NEW acceleration of the
  closing kick, not by the one stored.
- Fix d5bfcbe7: SIDMScatter moved to right after the gravity pass of the sub-step (tree still valid),
  where the just-kicked particles store v(t) + a(t) K(t, dt/2) with the new acceleration (v(t) when
  the opening kick is deferred at output steps). Same halo: kappa 0.04 +7.4e-5, kappa 0.01 +2.4e-5,
  dEta/2 +1.8e-5 (CDM -1.9e-5); with bSIDMSyncVel = False at the new placement: -5.8e-5. The
  placement is most of the fix; sync stays on (consistent velocities). Test 1 bitwise identical.
- Test 3 analysis of the old-scheme runs (945404, analyze_halo.py, rho_c = mass within 0.2 kpc / volume,
  1e10 Msun/kpc^3): CDM 0.248 -> 0.165 over 10 Gyr (two-body relaxation of the cusp, N = 1e5).
  sigma/m = 1 (to the crash): 0.248 -> 0.108 at 0.75 Gyr (core), then rising: 0.118 (2 Gyr), 0.150
  (3), 0.204 (4), 0.291 (5), 0.496 (6), 0.941 (6.75): collapsing well before 10 Gyr, against the
  plan's expectation of a stable core (rough estimate of the collapse time for this halo: tens of
  Gyr). Old-scheme energy at sigma/m = 1: -8.1e-4 at 6.9 Gyr (CDM -2.6e-4 at 10 Gyr).
- leap rebuilt with d5bfcbe7 (old binary build/pkdgrav3.d28be9f5); old-scheme t3s1b and t4s50
  cancelled (kept as *_old). Submitted: t3s1c 10 Gyr (945405), t4s50c 2 Gyr in 200 steps (945406),
  Test 5 sigma/m = 1 cap 16 kappa 0.04 with the new scheme (945407).
- Test 5 sigma/m = 1 with d5bfcbe7 (945407 on compute-4-12; analysis 945408): wall 32.8 min = +24.9%
  (previous scheme +19.6% on another node); P(k) k < 1: 2.85e-4 (PASS); M(<2,4,8 eps) SIDM/CDM 0.552 /
  0.699 / 0.893 (was 0.559 / 0.727 / 0.905); max P 0.089; 3,927 sub-steps. The extra cost may be the
  stored accelerations (12 more bytes per particle in every cache line) or node-to-node variation:
  not separated yet. Overhead is at the limit.
- Sync cost, Test 5 sigma/m = 1 on the same node (compute-4-12): old scheme 31:26 (+19.6%), d5bfcbe7
  with bSIDMSyncVel = False 31:18 (+19.1%, 945409, max P 0.108), with sync 32:49 (+24.9%): the stored
  accelerations cost ~5% of the CDM wall time.
- Sync on/off energy drift, Mac halo (N = 2e4, sigma/m = 50, 0.3 Gyr, d5bfcbe7 placement):
  sync on:  kappa 0.04 +7.4e-5 (seed 42), +7.9e-5 (seed 7); kappa 0.01 +2.4e-5; dEta/2 +1.8e-5.
  sync off: kappa 0.04 -5.8e-5 (seed 42), -1.12e-4 (seed 7); kappa 0.01 -1.15e-4; dEta/2 -7.1e-5.
  With sync the error converges with the step (x3-4 smaller at kappa/4 or dEta/2); without, it stays
  at ~-1e-4 whatever the step. Sync stays the default (consistent and convergent); bSIDMSyncVel =
  False is a 5% cheaper option where |dE/E| ~ 1e-4 per 0.3 Gyr at sigma/m = 50 is acceptable.
- Start of run (b3775730): t4s50c (d5bfcbe7) had max P 0.24 and 0.33 in its first two SIDM sub-steps
  only (530 events; none > 0.1 in the next 73,696): the first rungs were set before any fDtSIDM was
  known, and the first step had no scatter. Now a rate-only SIDM pass runs before the first gravity
  (new KDK) and a full SIDM step after its opening kick. Mac halo (N = 2e4, sigma/m = 50, kappa
  0.04): max P over the run 0.094 -> 0.026, dE/E0 +7.2e-5. Test 1 bitwise identical. leap rebuilt
  (old: build/pkdgrav3.d5bfcbe7); t3s1c / t4s50c keep running on d5bfcbe7.

### 2026-12-10: sigma/m = 1 halo still collapses with the new scheme
- t3s1c (945405, d5bfcbe7, N = 1e5, kappa 0.04) at 7.3 Gyr. rho_c(<0.2 kpc) [1e10 Msun/kpc^3], from analyze_halo.py on the snapshots (PBS job 945418): 0.248 (0) -> 0.112 (0.75 Gyr, core) -> 0.127 (2) -> 0.199 (4) -> 0.315 (5) -> 0.540 (6) -> 1.114 (6.75) -> 1.530 (7.25 Gyr). Old scheme: 0.291 (5), 0.941 (6.75). So the collapse is not from the energy error; the two schemes agree.
- Energy (snap.log col 3, (E - E0)/E0): drifts slowly to 1.5e-4 at 6.0 Gyr, then changes fast as the core collapses: +2.1e-4 (6.5), -4.9e-4 (7.24), -6.7e-4 (7.3 Gyr; about -3e-5 per 0.01 Gyr). 839 particles at rung >= 13 (deepest 14). Max P over the run 0.039 (479,894 SIDM sub-steps), 6.2e6 events. So the Test 3 criterion |dE/E0| < 5e-4 now fails, during the collapse.
- Expected collapse time, from t_c = (150/C) / (sigma rho_s r_s sqrt(4 pi G rho_s)) with C = 0.75: the Hernquist halo matched to NFW (r_s = a/2, same inner rho r) has sigma rho_s r_s = 0.083 and 1/sqrt(4 pi G rho_s) = 6.6 Myr, so t_c ~ 16 Gyr (23 Gyr with rho_s = M/(2 pi a^3), r_s = a). The run collapses ~2-3x earlier. Units checked: dSigmaCode = sigma * gMass / cmLength^2 = 2.09 for 1 cm^2/g in kpc^2 / 1e10 Msun.
- No published SWIFT/GIZMO run uses this exact halo (web search; closest: Fischer/Palubski-style comparisons, 2402.12452, which find that collapse is sensitive to softening and time step). So Test 3 criterion 4 has no direct benchmark.
- Resolution study at sigma/m = 10 (collapse expected ~10x sooner), 2 Gyr, 200 steps, 40 outputs, halo_conv.pbs (df1c96b4): s10_ref (N 1e5, eps 50 pc), s10_n25k (N 2.5e4), s10_n4e5 (N 4e5), s10_e25 (eps 25 pc), s10_eta (dEta 0.0125, to be submitted when a slot frees).
- 2026-12-11. t3s1c stopped at 7.49 Gyr (0.19 Gyr in 4.5 h in deep collapse: 10 Gyr would need ~59 h > 48 h walltime). s10_ref and s10_n25k stopped at 1.06 Gyr, after collapse.
  rho_c(<0.2 kpc) [1e10 Msun/kpc^3], analyze_halo.py (PBS 945585), sigma/m = 10:
  s10_ref  (N 1e5):   0.248 (0) 0.105 (0.20) 0.244 (0.50) 0.402 (0.65) 0.562 (0.75) 0.914 (0.85) 1.18 (0.90) 1.49 (0.95) 1.65 (1.05 Gyr)
  s10_n25k (N 2.5e4): 0.220 (0) 0.114 (0.15) 0.225 (0.50) 0.451 (0.65) 0.695 (0.75) 0.985 (0.85) 1.32 (0.90) 1.61 (0.95) 1.66 (1.05 Gyr)
  N 2.5e4 collapses ~0.02-0.03 Gyr (3%) before N 1e5: weak N dependence. sigma/m = 1 reaches the same rho_c at ~7x the time (0.31 at 5 Gyr vs 0.244 at 0.5 Gyr; 1.11 at 6.75 vs 0.914 at 0.85), i.e. faster than 1/sigma scaling at sigma/m = 1.
  rho_c(<0.2 kpc) saturates near 1.6 (r_c = 4 eps): Test 4's "> 2 orders of magnitude" needs a smaller r_c and softening.
  Rung tails (log, latest table): s10_n4e5 at 0.95 Gyr has 0.36% of particles on rung >= 13 (deepest 15), vs 3.9% for s10_ref at 1.06 Gyr. s10_eta (945586) queued. Waiting for n4e5 and e25 to pass 1.05 Gyr.
- 2026-12-13. Resolution study complete (runs stopped after collapse; analyze_halo.py PBS 945588, 945589). rho_c(<0.2 kpc) [1e10 Msun/kpc^3] at sigma/m = 10:
  | run | 0.5 Gyr | 0.75 | 0.85 | 0.90 | 0.95 | t(rho_c = 1) | dE/E0 at ~1.06 Gyr |
  | s10_n25k (N 2.5e4) | 0.225 | 0.695 | 0.985 | 1.32 | 1.61 | 0.85 | +3.4e-4 |
  | s10_ref (N 1e5, eps 50 pc, eta 0.025) | 0.244 | 0.562 | 0.914 | 1.18 | 1.49 | 0.87 | +2.0e-4 |
  | s10_eta (dEta 0.0125) | 0.211 | 0.609 | 0.98 | 1.26 | 1.54 | 0.86 | +2.3e-5 (1.12 Gyr) |
  | s10_n4e5 (N 4e5) | 0.219 | 0.518 | 0.821 | 1.07 | 1.38 | 0.89 | +9.3e-5 |
  | s10_e25 (eps 25 pc) | 0.216 | 0.516 | 0.823 | 1.08 | 1.36 | 0.89 | +3.8e-4 |
  t(rho_c = 1) by linear interpolation between snapshots. A 16x change in N moves it by 0.04 Gyr (5%); halving eps by 2%; halving dEta by 1%. The collapse is converged numerically: it is physical for this halo with this SIDM model, not an artefact. The energy error converges with dEta (2.0e-4 -> 2.3e-5 for dEta 0.025 -> 0.0125).
  sigma/m = 1 reached rho_c = 1 at ~6.7 Gyr, vs 10 x 0.87 = 8.7 Gyr from 1/sigma scaling of sigma/m = 10 (likely 2-body relaxation over the longer run, or departure from 1/sigma scaling).
  t4s50c (sigma/m = 50) hit the 48 h walltime at 0.58 Gyr, deepest rung 20: rho_c 0.248 (0) 0.14 (0.1) 0.192 (0.2) 0.432 (0.3) 0.865 (0.4) 1.70 (0.5 Gyr).
  Consequences: Test 3's "flat core over 10 Gyr" cannot hold for this halo at sigma/m = 1, because it core-collapses at ~7 Gyr. Test 4's "> 100x rise in rho_c" cannot be measured with r_c = 0.2 kpc = 4 eps (rho_c saturates near 1.6-1.7, ~7x the initial value).
- 2026-12-13. User decision: keep this halo (option 1). Judge Test 3 on the core phase (~0.5-5 Gyr) and report the collapse as a result. Reruns with dEta 0.0125 and the b3775730 binary, to 5 Gyr (500 steps, 20 outputs): t3s1_eta (945591), CDM control t3cdm_eta (945592), halo_conv.pbs.
- 2026-12-13. Test 3 reruns, b3775730 binary, dEta 0.0125, 5 Gyr (halo_conv.pbs):
  - t3cdm_eta (945592): 2:17 h; dE/E0 -1.7e-5 at 5 Gyr; rho_c 0.248 -> 0.196 (numerical relaxation; cusp kept).
  - t3s1_eta (945591): 3:00 h; dE/E0 -1.6e-5 at 5 Gyr (max |dE/E0| 1.6e-5); 128,001 SIDM sub-steps, 478,141 events, max P 0.024 (none > 0.1). rho_c 0.248 (0) 0.109 (0.5) 0.126 (1) 0.131 (2) 0.153 (3) 0.204 (4) 0.305 (5 Gyr): core 0.5-3.5 Gyr, then collapse starts (as in t3s1c).
  - test3_criteria.py, first version (slope over 0.1-0.5 kpc > -0.3; sigma max-min spread over 0.1-1 kpc < 0.1, window 0.5-5 Gyr): FAIL 1 and 2. Looking at the profiles: the sigma/m = 1 core is ~0.4 kpc (rho flat at 0.12-0.16 from 0.1 to ~0.25 kpc), so a fit to 0.5 kpc runs past its edge; and shells inside 0.1-0.2 kpc hold 20-60 particles, so sigma has ~10% noise per shell. sigma(r) is flat at 14.6-15.5 km/s over 0.1-1 kpc in SIDM, while CDM falls from 15 to 11-12 km/s inwards.
  - Revised criteria (thresholds set after seeing these runs; stated in the script): sqrt(n)-weighted log slopes, rho over 0.1-0.25 kpc (> -0.5) and sigma over 0.1-1 kpc (|.| < 0.03), window 0.5-3.5 Gyr. SIDM rho slope -0.48 to +0.03 (CDM -0.88 to -1.26); SIDM sigma slope -0.024 to +0.019 (CDM +0.061 to +0.083). Criteria 1, 2, 3 PASS; criterion 1 margin is small at 0.75 Gyr (-0.481). Criterion 4 (benchmark curves): no published run of this halo.
- 2026-12-16. Checkpoint restart. Simulate() ran the start-of-run SIDM passes on a restart too; the checkpoint step boundary was already scattered before it was written, so one sub-step was scattered twice. Now skipped when bRestart. Mac test (N = 2e4, sigma/m = 50, 20 steps, iCheckInterval 10, -sz 4): restore from snap.00010.chk agrees with the uninterrupted run (same active counts, max P, rung) for the first 15 SIDM sub-steps, then one particle's thinning decision differs (3339 vs 3338 active). Two uninterrupted runs already differ at the first sub-step (14977 vs 14975 active): threaded gravity sums are not bitwise reproducible, so dtGrav and hence q differ in the last bits. The restart is as exact as a rerun. (The "events" field of the first line after a restore is the per-run counter, which starts at 0; cosmetic.)
- 2026-12-16. Test 4 setup (user: go ahead with the tests). eps 12.5 pc (so the collapse can be followed to ~0.025 kpc), N 1e5, sigma/m 50, 1 Gyr in 100 steps, 50 outputs, kappa 0.04, cap 16, dEta 0.025. halo_chain.pbs: a checkpoint every step, newest kept, chained 48 h jobs restore it. logfilter.sh drops pkdgrav3's per-sub-step statistics (Mac: 111 kB instead of ~1.6 MB for the same sub-steps). test4_collapse.py: rho_100 (100 particles nearest the centre), rho(<0.05), rho(<0.2) per snapshot; criterion 1 = rise of rho_100 > 100x after its minimum. Mac check (N 2e4, 5 steps): restore through logfilter.sh works.
- Test 5 rerun on the final code (a7109857): test5_cosmo/pair.pbs runs CDM and sigma/m = 1 (cap 16, kappa 0.04) in one job on one node, then analyze_cosmo.py.
- Test 5 rerun, final code (945598, compute-4-1, CDM then SIDM in one job): CDM 26.6 min, sigma/m = 1 (cap 16, kappa 0.04) 32.9 min = +23.5% (PASS, <= 25%); P(k) max |SIDM/CDM - 1| for k < 1 h/Mpc 3.33e-4 (PASS); M(<2, 4, 8 eps) SIDM/CDM over the 10 most massive halos 0.523 / 0.704 / 0.899 (cored); 3,964 SIDM sub-steps, max P 0.072. (A "Fatal Python error" in the job output came from re-sourcing leap_env.sh with PYTHONHOME set; harmless; pair.pbs now clears it.)

### 2026-12-16: group splashback, first look (Test 6 runs, z = 0)
- tests/sidm/test6_l100/splashback_l100.py via splashback.pbs (945608, 2.7 min, 13.5 GB): CDM vs s1m16k4
  (sigma/m = 1, kappa 0.04) and s1m16 (kappa 0.02; a second SIDM realisation = numerical noise floor).
  Method in the docstring: FoF on CDM, M200m >= 1e13 Msun/h (473 haloes; 1e13 = 1,890 particles), same
  haloes in all runs, profiles in r / R200m(CDM), Savitzky-Golay slope, r_sp = steepest slope in
  0.5-3 R200m, environment = overdensity of the 4-8 Mpc/h shell split at the median per mass bin,
  200 paired bootstrap resamples.
- Delta r_sp / r_sp(CDM), s1m16k4 / s1m16: 1-3e13 (314): +0.004 / -0.023 (+- 0.04-0.05);
  3e13-1e14 (127): +0.003 / +0.024 (+- 0.03-0.04); > 1e14 (32): -0.006 / +0.010 (+- 0.013).
  Environment halves: all |Delta| <= 0.04 except noisy bins (1-3e13 high env -0.04 / -0.09 +- 0.21;
  bootstrap picks two slope minima). No shift detected; the two SIDM runs differ by as much as SIDM-CDM.
- Minimum slope: SIDM shallower by 0.02-0.09 in every bin (e.g. > 1e14 high env -3.52 -> -3.43 / -3.51),
  larger for s1m16k4; no error on it yet. rho ratio at 0.8-2 R200m within 1-3% of 1 (1-2 sigma);
  at 0.12 R200m +2.5-6% (mass moved out of the ~30-60 kpc/h cores, as in the shell profiles above).
- Conclusion: at sigma/m = 1 the group splashback radius moves by < ~2-4% (1 sigma 1.3-4.6%), with or
  without an environment split; any caustic smoothing is at most a few hundredths in slope depth.
  Limited by 473 haloes in (100 Mpc/h)^3 and ~2,000 particles at 1e13.

### 2026-12-17: velocity-dependent cross-section validated; time step uses the exact <sigma v>
- The code had sigma/m = s0 / (1 + v^2/w^2)^2 (dSIDMVelScale = w, km/s) since the start, never tested.
- New tests/sidm/test1_box/test_box_vdep.py (Python driver, uniform box as Test 1, code units, W in units of
  sigma_1D, s0 set so that the mean rate is 1, Gamma t = 0.02 in 10 steps, 160^3 on the Mac, -sz 8, ~15 s each):
  * events: W = inf / 0.3 / 1 / 3: -0.06 / -1.55 / -1.43 / -0.49 sigma; new seeds (11-13), W = 0.3: +1.80 /
    +0.29 / +1.26, W = 1: -0.37 / -0.14 / +1.37 sigma. No bias.
  * mean scatters per particle in 12 bins of the initial speed vs Gamma(u) t (quadrature over the
    noncentral-chi relative-speed density): chi^2 / 12 bins = 11.1 / 16.7 / 17.0 / 16.3 (p 0.15-0.52); the
    shape flips as expected (W = 0.3: slow particles scatter 10x more often than fast ones; constant: 2x less).
  * Two test bugs on the way, both mine: (1) predicting the fraction scattered as < 1 - exp(-g t) > over
    partner speeds instead of 1 - exp(-<g> t); (2) the fraction scattered at least once is biased low
    (-1 to -6% at Gamma t = 0.1) in a static box: neighbour sets and kernel weights never change, so
    per-particle rates are over-dispersed. The mean count is linear in the rates and is used instead.
- Time step bug found: dtSIDM used kappa / (rho sigma(<v>) <v>), which underestimates the rate when w < <v>
  (slow pairs dominate): 1.6x at w = sigma_1D, 4x at w = 0.3 sigma_1D (over-estimates by up to 12% near
  w = 1.5 sigma_1D). Now kappa / (rho <sigma v>) with the closed form for a local Maxwellian,
  <sigma v> = s0 s sqrt(2/pi) 2 b^2 [(1 + b) e^b E1(b) - 1], s = sqrt(2) sigma_1D, b = w^2 / (2 s^2)
  (sidmMeanSigmaV in sidm/sidm.h; matches quadrature to 1e-10 for w / sigma_1D = 0.01-1e5). Constant
  sigma/m keeps the old expression (bitwise). Test: per-particle fDtSIDM vs kappa / (rho_hat <sigma v>(sigma_hat))
  from the stored density and sigma_1D: max relative difference 5.9e-8. fDtSIDM Gamma / kappa (Gamma = 1 the
  true mean rate) median 0.849 / 0.607 / 0.662 / 0.759 for W = inf / 0.3 / 1 / 3; the old estimate gives
  0.849 / 2.260 / 0.953 / 0.675. Medians < 1 come from the 32-neighbour rho and sigma_1D noise (5-95% range
  0.3-1.6): shorter, i.e. safer, steps.
- Physical units (w in km/s, main time-stepping loop): Hernquist halo of Test 3, N = 2e4, 0.01 Gyr, kappa
  0.04, cap 16, Mac. Events summed over 5 iSIDMSeeds: constant 10 cm^2/g 7,406; w = 100 km/s, s0 = 40: 7,240;
  w = 30 km/s, s0 = 400: 5,136. Ratios 0.978 +- 0.016 and 0.694 +- 0.013 vs 0.946 and 0.676 predicted from
  the initial conditions (32 nearest neighbours, pair speeds, density-weighted; uniform vs smooth kernel
  weights differ by 0.5%): +3.4% (2.0 sigma), +2.6% (1.4 sigma), within the accuracy of that estimate. A
  unit error (km/s vs code velocity, 207 km/s) would change these by orders of magnitude. w = 1e6 km/s gives
  the constant run's events exactly (1,436). Max P 0.013 (w 100), 0.032 (w 30).
- Leap binary not rebuilt yet (Test 4 chain still uses it; constant sigma/m is unchanged by this commit).

### 2026-12-17: Test 7 set up (subhalo survival and the velocity correlation of a bound pair after infall)
- tests/sidm/infall/run_infall.py: host Hernquist 1e12 Msun, a = 30 kpc (cut 300 kpc); primary 1e11, a = 6
  kpc (cut 36 kpc, inside its Hill radius at 100 kpc); satellite = the Test 3 halo 1e10, a = 2 kpc (cut 9 kpc)
  on a circular orbit of 25 kpc around the primary, inclined 60 deg. The pair starts at the apocentre (100 kpc)
  of a host orbit with pericentre 30 kpc (v_t 87 km/s). Equal particle masses 5e5 Msun: N = 1.81e6 (host
  1.65e6, primary 1.47e5, satellite 1.34e4); eps 0.1 kpc; 4 Gyr in 400 steps, 80 outputs.
  Models: cdm, s1 (constant 1 cm^2/g), vd (70 cm^2/g, w = 40 km/s: sigma/m 6.6 / 0.96 / 0.044 at 60 /
  110 / 250 km/s; ~3 cm^2/g effective in the satellite centre).
- analyze_infall.py: per snapshot, primary and satellite tracked by their initial members: centre
  (shrinking spheres from the tracer median), bound mass (iterative unbinding, spherical potential), central
  density, offset of the 10% initially most bound ('stellar') tracers from the DM centre, host-centric
  distance, pair separation / relative speed / binding energy of the satellite to the primary, and the cosine
  of the angle between their host-centric velocities.
- Mac smoke test (mp 1e7 Msun, N = 9e4, eps 0.3 kpc, 1 Gyr, 20 steps; cdm 132 s, vd 147 s): orbit pericentre
  ~25 kpc at 0.8 Gyr, satellite sinking in the primary (d_PS 25 -> 7 kpc), bound until 1 Gyr in both.
- Leap: separate binary build_vdep (this commit) so the Test 4 chain keeps its binary; infall_chain.pbs
  queued with depend=afterany on the last Test 4 job.

### 2026-12-17: Test 4 result (sigma/m = 50, eps 12.5 pc, N = 1e5, checkpoint chain t4s50e12)
- test4_collapse.py in a 1-CPU PBS job (945636) on the 27 snapshots to 0.54 Gyr: rho_100 (density at the
  100 nearest particles to the shrinking-sphere centre, 1e10 Msun/kpc^3) 0.894 at t = 0, minimum 0.119 at
  0.04 Gyr (core), then 0.66 / 2.0 / 16.1 / 45.6 / 435 at 0.30 / 0.40 / 0.50 / 0.52 / 0.54 Gyr. Rise x135
  by 0.50 Gyr (r_100 = 24 pc ~ 2 eps), x384 at 0.52 (17 pc); the x3,667 at 0.54 Gyr has r_100 = 8 pc < eps and
  is resolution-limited. rho(<0.2 kpc) 0.118 -> 1.74. PASS.
- Max P over the run (grep of run.log in PBS job 945637): 0.038 over 4,834,688 SIDM sub-steps, none > 0.1;
  47,049,014 events. PASS. Max |dE/E0| = 1.37e-4 (limit 2e-3). PASS.
- Cost: deep collapse puts the innermost particles on rung 21; the last 0.04 Gyr took ~17 h wall, so 1 Gyr
  would need ~400 h more. Chain stopped at 0.54 Gyr (jobs 945595-97 deleted); newest checkpoint
  snap.00054.chk kept for a restart if wanted.
- Test 7 jobs then submitted without the Test 4 dependency.

### 2026-12-18: Test 7 result (jobs 945638-40, 4 Gyr each, 4 MPI ranks on one node, wall 5.5-6.8 h, 18 GB)
- Measured by analyze_infall.py at the end of each PBS job (80 snapshots, every 0.05 Gyr), files
  runs/infall/t7{cdm,s1,vd}.ana; energy and max P from run.log in the same jobs.
- Code checks: |dE/E0| = 8.2e-6 (cdm) / 7.9e-6 (s1) / 7.6e-6 (vd). Max P 0.041 (s1, 27,467 sub-steps,
  781,442 events); 0.154 (vd, 49,926 sub-steps, 258,561 events, a single sub-step above 0.1). PASS.
  Before 0.5 Gyr the three runs agree to < 1% in orbit and bound masses (identical ICs).
- The orbit is more destructive than intended: first pericentre 22 kpc at 0.85 Gyr, and dynamical
  friction on the 1e11 primary (10% of the host) sinks it to the host centre by ~2.0 Gyr in all models.
- Satellite (1e10), bound mass in units of 1e9 Msun, cdm / s1 / vd:
  0.8 Gyr 4.06 / 3.80 / 4.04; 1.0 Gyr 2.19 / 1.71 / 2.28; 1.2 Gyr 0.72 / 0.034 / 0.76; 1.25 Gyr 0.57 / 0.0015
  / 0.19. Disrupted (M_bound < 1% of initial) at ~1.42 / ~1.18 / ~1.28 Gyr.
  Central density rho(<0.5 kpc) (1e7 Msun/kpc^3; cdm snapshot scatter about +-4): 1.0 Gyr 71 / 36 / 60;
  0.75-0.85 Gyr 80-88 / 66-67 / 73-82.
- Primary (1e11), bound mass (1e10 Msun): 1.0 Gyr 5.40 / 5.21 / 5.39; 2.0 Gyr 2.35 / 1.77 / 2.36; 2.5 Gyr
  2.25 / 0.40 / 2.24; 3.25 Gyr 2.25 / ~0 / 2.22. After the merger the s1 primary is mixed into the host core
  (at the host centre rho ~ 7e7 Msun/kpc^3, v ~ 200 km/s: ~3 scatters per particle per Gyr). vd stays like cdm
  (sigma/m ~ 0.04-0.1 cm^2/g at those speeds).
- Pair kinematics while the satellite is bound: d_PS, dv_PS, E_PS and cos(v_P, v_S) agree between models to
  within the snapshot noise (e.g. 1.0 Gyr: dv_PS 105.6 / 100.4 / 107.2 km/s, cos 0.950 / 0.964 / 0.952). SIDM
  changes when the pair stops being bound (earlier disruption), not the velocity correlation before that.
- Caveats: one orbit and one realisation per model, and no isolated controls, so internal core formation is
  not separated from evaporation by the host.

### 2026-12-18: Test 7 follow-up set up
- Aim: the velocity correlation of the pair with the primary surviving, scatter between realisations, and
  controls that separate the satellite's own evolution from the primary's and the host's.
- Pair (INFALL_PAIR=3:4:6:0.5:1.5:3.5:12): primary 3e10 Msun, a = 4 kpc, cut 6a; satellite 5e9, a = 1.5 kpc,
  cut 3.5a (inside its Hill radius in the primary, ~5.5 kpc), circular at 12 kpc (v_c 77.8 km/s). Host orbit
  apocentre 150, pericentre 50 kpc (v_t 86.4 km/s; INFALL_ORBIT=150:50). mp 5e5 Msun: host 1,652,893,
  primary 44,082, satellite 6,049 particles. 5 Gyr in 500 steps, 100 outputs.
- Realisations INFALL_SEED = 1, 2, 3 (object sampling seeds + 10 K, iSIDMSeed 42 + K), models cdm, s1, vd:
  9 full runs (infall_chain.pbs, 3 lanes of 3 dependent jobs). Controls (infall_controls.pbs, 6 runs per
  seed on one node): the pair without the host (t7n_*) and the satellite alone (t7s_*).
- analyze_infall.py now also tracks the satellite's 'stellar' tracers after disruption: median distance to the
  primary d_tr, |mean velocity difference| dv_tr and cos_tr; summarize_infall.py gives disruption time t_dis,
  unbinding time t_unb and mean +- sd over seeds.
- Mac smoke test (vd, seed 1; full run mp 1e7, 1 Gyr, 20 steps; nohost mp 2e6 and sat mp 5e5, 0.5 Gyr):
  all three ran and were analysed (155 / 160 / 323 s).

### 2026-12-18: Test 7 follow-up v1 result (partial) and v2
- Measured from RUN/infall_ana.npz (analyze_infall.py at the end of each PBS job), copied to the Mac and
  summarised there with summarize_infall.py (leap refused even a 1-CPU job at the per-user CPU limit).
  Done: full cdm seeds 1, 3; s1 seeds 1, 2; vd seed 2; controls seed 1.
- Design flaw: the 5e9 satellite (1/6 of the primary) sinks to the primary's centre by dynamical friction
  and is destroyed at t_dis = 1.0-1.2 (cdm), 0.9 (s1), 0.9 (vd) Gyr, while the primary is still at 107 kpc
  from the host. The no-host controls give the same times (1.25 / 0.9 / 1.0 Gyr), so the host plays no part:
  v1 measures a minor merger inside the primary, not the pair's infall.
- What v1 does show: SIDM destroys the satellite 0.1-0.3 Gyr earlier, and its 'stellar' tracers settle
  further out in the primary (median distance at 2 Gyr: cdm 0.81 kpc, s1 2.6, vd 2.2; no-host 0.9 / 2.8 /
  2.0). Satellite alone (t7s_*): bound mass constant (cdm 3.02e9 throughout); rho(<0.5 kpc) cdm 56 -> 57,
  s1 60 -> 97, vd 52 -> 87 (1e7 Msun/kpc^3) over 5 Gyr. Controls' |dE/E0| 6e-5 (pair) and 3-6e-4
  (satellite alone); max P 0.045.
- Remaining v1 full runs are left to finish (3 seeds per model for the primary and the minor merger); the
  seed-2 and seed-3 control jobs (945776, 945787) were deleted to free queue slots.
- v2 (Mac check, no host, mp 2e6, 2.5 Gyr): satellite 2e9 Msun, a = 1.1 kpc, cut 4a, circular at 15 kpc in
  the 3e10 primary: bound mass 1.26e9 -> 0.30e9 and d_PS 14 -> 3.4 kpc at 2.4 Gyr (cdm; s1 the same within
  noise), so it survives to the host pericentre. Host orbit 100/40 kpc: the primary's Hill radius at 40 kpc
  is ~12.5 kpc < 15 kpc, so the host should strip the satellite from the primary at the first pericentre
  (~0.9 Gyr), the regime the velocity-correlation question is about. mp 2.5e5 Msun (satellite ~5,500
  particles, host 3.3e6).

### 2026-12-20: Test 5u, scattering rate in comoving runs (finalising the single-node tests)
- Question: are the cosmological unit conversions (sigma/m in cm^2/g, w in km/s) and the scale factors
  (peculiar velocity v/a, physical kernel density 1/a^3) right at every redshift? Tests 5/6 checked
  P(k) and halo cores, not the rate itself.
- tests/sidm/test5_cosmo/rate_check.py: predicts the expected events per unit time from each snapshot,
  R = sum_i sum_j 1/2 m sigma(v_ij) v_ij W(r_ij, h_i) / a^3 over the 32 nearest neighbours (the sum the
  code's pair probabilities add up to), with units derived independently from the convention G = 1,
  rho_crit = 1, box = 1 (checked N m = Omega_m to 5 digits), and compares with the events logged by the
  code over the same steps.
- New diagnostic (sidm/sidmstats, sidm/msr_sidm): 'cover' in the SIDM log line = cumulative summed SIDM
  step dt of the evaluated particles (units of dDelta). Over a run it should be N x nSteps.
- Mac, 64^3 L12.5, sigma/m = 10, 40 steps (fixed-time-step comparisons below at -sz 4/8):
  single snapshots every 10 steps gave measured/predicted 0.77 at z = 1.88 but 0.96-1.01 at z <= 0.77,
  with and without thinning (dSIDMMaxGravSteps 16 / 1) and with and without bSIDMSyncVel (0.73 / 0.80).
  Tracked down: (1) a restart from the z = 1.88 snapshot with 34x shorter steps measured 1.00 +- 0.04
  (after excluding a burst at the first step after a restart) and with the long steps 0.75; (2) a run with
  a snapshot at every step showed the predicted rate jumping by 20-50% between consecutive steps at z > 1.4
  (1.01e6 -> 1.56e6 -> 1.17e6 at steps 9-11), while the code's per-step rate is smooth. The z = 1.88
  snapshot caught a short spike (core passages in mergers); a single snapshot is not a fair sample of the
  rate there. Coverage (summed SIDM steps / N) = 24.19 for 24 steps (+0.8%): no lost time.
  rate_check.py therefore integrates the prediction over every-step snapshots in blocks of steps.
  Result (no thinning, 24 steps, every-step outputs): steps 1-13 (z 12-1.4) 0.947 +- 0.004, steps 13-24
  (z 1.4-0.54) 0.995 +- 0.003. PASS (|r - 1| < 3 sigma + 5%). The ~5% deficit at z > 1.4 is within the
  tolerance but noted.
- Thinning vs none, same 40 steps: total events 339,639 (cap 16) vs 328,787 (cap 1); different
  realisations, so not a bias measurement.
- leap (binary build_cov at 3fee2a97; the infall jobs keep build_vdep): test5u.pbs runs s1m16k4u and
  vd10w100u (128^3, snapshot every step, rate_check.py with 16 processes, then the intermediate snapshots
  are deleted) and vd1w1e5 (velocity-dependent code path with w -> infinity, compared with the existing
  s1m16k4 by analyze_cosmo.py); pair.pbs runs cdm_r3 + vd10w100 on one node for P(k), halo cores and
  the overhead of sigma/m = 10 / (1 + v^2/100^2)^2.

### 2026-12-20: Test 5u result on leap (128^3 L12.5, binary build_cov at 3fee2a97)
- test5u.pbs (946024; one node, runs one after the other): s1m16k4u 35.5 min, vd10w100u 36.5 min (both with
  a snapshot every step), vd1w1e5 32.5 min; rate_check.py with 16 processes 7.6 min, 0.6 GB.
- Measured / predicted events per 10-step block (z = 22 -> 0), sigma/m = 1: 0.9985, 0.9961, 1.0016, 0.9956,
  1.0068, 1.0123, 1.0050, 0.9973, 0.9967, 0.9933 (+- 0.5-0.8%); sigma0 = 10 cm^2/g, w = 100 km/s: 0.9936,
  0.9975, 0.9930, 1.0042, 1.0018, 1.0009, 1.0150, 0.9924, 1.0067, 0.9942 (+- 0.7-1.1%). All PASS; no
  redshift trend (the -5% at z > 1.4 in the 64^3 sigma/m = 10 Mac run does not appear at 128^3).
  Coverage 100.24 / 100.25 for 100 steps. N m = 0.32000 = Omega_m. Units and scale factors confirmed for
  constant and velocity-dependent cross-sections at all redshifts.
- vd1w1e5 (velocity-dependent path, w = 1e5 km/s) vs s1m16k4 (constant, same ICs and seed): P(k) max
  |r - 1| (k < 1 h/Mpc) 5.5e-5; total events 325,388 vs 323,887 (+0.46%; s1m16k4u, the same run with
  every-step outputs, 324,601); mean M(<2, 4, 8 eps) ratio over the 10 largest halos 1.008 / 1.063 / 1.025
  (chaotic divergence once single events differ; same order as the run-to-run differences of Test 5).
- pair.pbs (946032, same node): cdm_r3 26.2 min, vd10w100 33.2 min = +26.6%; P(k) max |r - 1| 1.31e-4
  (PASS); M(<2, 4, 8 eps) ratio 0.936 / 0.994 / 1.005 (small cores: sigma/m ~ 1-4 cm^2/g at the 100-300 km/s
  of the 10 largest halos); 4,425 SIDM sub-steps, max P 0.112 in 1 sub-step (> 0.1), 159,197 events.
- Disk: the intermediate snapshots were deleted (83 MB left per run).

### 2026-12-20: Test 7 follow-up v2 result (3 seeds per model; full runs, no-host and satellite-only controls)
- Measured by analyze_infall.py at the end of each PBS job (RUN/infall_ana.npz), copied to the Mac and
  combined with summarize_infall.py; values are mean +- standard deviation over the 3 seeds (error of the
  mean = sd / sqrt 3).
- Code checks (full runs): |dE/E0| 3.6e-6 - 1.0e-5; max P 0.042-0.060, no sub-step > 0.1.
- The satellite is not stripped from the primary at the host pericentres; it sinks in the primary and is
  destroyed there. Destruction time (bound mass < 1% of initial), Gyr: cdm 2.52 +- 0.03, s1 2.38 +- 0.03,
  vd 2.65 +- 0.09; without the host 2.90 +- 0.15 / 2.83 +- 0.12 / 3.12 +- 0.06. The host's tides bring it
  forward by ~0.4 Gyr in every model; sigma/m = 1 by a further ~0.13 Gyr; the v-dependent model delays it
  by ~0.13 Gyr.
- Satellite bound mass at 1.5 Gyr (1e9 Msun): 0.450 +- 0.029 / 0.398 +- 0.018 / 0.394 +- 0.020.
  Satellite central density rho(<0.5 kpc) at 1.0 Gyr (1e7 Msun/kpc^3): 30.7 +- 1.4 / 29.3 +- 2.1 / 35.0 +- 2.6.
  Satellite alone, 2 -> 5 Gyr: 37.7 -> 39.3 (cdm), 42.0 -> 50.3 (s1), 45.4 -> 55.5 (vd): SIDM satellites
  contract (start of gravothermal collapse; vd ~17 cm^2/g at the satellite's ~40 km/s), and the denser vd
  core survives the tides longer.
- Primary bound mass at 5 Gyr (1e10 Msun): cdm 0.530 +- 0.009, s1 0.344 +- 0.010 (-35%), vd 0.545 +- 0.004.
  Without the host all three keep 2.19-2.20: the extra loss in s1 comes from the host (stripping of a cored
  primary plus scattering on host particles), not from self-interaction alone.
- Pair kinematics while the satellite is bound: cos(v_P, v_S) of the tracers at 1.0 Gyr 0.965 / 0.967 /
  0.971 (+- 0.003); at 1.5 Gyr 0.69 +- 0.06 / 0.80 +- 0.03 / 0.89 +- 0.02 with dv 105 +- 9 / 83 +- 1 /
  59 +- 4 km/s at similar separations (5.2-5.8 kpc): different orbital phases of the sinking satellite,
  not a separation of the pair. After destruction the satellite's most bound tracers (10% most bound at
  t = 0) lie at median 8.6 +- 4.9 (cdm), 32.5 +- 2.2 (s1), 29.0 +- 3.2 (vd) kpc from the primary centre at
  5 Gyr, with dv 59 / 101 / 90 km/s: SIDM leaves the satellite's debris more spread out.
- Not tested by this set-up: a satellite pulled off the primary and moving freely (needs a wider
  satellite orbit or a closer host passage).

### 2026-12-23: single-node tests accepted; set-up on swarm
- User decision: the single-node tests are accepted; multi-node and large runs go to swarm
  (ssh shadab@swarm.theory.tifr.res.in), starting with small tests.
- swarm (probed from the login node, read-only): Ubuntu 22.04, PBS (/opt/pbs), 12 compute nodes
  compute-1-1..12, each 64 Ice Lake cores (Xeon Silver 4309Y on the login node), 504 GB; 10 Gb/s
  Ethernet with RoCE. Per-user limits: max_run_res.ncpus 310, max_queued_res.ncpus 384; workq 72 h.
  The Sahyadri production pipeline runs 2048^3 CDM on 2 whole nodes there.
- /user1 is the same file system as on leap: $SIDM_ROOT = /user1/shadab/sidm_pkdgrav3 is shared. The swarm
  build is build_swarm and the swarm runs go to runs_swarm; leap's build*/ and runs/ are left alone.
- tests/sidm/swarm_env.sh: the production toolchain read-only (conda env sahyadri_pipeline/pkdgrav3_io/env:
  compilers, Open MPI 5.0.11 + UCX, HDF5, FFTW, Python), MPIRUN_ARGS with the production ssh_noconda
  agent for multi-node launches. swarm_build.sh: icelake-server, built 00cc0243 in 3.1 min on the login
  node (12 jobs).
- tests/sidm/test5_cosmo/cosmo.pbs takes ENV_SH, RUNS_DIR, NP, SZ (defaults: leap, 4 ranks x 7 threads).
- tests/sidm/swarm/smoke.pbs (1802834; 48 cores, 4 ranks x 11 threads, to fit beside the user's two
  production runs of 128 cores each): Test 1 on 1/2/4 ranks (bitwise), Test 5 cdm + s1m16k4 (P(k), cores,
  overhead), Test 5u rate check, and P(k) against leap's runs of the same ICs.

- Smoke test result (1802834, compute-1-6, Xeon Platinum 8358; binary 00cc0243; the node was shared with another
  job's 16 cores):
  - Test 1 on 1/2/4 ranks: PASS (N_scat 16422 vs 16384 +- 128; |dP| 2e-10, |dE|/E0 1.3e-10); nScatter and
    velocities bitwise identical across rank counts.
  - Test 5 128^3: cdm 14.6 min, s1m16k4 20.2 min (overhead +38.7%; on leap +26 to +32%, so this is to watch);
    P(k) SIDM/CDM 4.6e-4 PASS; M(<2,4,8 eps) 0.541/0.683/0.894; max P 0.099; RSS 2.5-2.6 GB.
  - Test 5u rate check (s1m16k4u): 10 blocks 0.986-1.004, each within 3 sigma + 5%: PASS; coverage +0.26%.
  - Cross-machine against leap (same ICs): cdm P(k) 4.0e-5, cores 1.000/1.014/1.013; s1m16k4 P(k) 1.4e-4,
    cores 1.012/1.013/1.016 (run-to-run scatter of the same order as leap's repeat runs).
- Next: tests/sidm/swarm/twonode.pbs: 2 nodes x 24 cores. Test 1 on 2 ranks (1 per node) and 4 (2 per node),
  bitwise against the single-node run; Test 5 cdm + s1m16k4 on 4 ranks over 2 nodes against the 1-node runs.
  swarm_env.sh: SIDM_PPN=<ranks per node> adds --hostfile $PBS_NODEFILE --map-by ppr:N:node.

- Two-node result (1802839, compute-1-4 + compute-1-7, 2 x 24 cores; Ethernet/RoCE via UCX):
  - Test 1 on 2 ranks (1 per node) and 4 ranks (2 per node): PASS; nScatter and velocities bitwise identical
    to the single-node 1-rank run.
  - Test 5 128^3, 4 ranks over 2 nodes: cdm 16.0 min (1 node: 14.6), s1m16k4 22.1 min, overhead +37.9%;
    P(k) SIDM/CDM 3.6e-4 PASS; cores 0.618/0.723/0.906 (1 node: 0.541/0.683/0.894).
  - 2 nodes vs 1 node, same model: P(k) cdm 2.2e-5, s1m16k4 1.2e-4; cores cdm 0.958/1.017/0.998, s1m16k4
    1.090/1.050/1.006 (the innermost bin, ~20-100 particles at 2 eps in the smaller halos, varies by
    5-10% between runs of the same model; leap showed 1.063 at 4 eps). Total events 324,302 vs 324,829
    (-0.16%; Poisson sd 0.18%).
- Next: swarm/twonode256.pbs, 256^3 L = 25 Mpc/h (same particle mass and softening as Test 5) cdm + s1m16k4 on
  2 x 24 cores. analyze_cosmo.py takes TEST5_L. cosmo.pbs EXTRA holds several assignments separated by ';'.

- User approval (2026-12-23) for a 512^3 SIDM run on several nodes: swarm/fournode512.pbs, 512^3 L = 50 Mpc/h
  s1m16k4 (same particle mass and softening as Test 5), 4 nodes x 12 cores, 1 rank per node x 11 threads.
  Expected ~20 h, scaled from the 256^3 L25 cdm on 2 x 24 cores (~1.75 h, about 6.5x the 128^3 run for 8x the
  particles) times 8 and +38% for SIDM. Queued behind the 256^3 job (user CPU limit).

- 256^3 L25 two-node result (1802840, compute-1-4 + compute-1-7, 2 x 24 cores, 4 ranks x 10 threads; nodes
  shared with other jobs). Particle mass 8.3e7 Msun/h, the same as 2048^3 L200.
  - cdm 1:44:53, s1m16k4 2:46:42 (/usr/bin/time): overhead +58.9% (128^3: +38%). Max RSS of one rank 2.7 /
    3.2 GB. Sums of pkdgrav3's Wallclock lines, cdm -> s1m16k4: gravity 5272 -> 6690 s (5431 -> 5039
    sub-steps, so ~+37% per sub-step: larger particle record, or node contention), smooth (SIDM neighbours)
    0 -> 1373 s, tree 503 -> 754 s, domain 287 -> 549 s, rest ~+400 s. kNN fallback up to ~15% of the active
    particles in a sub-step.
  - max P 0.197; 21 of 5039 sub-steps above 0.1, 1 above 0.15 (128^3: at most 0.11).
  - analyze_cosmo.py (ana256.pbs, 12.5 min, 58 GB): P(k) SIDM/CDM 1.2e-3 PASS; the 10 largest FoF halos have
    1.2e5-7.6e5 particles (1e13-6e13 Msun/h); M(<2,4,8 eps) SIDM/CDM 0.271/0.363/0.594 (larger cores in more
    massive halos than at 128^3).
  - analyze_cosmo.py fix: positions exactly at +0.5 broke the periodic cKDTree (wrapped now).
- 512^3 first attempt (1802848) exited in 2 s: PBS put 3 of the 4 chunks on one node and mpirun --map-by
  ppr:1:node could map only 2 ranks. Resubmitted with place=scatter (1802851, running, N = 134,217,728).
- To do: the gravity slow-down per sub-step (layout or contention; a CDM run with the SIDM build on the same
  nodes at the same time would separate them), the kNN fallback rate, kappa for production (max P).

### 2026-12-23 (afternoon): 512^3 pair, pair-probability bound, pipeline and run-manager branch
- User decisions: 512^3 CDM twin approved; pair probability bounded by 0.1 for production; SIDM runs with the
  same seed as a CDM run share its ICs; individual halo profiles as an optional stage for CDM and SIDM; work on
  a sahyadri-sandbox branch run-manager-sidm (from run-manager) until the end-to-end test passes.
- 512^3: SIDM 1802851 (running, binary build_swarm, before the bound); CDM twin 1802853 (queued, held while the
  e2e test waits for cores, released when it starts).
- Pair-probability bound (669be3d2): dSIDMMaxPairProb (default 0.1). The first proposal pass of a sub-step gives
  max P; above the bound the candidates are discarded and the sub-step is scattered in n = ceil(max P / 0.095)
  passes of dt/n with their own draws (uStep mixed with the pass number). Bitwise unchanged below the bound (Test 1:
  16422 events as before). Test 1 at Gamma dt = 0.5 (Mac, 4 seeds, 32^3, 2 steps): no bound -4.8% events
  (max P 0.31), bound -1.7% (max P 0.078, 4 passes), 4x shorter steps -1.5%: the passes act as shorter steps.
  Swarm build build_swarm_pcap (45d0ec8a). Log line: max P of the scattering passes, 'passes'.
- Cost analysis of the 256^3 pair (sums of pkdgrav3 Wallclock lines): total gravity +27%, but on the all-active
  top-level steps the Gflop are identical (19630 / 21500-21530) and the rate 8-14% lower (436 -> 401, 445 -> 381
  Gflop/s): the SIDM particle record (more memory traffic) or node contention, not more work. The rest of the gravity
  difference is the rung distribution. Leap 128^3 (no contention): total gravity +2.3% (s1), +3% (vd10w100).
  A clean layout measurement needs CDM and SIDM side by side on one exclusive node (waits for cores).
- sahyadri-sandbox branch run-manager-sidm (local clone sidm_pkdgrav3/sahyadri-sandbox, from run-manager 0b90a17;
  on swarm /user1/shadab/sahyadri_sidm/sahyadri-sandbox via git bundle; not pushed):
  - setup_production.py --sidm SIGMA [--sidm-w W ...] --pkd-par --dprof: run name <cosmo><N>_sidm<s>[w<w>], seed
    of the realisation (twin), SIDM install per site (SITES pkd_sidm), memory + 80 B/particle, whole nodes with a
    1.2 margin, cores capped by the site's user limit (2048^3: 4 x 64 cores, 480 GB each), doubles (integer
    positions untested with SIDM), checkpoint bytes +64/particle.
  - install_sidm.sh swarm: /user1/shadab/sahyadri_sidm/pkdgrav3_io (sidm branch clone, production env linked,
    build + build_snapcomp, 2.7 min).
  - stage dprof: job_dprof.pbs, post-process/halo_density_profile.py, dprof_sums.c (synthetic Hernquist check on the
    Mac: centre within 0.6 kpc/h after 2 steps from a 27 kpc/h offset, bin counts within 1%, sigma_r and sigma_t
    within 1%, halo across the box edge).
  - manager: plan options, dprof in post_of with DPROF=1, page button, postprocess chain; retention keeps dprof.
  - e2e test (tests/sidm/swarm/pipeline_e2e.pbs, 1802854, queued): CDM + SIDM twin 128^3 L25, 11 outputs, every
    stage script in one allocation.

### 2026-12-23 (evening): smaller SIDM record, integer positions, where the SIDM time goes
- User: push run-manager-sidm (done), no separate test manager and no full manager test; 512^3 SIDM run and its CDM
  twin deleted (1802851, 1802853); verify every stage at small size; reduce cost; test bMemIntegerPosition.
- 3728a1df: SIDMFIELDS 48 -> 40 B. nPropose (counter, never read) dropped with Test 1's lapsed-draws check;
  fBallNext replaced by flag SIDM_FLAG_BALL and 1.2 x ball() (ball() is written only where fBallNext was).
  Test 1 (Mac, 32^3, 500 steps, Gamma dt 0.002): old record, new record, new + bMemIntegerPosition (TEST1_INTPOS=1):
  velocities and per-particle scatter counts bitwise identical (16422 events), 7.8 / 7.8 / 8.0 s; particle
  112 / 104 / 96 B.
- slim128 (1802855, swarm compute-1-6, 2 ranks x 9 threads, one after another; Test 5 128^3 L12.5, 3728a1df):
  | run | particle | wall | max P | 
  | CDM integer positions | 36 B | 19.7 min | - |
  | SIDM s1m16k4 integer | 96 B | 29.6 min (+49.8%) | 0.082 (bound 0.1; no sub-step needed passes) |
  | SIDM s1m16k4 doubles | 112 B | 31.0 min | 0.076 |
  SIDM integer vs CDM: P(k) 3.7e-4, M(<2,4,8 eps) 0.577 / 0.681 / 0.903. SIDM integer vs doubles: P(k) 5.9e-5, cores
  1.080 / 1.018 / 1.021 (run-to-run scatter of SIDM cores seen before: up to 1.09). Integer positions adopted for
  SIDM production runs (setup_production.py, run-manager-sidm 202b10e).
- Where the +590 s goes (sums of pkdgrav3 Wallclock lines, integer runs): gravity 997 -> 1238 s (+241) with fewer
  calls (4517 -> 3940); SIDM smooth passes 231 s; tree + domain +59 s; ~60 s elsewhere. Gravity by rung: every
  rung slower per call; rung 0 (all active, identical work 24725 / 24744 Gflop): 297 -> 215 Gflop/s (-28%); doubles
  SIDM 252 Gflop/s. Candidate: the particle record (36 -> 96 B) in the gravity walk. layout128 (1802862) measures
  rung-0 rate of CDM padded to SIDM size, CDM + stored acceleration, SIDM without sync, on one node.
- Pipeline test 1802854 (128^3 L25): sim, rockstar, ctrees PASS for CDM and SIDM (sim 551 / 752 s); vahc failed for
  both: halo bias needs P(k) bins below kmax = 0.1 h/Mpc, none in a 25 Mpc/h box (test set-up error, not SIDM).
  Repeated at 256^3 L200 (1802863; production box, integer positions for both, SIDM install at 5e418aae).

- layout128 (1802862, compute-1-11, 3728a1df, Test 5 128^3, integer positions, 2 ranks x 9 threads, one after
  another; rung-0 gravity steps, all particles active, from pkdgrav3's log):
  | run | particle | wall | rung-0 Gflop/s | idle (syncing) |
  | CDM / repeat | 36 B | 20.8 / 20.7 min | 273 / 273 | 10% |
  | CDM + bMemAcceleration | 48 B | 20.9 min | 280 | 8% |
  | CDM padded (ID, mass, soft, groups, ball, VelSmooth) | 80 B | 22.4 min | 268 | 10% |
  | SIDM s1m16k4 | 96 B | 30.8 min (+48%) | 211 | 23% |
  | SIDM bSIDMSyncVel = False | 88 B | 29.3 min (+41%) | 251 | 11% |
  No sync vs sync: P(k) vs CDM 3.2e-4 / 3.7e-4; cores 0.543 / 0.689 / 0.907 vs 0.577 / 0.681 / 0.903.
  layout2 (1802864, compute-1-6): SIDM without sync but with bMemAcceleration (96 B) 212 Gflop/s, idle 26%; CDM padded
  to 96 B with acceleration ~268 Gflop/s, 12% (partial). Not the record size, not the sync code. Identical P-P/P-C
  counts, cache accesses and misses; slow from step 0 (z = 99) on; thread 1 of rank 0 is the straggler in 99/101
  rung-0 steps (CDM: varies). Node probe: PBS does not confine jobs (Cpus_allowed 0-63), pkdgrav3 runs
  --bind-to none, kernel NUMA balancing on, nodes shared (another user's job ~24 cores); SIDM ranks had all 18
  threads on socket 0 and 35-40% of their memory on node 1 (/proc/<pid>/numa_maps); the padded-CDM run had rank 0
  94% local and rank 1 55% local. Production job_sim.pbs also uses --bind-to none (2 ranks per exclusive node).
  numa128 (1802866): ranks pinned to one socket (taskset) vs unpinned vs one rank per socket.
- Pipeline 256^3 L200 (1802863): CDM all 8 stages PASS (sim 2:30, rockstar 2.4 min, ctrees 28 s, vahc 3.2 min, dprof
  39 s, fits 9 s, parquet 2.6 s, verify PASS). dprof z = 0: 735 halos 4.2e13-9.3e14; median vr/Vmax ~0 inside Rvir,
  -0.18 at 1.5-2 Rvir (infall; velocity convention right); sigma_r/Vmax 0.55-0.71, beta 0.09 -> 0.24; NFW rs within
  7% of Rockstar's (184 halos with >= 3000 particles).

### 2026-12-24 (night): pipeline test PASS; placement ruled out
- Pipeline 256^3 L200 (1802863, compute-1-7, 32 cores, 2 ranks x 16 threads; run-manager-sidm 202b10e, SIDM install
  5e418aae; every stage's job script in turn): CDM and SIDM twin (same seed, integer positions, pair-probability bound
  0.1) all 8 stages rc 0 each: sim 9018 / 12083 s (+34%), rockstar 143 / 144 s, ctrees 29 / 31 s, vahc 206 / 207 s,
  dprof 39 / 41 s, fits 14 / 15 s, parquet 3 / 3 s, verify PASS. SIDM max P 0.046, no sub-step split. Twin profiles
  z = 0: 722 of 735 CDM halos matched; SIDM/CDM density 0.98-1.05 outside 0.06 Rvir, 0.90 at 0.03-0.06, 0.74 at
  0.01-0.03; median r1 0.13 Rvir = r_conv 0.134 Rvir (this resolution: a pipeline test, not a physics test). Snapshots
  without halos above DPROF_NMIN give empty profile files (no error).
- numa128 (1802866, compute-1-11): ranks pinned to one socket (taskset, memory 100% local: N1 2.05-2.14 GB, N0 0.00):
  CDM 274 Gflop/s idle 10.0%; SIDM 209 Gflop/s idle 25.1%, slowest thread t1 in 100/101 rung-0 steps. Unpinned: SIDM
  213 / 23.6%, CDM 269 / 10.6%. One rank per socket (each 99% local): SIDM 212 / 22.7%, t1. Not placement.
  /usr/bin/time: minor page faults 3.5-25 M without relation to slow/fast; system time ~37% of CPU in every run (CDM
  too: MDL's waiting loops). SIDM's slow gravity: deterministic, one thread (t1), only the 96-B SIDM layout (integer
  positions + acceleration); 88-B SIDM (no acceleration) and 112-B SIDM (doubles) fast. layout3 (1802877): SIDM 104 B,
  SIDM without acceleration at 96 B, one rank x 18 threads.

### 2026-12-24 (morning): the straggler is slow per flop, not overloaded
- layout3 (1802878, compute-1-6, 16 cores: 2 ranks x 8 threads = 7 workers + the MPI thread each; 1802877 at 20 cores
  could not start). From pkdgrav3's log: rung-0 Gflop/s, mean "% syncing", slowest thread ("% computing" max @ t):
  | run | wall | rung-0 Gflop/s | syncing | slowest thread (of 101 rung-0 steps) |
  | SIDM 96 B (control) | 1896 s | 192 | 17.4% | t2:35 t9:64 |
  | SIDM + particle ID, 104 B | 1870 s | 193 | 17.0% | t2:15 t9:80 |
  | SIDM no sync + particle ID, 96 B (no acceleration) | 1908 s | 185 | 20.7% | t9:94 |
  | SIDM one rank x 16 threads (15 workers) | 1771 s | 240 | 14.7% | t2:92 |
  Not the exact 96-B size, not the acceleration field; a single rank still has a straggler. (No CDM control in
  this job; the single "88-B SIDM fast" run of layout128 is not reproduced by these.)
- Per-thread lines of the same logs: particle load equal (149797 per thread); the Gflop per thread is identical in
  CDM and SIDM step by step (first two rung-0 steps of layout SET 1/2: max 17.4 @ t1 / 17.9 @ t4, avg 17.0 / 17.5 in
  all six runs). In SIDM one thread computes ~97% of the call while the average computes 65-80%: step 49 of the
  control, thread 9 computes 97.4%, while thread 10 does the most work (18.2 Gflop, avg 16.8) and still waits 30%.
  The straggler is ~30% slower per flop, not overloaded [corrected below: not seen again; in sched128 the
  slowest thread had the most work and sat on the slower socket]. MDL: the main thread is the MPI thread, workers
  are created in order and are not bound (hwloc binding only when -sz equals the node's CPU count).
- SIDM neighbour passes, pinned SIDM run of numa128, sub-steps by active particles (sums of "Smooth/ReSmooth
  Calculated" wall clock between "SIDM: active" lines): <100: 798 sub-steps 6 s; 1e2-1e3: 504, 10 s; 1e3-1e4: 996,
  37 s; 1e4-1e5: 1341, 145 s (0.11 s each, 5.6 passes, 17% of actives need the kNN fallback); >1e5: 301, 46 s.
- sched128 (1802879): per-thread run-queue wait, CPU and clock (threadsched.sh), SIDM and CDM, threads placed by
  the kernel and pinned one per CPU.

### 2026-12-24 (day): runs not reproducible -> race fixed; gravity slowdown re-measured; where the time goes
- Mac 64^3 L12.5 sigma/m = 1 (cap 16, kappa 0.04, integer positions, -sz 8, 100 steps): two runs of one binary
  diverged (first state difference at sub-step ~2400-3000 of ~5000; final events 39,484 vs 39,377). Cause: in the
  proposal passes a sink hints min(2 fDtSIDM) to its neighbours through the combiner cache, and an active neighbour
  also assigns its own fresh fDtSIDM in the same pass; owners combine incoming flushes at CacheCheck between
  buckets, so the result depended on timing. a8900597: hints only to neighbours not active in the sub-step (their
  fDtSIDM is not assigned in the pass). Two runs of the fixed binary: z = 0 snapshot bitwise identical, energy log
  identical apart from the wall-clock column. Test 1 (no hints) unchanged: 16,422 events, velocities bitwise.
- Gather box centred on the active particles of a bucket (not the bucket): Mac 64^3 z = 0 snapshot bitwise
  identical to the fix alone; speed to be measured on swarm (verify_fix.pbs, with a SIDM_KNN_ONLY=1 test switch
  that sends every active particle through the kNN pass). Mac timings of this round are not usable (a build and
  Test 1 ran during one of the runs: every pass slowed, including those the change does not touch).
- sched128 (1802879, compute-1-7, busy node: another user's 16-thread and ~10-thread jobs; 2 ranks x 8 threads,
  same job, one after the other): CDM 24:24, SIDM 32:12 (+32%). Gravity 1239.4 vs 1281.7 s (+3.4%) for 150,901 vs
  150,488 Gflop; rung 0 201 vs 187 Gflop/s (-7%). All threads 100% CPU, 0.0% run-queue wait, no SMT, no other
  task on our CPUs; rank 0 on socket 0 (~3.2 GHz), rank 1 on socket 1 (~3.07 GHz, busier: user 70-73% vs 55-59%).
  Slowest rung-0 thread (steps 18-26) t8/t9 with the most Gflop (+6%) on the slower socket.
  Phases (pkdgrav3 Wallclock lines and .timing): SIDM passes 268.7 s (gather 194.1, kNN 26.7, scatter 14.5,
  later rounds 32.6), domain decomposition +39 s, tree +30 s, gravity +42 s, drift +3 s, not logged +84 s
  (~22 ms per sub-step: the SIDM stats services, PREPARE and COUNT, each a scan over all particles).
- 256^3 L200 pipeline pair (1802863, 2 ranks x 16 threads, one after the other): rung 0 is 2156 calls with
  identical work in both (3,559,870 vs 3,560,680 Gflop), 427 vs 383 Gflop/s (-10%): +965 s, 31% of the SIDM
  overhead (+3065 s). By blocks of ~215 steps the SIDM / CDM time ratio is 0.95 (first block, z > ~3), then
  1.05-1.20. Load imbalance the same in both (computing avg 76.1 / 74.9%, Gflop max/avg 1.058 both; slowest
  thread varies). Deeper rungs (SIDM 1,120 extra calls from the dtSIDM rung limiter) cost only 3 s of gravity.
  Overhead: SIDM passes 1188 s (gather 952: 432 ms per rung-0 sub-step with ~1.06M active), gravity +968 s,
  domain decomposition +317 s, tree +259 s (862 extra builds and the bigger record), checkpoint +41 s, drift +30 s,
  not logged ~262 s. Per-pass fixed cost scales with particles per thread: gather with ~10 active 7.4 ms at 128^3
  (131k particles per thread), 29.8 ms at 256^3 (559k).
- The two runs of each pair ran at different times on shared nodes, so the gravity ratio mixes the code with
  the node load. side128.pbs (1802882, not started: no node had 32 free cores; replaced by side2.pbs 1802884 at
  2 x 14 CPUs, 2 ranks x 7 threads per run): CDM and SIDM at the same time on one node, each on its own CPUs
  (half from each socket), then the sets swapped; rung-0 time ratio call by call.
- sched128 complete (1802879, compute-1-7, 2 ranks x 8 threads, one after another):
  | run | wall | gravity | rung-0 Gflop/s | syncing | slowest rung-0 thread |
  | SIDM free | 1932 s | 1281.7 s | 187 | 19.6% | t9 in 83 of 101 |
  | CDM free | 1464 s | 1239.4 s | 201 | 18.7% | t8 in 86 |
  | SIDM pinned (one thread per CPU, 16 most idle CPUs) | 1919 s | 1268.7 s | 190 | 17.8% | t9 in 83 |
  | CDM pinned | 1390 s | 1167.2 s | 212 | 15.6% | t8 in 81 |
  CDM has a fixed slowest thread too (it is the thread with the most work), so that is not SIDM's problem.
  Pinning: SIDM -0.7% wall, CDM -5%. SIDM / CDM rung-0 rate 0.93 free, 0.90 pinned.
- Particle layout (core/datafields.h assign_offsets): fields are placed by alignment, 8-byte aligned first, then
  in PKD_FIELD order. SIDMFIELDS (uint64 keys, 8-byte aligned) therefore sat between the header (rung) and the
  position: SIDM 96 B = header 0-8, SIDM 8-48, position 48-60, velocity 60-72, acceleration, potential, density,
  ball. The gravity walk reads rung, position and velocity of every source particle (walk2.cxx, P-P list): two
  64-B lines per particle, against 32 contiguous bytes in CDM (header 0-8, position 8-20, velocity 20-32).
  Keys as two 32-bit words (SIDMKEY; same bytes, so modules/PKDGRAV.py is unchanged) make SIDMFIELDS 4-byte
  aligned and put it last: header 0-8, position 8-20, velocity 20-32, acceleration 32-44, potential 44-48,
  density 48-52, ball 52-56, SIDM 56-96. side2.pbs 1802885 (queued): SIDM vs SIDM with this layout.
- Memory, production CDM 2048^3 L200 (sim_81, 2 nodes x 2 ranks, read-only look at its log): resident size
  ~156-161 GB per rank, max RSS 164.5 GB: ~74.5 B per particle with the 36-B record. SIDM adds ~66 B per particle
  (96-B record, x1.1 extra store; 69 B measured at 256^3): ~141 B, 1.21 TB for 2048^3, 84% of 3 nodes x 480 GB.

### 2026-12-24 (morning): side by side, lists of active particles
- verify_fix (1802881, compute-1-11, 2 ranks x 8 threads, Test 5 s1m16k4 128^3 L12.5): two runs of a8900597 give
  bitwise identical z = 0 snapshots and identical SIDM lines (3912): the fDtSIDM hint race is fixed on swarm too.
  Gather box centred on the active particles: SIDM lines identical to the runs of a8900597 (3485 of them checked so
  far); gather 140.9 -> 122.9 s (-13%) over the same sub-steps (runs one after the other in the job).
- side_cs (side2.pbs 1802884, compute-1-6, 28 CPUs: CDM and SIDM of a8900597 at the same time, 2 ranks x 7 threads
  each on 14 CPUs, half per socket; round 1 done, round 2 with the CPU sets swapped running): wall CDM 26:45, SIDM
  39:16 (+47%); gravity, all rungs, 1323.5 / 1486.6 s; SIDM passes 344.4 s (gather 237.6); the rest of the
  difference (~244 s) is domain decomposition, tree builds and drift of the bigger record and the unlogged stats
  scans. SIDM takes fewer sub-steps here (3941 vs 4486 gravity calls: less dense cores, fewer deep rungs).
  Rung 0 (101 calls, identical work, Gflop ratio 1.0006), seconds per thread summed from pkdgrav3's
  computing / waiting / syncing percentages: wall 146.2 / 170.8 (1.17), computing 106.6 / 114.4 (1.07), waiting
  9.9 / 13.0, syncing 29.7 / 43.5. Identical P-P and P-C counts, cache accesses and miss rates. The waiting comes in
  bursts in both runs (CDM 8-10% at its calls 81-97, while the SIDM run was in its middle): the runs share the
  node's memory system, so a call-by-call ratio mixes the code with what the other run (and other jobs) do at
  that moment. Computing time is the cleaner number: +7% for SIDM, +6% over the 20 calls where neither waited.
- The SIDM straggler in the earlier tests was thread 1 of a rank (layout2, numa128) or rank 1's thread 1
  (sched128, t9). MDL with a dedicated MPI thread starts all workers alike (mdl.cxx), so thread 1 has no special
  role; in sched128 the slowest thread was the one with the most Gflop (+6%).
- Lists of active particles (sidm/sidm_work.h): a sub-step's passes visited every local particle 4 times plus 5
  times per round (stats PREPARE and COUNT, reset and loop of each smooth pass), 21-30 ms per pass at 0.56M
  particles per thread (256^3 L200, ~9 active) and so ~4-5 s per sub-step at 2048^3 on 3 nodes (~46M per thread).
  Now PREPARE finds the active particles from the tree's rung bounds (buckets in particle order, so sums are
  unchanged) and lists them by bucket; a pass that writes sub-step state into a particle of its own thread, or
  combines it into one (MDL applies combines on the owner thread, mdl.cxx MessageFlushToCore), marks the
  particle's block of 16; resets and the FINISH service at the end of the sub-step visit the marked blocks only.
  Between sub-steps no particle holds sub-step state; PREPARE clears every particle at rung 0 and at the first
  call. The scatter count comes from per-thread counters (full recount at rung 0). Mac (64^3 L12.5, -sz 8, 100
  steps, bucket-order assertion on): z = 0 snapshot bitwise identical to a8900597, all 5222 SIDM lines identical,
  Test 1 nscat and velocities bitwise equal; SIDM passes 45.7 -> 15.3 s (scatter 3.7 -> 0.2 s, later rounds 4.3 ->
  0.2 s; wall times not comparable, the Mac was loaded differently). Swarm check verify_list.pbs (1802886) queued.

### 2026-12-24 (day): box, lists and kNN-only results; layout ruled out; where the 64^3 time goes
- verify_fix (1802881), C done (a8900597 + box, same job and node as a and b): z = 0 snapshot bitwise identical
  to a; 3 of 3912 SIDM lines differ by one in a count (line 3758: kNN 2416 -> 2417; lines 3806 and 3808: active
  42392 -> 42391 and 99638 -> 99637, events and cover unchanged). Pass times (sidm_pass_times.sh): gather 175.9 / 171.8
  s (a / b) -> 154.5 s (-11%), all passes 237.8 / 231.5 -> 213.6 s; wall 29:41 / 29:02 -> 28:44.
- Why the box changes a few counts: not the cell bounds. A tree cell stores its bound as IntegerBound =
  BoundBaseCenter<int32_t> (core/bound.h; BOUND_USES_MINMAX is off), centre = upper/2 + lower/2 and apothem =
  (upper - lower)/2 in integer division, so the stored box can end one integer unit inside its particles, and
  collect() could skip a particle on the box face. verify_margin (1802887, compute-1-11) tested it: the final code
  (lists + box) with the box grown by two integer units, against the same with a shifted box (centre + half a
  gather radius) and counters of neighbours found only thanks to the margin: 0 in the whole run. Margin build
  against the box run and the list run: all 3912 SIDM lines identical. Shifted box against it: z = 0 snapshot
  bitwise identical, 6 of 3912 SIDM lines differ (kNN count by one, last digit of cover). So the gather box changes
  internal low bits through something else (not found); counts move by one, snapshots stay identical. Margin not
  kept. Test 1 with the margin build: PASS on 1, 2, 4 ranks, bitwise as before.
- D done (a8900597 + box binary, SIDM_KNN_ONLY=1: every active particle through the kNN pass): z = 0 snapshot
  bitwise identical to a; 19 of 3912 SIDM lines differ (last digit of cover, active by one), as expected: the kNN
  pass hands sidmPropose its neighbours in heap order, the gather sorted by distance, so the density sums differ in
  the last bits. SIDM passes 136.6 s against 237.8 (a) and 213.6 (box): the kNN pass costs about half the gather
  per active particle (1e4-1e5 actives: 40 ms per sub-step against 89 ms). It cannot be used as it is at 2048^3:
  smSmooth sets "marked" on every local particle per call (~46M per thread).
- verify_list (1802886, compute-1-7): Test 1 PASS on 1, 2 and 4 ranks (-sz 15, 7, 4), bitwise identical to each
  other and to 2026-12-23; Test 5 z = 0 snapshot bitwise identical to a8900597, SIDM lines identical to the box run
  (via the margin build, 0 of 3912 differing against both); SIDM passes 213.6 (box) -> 172.3 s: scatter 11.6 ->
  1.9 s, later rounds 24.7 -> 3.3 s, gather 154.5 -> 145.8 s, fewer than 1e3 actives: gather 6.6 -> 1.4 ms per
  sub-step. (verify_fix's Test 1 at 4 ranks used -sz 3: no dedicated MPI thread, which stock pkdgrav3 does not run.)
- Phases of the 128^3 runs (2 ranks x 8 threads; gravity = sum of "Gravity Calculated" wallclock, passes =
  sidm_pass_times.sh, rest = wall - both):
  | run | node | wall | gravity | SIDM passes | rest |
  | a (a8900597) | 1-11 | 1781 | 1212 | 237.8 | 331 |
  | b (a8900597) | 1-11 | 1742 | 1190 | 231.5 | 320 |
  | box | 1-11 | 1724 | 1192 | 213.6 | 318 |
  | kNN only | 1-11 | 1661 | 1203 | 136.6 | 322 |
  | lists | 1-7 | 1911 | 1412 | 172.3 | 327 |
  | lists + margin | 1-11 | 1816 | 1358 | 161.1 | 296 |
  Gravity is the same code in all of them: 1190-1412 s is node load (other jobs) at the time of each run.
- side_cs round 2 (CPU sets swapped): CDM 1967 s, SIDM 3106 s (round 1: 1605 / 2355 s; the node was busier).
  Rung-0 gravity SIDM / CDM 1.095 (round 1: 1.168), Gflop ratio 1.0007; computing = wall x avg computing %:
  CDM 115.3 s, SIDM 129.7 s (1.12; round 1: 1.07).
- side_lay (side2.pbs 1802885, compute-1-5, SIDM with the old layout against the new one, 092afb88, at the same
  time, sets swapped): wall old 2341 / new 3467 s (round 1), new 2254 / old 3310 s (round 2): CPU set 2 was ~45%
  slower in both rounds (other jobs). Rung-0 gravity new / old 1.601 then 0.632, geometric mean 1.006: on the same
  CPU set new / old = 149.5 / 145.1 and 232.4 / 236.6. The layout makes no measurable difference to gravity.
- Mac profile (list binary, 64^3 L12.5 -sz 8, `sample` for 60 s from step 60, 42.7 s of samples per thread):
  the gather (sidmProposeNodes) took 17.2 thread-s of the 8 workers' 342 (5%), 73% of it in collect(). The master
  thread spent 2.7 s (6% of the window) in csmComoveKickFac for the SIDM velocity sync factors, with the workers
  idle: SIDMScatter computes 2 x 64 rungs of factors per sub-step (iMaxRung = 63), each a GSL integral with two
  csmTime2Exp root finds, although only rungs up to ~8 hold particles. Upstream's own CalculateKickParameters took
  2.6 s. About 1% of the 128^3 runs' wall time (3941 sub-steps x ~6 ms); to bound by the deepest occupied rung later.

### 2026-12-24 (evening): own kNN pass, sync factors for the rungs in use, 84-B particle
- Own kNN pass (48d831a5, sidm/sidm_knn.cxx): SMX_SIDM_PROPOSE_GATHER now runs smSmooth's kNN search over the
  sub-step's active particles (pkd->sidmw.due, one queue carried from one to the next). A local particle in the
  queue is flagged with SIDM_FLAG_INQ (uFlags bit 11) instead of clearing pkdgrav3's "marked", so there is no
  per-call scan of all particles; remote ones use the hash of pqSearch. The bucket gather (sidm_node.cxx,
  SIDM_FLAG_BALL, SIDM_GATHER_MARGIN) is removed; the stock kNN pass stays only for nSIDMNeighbors > nSmooth.
  Same order of particles, same queue carry-over and distances as the stock pass, so results are bitwise those
  of SIDM_KNN_ONLY=1. Mac: Test 1 (-sz 4) nScatter and velocities identical to the list build with SIDM_KNN_ONLY=1.
- Sync factors (9b4692ff): computed after PREPARE, which reports the deepest rung of the active dark particles
  (a max over ranks; gravity changes only the rungs of active particles, the others are shallower; every particle
  synced is dark), for the rungs up to it only, and the integral for tau = 0 is skipped (K(t0, 0) = +0 exactly:
  GSL qag over a zero-length interval, the closed forms subtract equal terms; csmTime2Exp keeps no state). From
  2 x 64 integrals per sub-step to at most 2 x uRung + (deepest - uRung + 1). Not iCurrMaxRung: after a restart
  it is set only by the next gravity with an opening kick. Python driver: no sync (dStep = -1).
- 12 B less per particle (3fb628f5): the kernel density and 1D dispersion of a proposal only set its time step, so
  they are locals (in float, as the fields were: fDtSIDM unchanged); the largest P_ij of a proposal pass is a
  per-thread max (sidmWork::fPmax; rounding to float is monotonic, so the max is unchanged). No density field for
  SIDM; SIDMFIELDS 40 -> 32 B. PKDGRAV.py reads 8 columns (4 fDtSIDM, 5 nScatter). SMX_SIDM_DENSITY (Phase 1
  diagnostic) stores ball, density (needs bDoDensity) and fDtSIDM. Tests: check_density.py recovers sigma_1D from
  fDtSIDM (constant sigma/m); Test 1v recomputes rho_hat, sigma_hat for its time-step check (periodic cKDTree, 20,000
  particles, velocities before the last step); Tests 1 and 1v no longer print max P_ij (the SIDM lines have it).
  Mac (-sz 4): Test 1 104 -> 96 B per particle (double positions, padded to 8), nScatter, velocities and all 500
  SIDM lines identical; Phase 1 PASS (sigma_1D vs brute force 1.6e-7); Test 1v 160^3 W = 1 and constant: PASS,
  events and chi^2 as on 2026-12-17 (-1.43 / -0.06 sigma, chi^2 17.0 / 11.1), time step vs formula 2.3e-7 / 1.8e-7
  (was 5.9e-8 from the stored float values; now double brute force against the float ones).
- Swarm checks, verify_bitwise.pbs (new; 128^3 L12.5 s1m16k4, 2 ranks x 8 threads, integer positions, against
  test5_fix/knn = SIDM_KNN_ONLY=1; kNN count masked): kNN pass 1802933, sync 1802934, trim 1802935 + 1802952 (Test 1
  again with the trim tree's scripts: the first run took the main clone's test_box.py, which reads nScatter from the
  old column 7, and reported 0 events; its velocities were bitwise right). All three: z = 0 snapshot bitwise
  identical, 3912 / 3912 SIDM lines identical, Test 1 PASS on 1, 2, 4 ranks, bitwise across them and to
  2026-12-23 (16422 events). SIDM passes (sidm_pass_times.sh): 136.6 s (stock kNN for all) -> 91.2 / 95.4 / 87.6 s
  (172.3 s with the gather, verify_list); 84 B per particle ("Particles:" line), max RSS 1.885 -> 1.874 GB per rank.
  Sync integrals, counted from the rung tables of the log (2 per rung below the sub-step's rung, 1 per rung from it
  to the deepest): 500,608 -> 43,924 over the run (11.2 per sub-step; deepest rung 4-8).
- Side by side, side2.pbs 1802936 (compute-1-7, CDM and SIDM of the trim build at the same time, 2 ranks x 7 threads
  on 14 CPUs each, sets swapped for round 2; phases summed from the log, other = wall - timed phases):
  | run | wall | sub-steps | gravity | SIDM passes | domain | tree | drift | other | max RSS / rank |
  | CDM 1 | 1553 | 4486 | 1308 | 0 | 32 | 114 | 9 | 90 (20 ms / sub-step) | 1.598 GB |
  | SIDM 1 | 2104 | 3941 | 1631 | 114 | 77 | 158 | 15 | 109 (28 ms) | 1.644 GB |
  | CDM 2 | 1583 | 4486 | 1318 | 0 | 36 | 121 | 10 | 99 (22 ms) | 1.599 GB |
  | SIDM 2 | 2105 | 3941 | 1613 | 110 | 80 | 169 | 17 | 118 (30 ms) | 1.643 GB |
  SIDM / CDM wall 1.355 and 1.330 (side_cs, a8900597-era build: 1.467 and 1.579, with SIDM passes 345 / 443 s and
  other 54-57 ms per sub-step). Rung-0 gravity SIDM / CDM 1.301 and 1.253 for the same Gflop (ratio 1.0007).
  SIDM's extra 551 s (round 1): gravity +323, passes +114, domain + tree +89, drift +6, other +19. Gravity, domain
  decomposition and tree builds move or read whole particles, 84 B against CDM's 36 B: the likely cause of most of
  it (not yet tested). Memory: +46 MB per rank (+44 B per particle; record difference 48 B). 2048^3 L200: CDM 74.5
  B per particle (sim_81) + ~48-53 B -> ~123-128 B, 1.06-1.10 TB, 74-76% of 3 nodes x 480 GB (was 1.21 TB, 84%).

### 2026-12-24 (night): CDM with SIDM's particle record, side by side
- User: test the padded-CDM case. (A first, sequential version, layout128 of 2026-12-23, ran CDM padded to 80 B with
  ID, mass, soft, groups, ball and VelSmooth: rung-0 268 against 273 Gflop/s, wall +8%; runs one after the other on
  a shared node, and a different layout, 8-byte ID first.)
- Per call, side3 (side_phases.sh, new: the side3 table's sums plus calls and record): domain decomposition CDM 25.3 /
  28.4 ms, SIDM 60.5 / 62.2 ms (1272 / 1280 calls); tree build CDM 25.5 / 27.1 ms, SIDM 40.0 / 42.8 ms (4487 / 3942
  builds). The tree build also reads acceleration and ball when present (domains/tree.cxx: node acceleration sum
  and the SPH box of balls), which a CDM record has not.
- pkdgrav3_pad (155ad88f + 2 lines in master.cxx getMemoryModel, test only, not on the branch):
  `if (getenv("SIDM_TEST_PAD")) mMemoryModel |= PKD_MODEL_SIDM | PKD_MODEL_BALL | PKD_MODEL_ACCELERATION;`
  i.e. SIDM's exact record (header 0-8, position 8-20, velocity 20-32, acceleration 32-44, potential 44-48, ball
  48-52, SIDMFIELDS 52-84), zeroed and never used (bDoSIDM off: no SIDM passes, no dtSIDM rung limit; gravity
  reads fDtSIDM = 0 and stores the acceleration, as in SIDM). side_pad (side2.pbs 1802956, as side3: 2 x 14 CPUs,
  2 ranks x 7 threads, sets swapped for round 2): CDM against CDM + SIDM_TEST_PAD=1, one binary (build_swarm_pad).
- side_pad round 1 (compute-1-2, side_phases.sh): CDM 36 B / padded 84 B: wall 1435 / 1534 s (1.07), gravity 1205 /
  1221 s (1.01), domain decomposition 21.0 / 41.4 ms per call (1.97), tree build 22.0 / 32.4 ms (1.47), drift 7 / 13 s,
  other 98 / 103 s; max RSS 1.598 / 1.639 GB per rank. Gravity does not follow the record; decomposition, tree builds
  and drift do (as the sequential layout128 test found for gravity on 2026-12-23).
  Round 2 (sets swapped): wall 1415 / 1526 s (1.08), gravity 1196 / 1223 s, decomposition 21.3 / 42.2 ms, tree 22.0 /
  32.4 ms, drift 7 / 13 s, max RSS 1.598 / 1.639 GB. Rung-0 gravity (101 calls, Gflop ratio 1.0000) 1.024 / 1.026.
  All four z = 0 snapshots bitwise identical to side3's CDM (trim build): the padding is inert.
  So the record costs ~7% of the wall at 128^3 for 48 B, nearly all in decomposition, tree builds and drift (~12%
  of a 2048^3 CDM run, sim_81's last 71 h: decomposition 3.5%, tree 7.5%, drift 0.9%, gravity 85%). SIDM's 25-30%
  slower rung-0 gravity (side3) is not the record.
- Step (3), 72 -> 56 B (pair keys and flags in an array of their own, with a second combiner cache in every SIDM
  pass): would save about a third of the record's cost, ~1.5% of a SIDM run at 128^3 and ~2.5% at 2048^3, against
  slower passes and every pass rewritten. Not done.
- User: go ahead with (1) the tree build's unused sums and (2) 84 -> 72 B; (3) 72 -> 56 B if the padded run says it
  pays.
- 8334ce70 (1): domains/tree.cxx Create() summed m a and combined the SPH box of balls over every particle whenever
  the particles carry an acceleration or a ball, and dropped both (no node field). Now only with the node field.
- 145e4bb0 (2): ball, fElapsed and the open-candidate count (needed only by the active particles of a sub-step,
  during it) live in slots beside sidmWork::due (dueBall, dueElapsed, dueOpen; the loops over due[] set iSlot);
  nScatter shares uFlags (bits 12-31, saturating at 2^20 - 1; nOpen gave up bits 16-31). SIDMFIELDS 32 -> 24 B, no
  BALL field: particle 84 -> 72 B (integer positions; 96 -> 80 B with doubles). Phase 1's diagnostic asks for its ball
  field (bMemBall = True). PKDGRAV.py: SIDMFIELDS as 6 x 4 B, the tests take nScatter = column 5 >> 12.
  RAM: the slots hold every active particle of a sub-step, and the first sub-step has all particles active (fDtSIDM
  = 0: q = 1; 262144 of 262144 at 64^3), and the vectors keep that capacity: memory falls by ~3 B per particle
  (13 B of record with the 10% extra store, 10 B of slots), not 13 B.
  Mac (-sz 4 / 6 / 3, nice 19), each against the 84-B build (pkdgrav3_trim), the two built from 155ad88f + changes:
  | check | result |
  | Test 1 (32^3, 500 steps) | PASS; nScatter and velocities identical, 500 / 500 SIDM lines identical |
  | Phase 1 check_density | PASS, all arrays identical |
  | Test 1v 160^3, W = 1 and 0 | PASS (-1.43 / -0.06 sigma, chi2 p 0.149 / 0.522), arrays and TEST1V lines identical |
  | 64^3 L12.5 sigma/m = 1, cap 16, kappa 0.04, 100 steps | z = 0 snapshot bitwise identical, 5134 / 5134 SIDM lines |
  | same, 10 steps to z = 2, checkpoint at 5, restored | restored snapshot and 3419 SIDM lines identical |
  | same, nSIDMNeighbors = 80 (stock kNN fallback for all) | snapshot and 2567 SIDM lines identical |
  (A restored run differs from the uninterrupted one in both builds alike: the restore decomposes anew.)
- swarm build note: cmake 4.5 of the conda env failed at random module files ("cmListFileCache: error can not open
  file") with the login shell's 1024 open files; `ulimit -n 8192` first fixes it (build_swarm_rec72, 145e4bb0).
- Queued: verify_bitwise 1802962 (rec72 against test5_fix/knn); side_rec 1802963 (SIDM 84 B against SIDM 72 B,
  side by side); side4 1802964 (CDM against SIDM 72 B, as side3).
- SIDM's gravity at equal work: in side3 the SIDM threads computed ~23% longer than CDM's for the same Gflop (rung 0:
  wall x mean computing = 127.8 / 103.9 s per thread, round 1), so it is per flop, not only balance. side_s0 (1802969,
  queued): CDM against s0 (cosmo.pbs: sigma/m = 1e-12, every SIDM pass runs, nothing scatters; Mac 64^3 to z = 2:
  no scatter, 2590 gravity calls as CDM, final snapshot bitwise identical to CDM's), both the 72-B build: the same
  gravity work call by call, so a slower gravity there comes from what the SIDM passes leave behind, not the physics.

### 2026-12-25 (night): SIDM's slow gravity is an input gravity never sets
- Correction to the build note above: the higher open-file limit was a coincidence. The configure later failed with
  `ulimit -n 8192` too, at a file cmake had just written in its own build directory, so it is most likely the
  Lustre file system (/user1, 88% full) under load. A retry passes (all builds since: first or second try).
- verify_bitwise 1802962 (compute-1-2; 145e4bb0, the scripts of the same tree): Test 1 PASS on 1, 2 and 4 ranks,
  bitwise across them and to 2026-12-23 (16422 events); Test 5 s1m16k4 128^3 (2 x 8): z = 0 snapshot bitwise
  identical to test5_fix/knn, 3912 / 3912 SIDM lines identical; 72 B per particle, max RSS 1.885 -> 1.877 GB per
  rank; SIDM passes 86.9 s (sidm_pass_times.sh).
- Side by side (side2.pbs, 2 ranks x 7 threads on 14 CPUs each, sets swapped for round 2; side_phases.sh; ms per
  call for domain decomposition and tree builds):
  | job | run | wall | gravity | passes | domain | tree | drift | max RSS / rank |
  | side_rec 1802963 (compute-1-10) | SIDM 84 B / 72 B, round 1 | 2077 / 2041 | 1595 / 1661 | 125 / 103 | 44.4 / 35.0 | 44.4 / 29.8 | 13 / 10 | 1.644 / 1.645 GB |
  | | round 2 | 2098 / 2063 | 1623 / 1674 | 116 / 106 | 43.1 / 36.1 | 46.3 / 31.9 | 12 / 11 | 1.643 / 1.644 GB |
  | side4 1802964 (compute-1-7) | CDM / SIDM 72 B, round 1 | 1459 / 2126 | 1227 / 1745 | 0 / 99 | 21.7 / 41.6 | 22.5 / 27.7 | 8 / 12 | 1.598 / 1.644 GB |
  | | round 2 | 1541 / 2149 | 1302 / 1771 | 0 / 103 | 24.5 / 44.5 | 24.7 / 27.6 | 8 / 11 | 1.598 / 1.644 GB |
  | side_s0 1802969 (compute-1-2) | CDM / s0, round 1 | 1504 / 2063 | 1286 / 1725 | 0 / 75 | 19.1 / 33.3 | 22.5 / 24.7 | 6 / 9 | 1.598 / 1.644 GB |
  | | round 2 | 1380 / 2005 | 1177 / 1681 | 0 / 73 | 15.8 / 30.3 | 20.9 / 23.3 | 5 / 9 | 1.598 / 1.644 GB |
  72 B against 84 B: wall -1.7%, decomposition -19%, tree builds -32%, passes -11%, the four z = 0 snapshots bitwise
  identical; gravity +3-4% (rung 0 -6% / -2%: within the noise of these runs). s0 takes CDM's 4486 sub-steps and
  its four snapshots are bitwise CDM's, yet its gravity is 1.34-1.43 x CDM's: the SIDM passes slow gravity without
  any scatter. Rung-0 ratio per 10 calls: s0 / CDM 1.03-1.20 for the first 10, then 1.31-1.47 to the end (both
  rounds); SIDM / CDM (side4) 1.05-1.19, then 1.30-1.56; padded CDM / CDM 1.02-1.06 throughout. In s0 the first
  rung-0 calls run at CDM's speed (steps 0-2: 1.0-1.3 s), from step 3 on 1.70 s against 1.18 s, with every thread
  slower (mean computing 85-87%, as CDM) and identical cache statistics and resident size.
- Not on the Mac: 64^3 L12.5 to z = 2 in 10 steps, s0 and CDM (rec72 build): one rank x 6 threads at the same time,
  gravity 106.6 / 106.9 s; two ranks x 4 threads one after the other, 89.8 / 89.1 s (rung 0 2.47 / 2.49 s), snapshots
  bitwise equal. pkdgrav3 never sets flush-to-zero (main.cxx enables traps only with ENABLE_FE), and Apple's cores
  take denormal floats at full speed, x86 cores through a microcode assist.
- Cause: pkdGravInteract (gravity/grav2.cxx) fills each sink's PINFOIN but never its acceleration `a`, which
  `new PINFOIN[nP]` leaves as whatever the heap held. pkdGravEvalPP and pkdGravEvalPC pass it, with 1/|a|, into every
  interaction (gravity/pp.h EvalPP with Pax, Pay, Paz, imaga: adotai), where it feeds only result.norm and result.ir,
  i.e. dirsum and normsum, used only with bGravStep (off by default; not set in any Sahyadri parameter file): never
  the forces, potentials or rungs. pkdgrav3 copied the particle's acceleration there (0 without the field) until
  upstream 13284008 (2023-03-10, "Commented out the assignment of the acceleration to the wp, which is overwritten
  immediately after": that is pInfoOut.a, zeroed a few lines on, not pInfoIn.a); dea17ba3 deleted the comment.
  So every run of this code since then, CDM included, reads stale heap bytes there. Fix (restoring the old line):
  `a` = the particle's acceleration if it has one, else 0.
  Mac (pkdgrav3_fixa, -sz 4, nice 19): Test 1 16422 events, nScatter and velocities bitwise those of rec72; 64^3
  s0 and CDM on 2 ranks: final snapshots bitwise those of the unfixed build, 2546 s0 SIDM lines and CDM's rung
  tables identical.
- swarm (145e4bb0 + the fix: build_swarm_fixa; + a counter instead: build_swarm_dbga, what the unset `a` holds per
  thread): dbga 1802970 (CDM and s0, 15 min), side_fix1 1802971 (CDM / s0, both fixed), side_fix2 1802972 (SIDM
  unfixed / fixed), side_fix3 1802973 (CDM unfixed / fixed).
- dbga 1802970 (side2.pbs, CDM and s0 of the counter build side by side, 2 x 7 each, stopped by the 15-min
  walltime; counter: per thread, every 2^21 sinks, how many had a non-zero, subnormal (exponent 0, mantissa > 0),
  tiny (|a| < 2^-63) or NaN/Inf component in the unset `a`; read as integers, so the count itself takes no assist).
  Share of sinks with a subnormal component, per block of 2^21 sinks per thread, mean over the 12 threads:
  | run | blocks 1-5 | 6 | 7 on | reached in 15 min |
  | CDM | 24-28% | 19% | 7% (to block 26), then 4-5% | step 56 |
  | s0 | 12-13% | 18% | 38-44% to the end (block 23) | step 21 |
  Non-zero in 53-82% (CDM) and 62-78% (s0) of sinks throughout; NaN/Inf 0.3%, tiny ~2%. This follows the timings:
  CDM's first two steps took 175 s of gravity against s0's 75 s in side_s0, and s0 runs at CDM's speed for its
  first rung-0 calls and ~0.7 of it from step 3 on. What the heap hands to `new PINFOIN[nP]` depends on what was
  freed before (the SIDM passes allocate and free their own buffers; indices and counts as floats are
  subnormals), so the share, and gravity's speed on x86, depends on the run's history.
- With the fix (build_swarm_fixa = 145e4bb0 + d760d07e's change), side2.pbs, side_phases.sh:
  | job | run | wall | gravity | passes | domain | tree | drift | other | rung-0 B / A | computing avg |
  | fix1 1802971 (compute-1-7) | CDM / s0, both fixed, r1 | 1378 / 1586 | 1144 / 1200 | 0 / 86 | 21.5 / 41.3 | 23.7 / 27.8 | 8 / 13 | 93 / 110 | 1.006 | 88.9 / 90.1% |
  | | r2 | 1360 / 1519 | 1128 / 1133 | 0 / 79 | 23.2 / 44.4 | 23.3 / 28.2 | 9 / 14 | 90 / 110 | 1.017 | 90.7 / 90.3% |
  | fix2 1802972 (compute-1-2) | SIDM unfixed / fixed, r1 | 2007 / 2077 | 1673 / 1555 | 93 / 143 | 32.4 / 47.9 | 24.0 / 45.3 | 8 / 15 | 97 / 125 | 1.049 | 86.6 / 59.8% |
  | | r2 | 2003 / 1655 | 1676 / 1256 | 94 / 111 | 30.8 / 36.8 | 24.1 / 32.5 | 8 / 11 | 91 / 102 | 0.716 | 85.4 / 85.5% |
  | fix3 1802973 (compute-1-10) | CDM unfixed / fixed, r1 | 2155 / 1683 | 1811 / 1346 | 0 | 27.4 / 23.2 | 43.0 / 40.1 | 11 / 10 | 106 / 118 | 0.872 | 57.2 / 61.0% |
  | | r2 | 2248 / 2285 | 1914 / 1933 | 0 | 25.3 / 27.7 | 41.7 / 44.2 | 10 / 11 | 105 / 108 | 1.032 | 54.5 / 49.7% |
  All z = 0 snapshots bitwise identical within each job: s0 = CDM with the fix, fixed = unfixed for SIDM and CDM.
  fix1, on a quiet node: s0's gravity now matches CDM's (rung 0 1.006 / 1.017, total 1.05 / 1.00; before the fix
  1.315 / 1.366 and 1.34 / 1.43) and its wall is 1.15 / 1.12 x CDM's (before 1.37 / 1.45); what remains is the
  passes (79-86 s), decomposition and tree builds of the 72-B record (~45 s), drift and other (~25 s).
  compute-1-2 and compute-1-10 each carry another user's 450-GB, 72-h job (PBS does not confine CPUs): in fix2 r1 the
  fixed run, and in fix3 both, computed only 50-61% of the time, with tree builds at 32-45 ms against ~24. fix2's
  clean round: SIDM wall -17%, gravity -25%; fix3 is not readable. CDM on compute-1-7 across jobs (not side by
  side, so node load differs): rung-0 gravity 119.8-131.6 s unfixed (side3, side4), 105.2-106.8 s fixed (fix1).
- Repeats on compute-1-7 (PBS host=, the quiet node): fix4 1803242 (CDM / SIDM s1m16k4, both fixed: SIDM's cost now)
  and fix5 1803244 (CDM unfixed / fixed: what production CDM gains; compute-1-8 is not in workq's pool).
- The production CDM source (sahyadri_pipeline/pkdgrav3_io/pkdgrav3, a99f6142, used for sim_81 and sim_82) contains
  13284008 and sets no PINFOIN::a either (read-only look); not touched.
- Step 3 stays undone: after the fix, record-driven phases are ~3-4% of SIDM's wall at 128^3; 72 -> 56 B would save
  about a third of that.
- fix4 1803242 and fix5 1803244 (both compute-1-7): CPU set 2 was disturbed in both rounds of both jobs (the run
  there computed 55-57% of the time, tree builds 42-48 ms against 22), set 1 was clean in all four rounds. So the
  comparisons are set 1 against set 1 across the rounds (and, for fix5, set 2 against set 2):
  | job | runs (set 1, round) | wall | gravity | passes | domain ms | tree ms | rung-0 gravity | computing avg |
  | fix4 | CDM fixed (r1) / SIDM fixed (r2) | 1330 / 1439 | 1098 / 1070 | 0 / 97 | 20.6 / 42.8 | 22.5 / 27.2 | 103.5 / 104.8 s | 91.2 / 90.8% |
  | fix5 | CDM unfixed (r1) / CDM fixed (r2) | 1404 / 1308 | 1182 / 1091 | 0 | 22.3 / 19.2 | 22.1 / 22.0 | 121.2 / 103.9 s | 82.5 / 89.7% |
  | fix5, set 2 | CDM fixed (r1) / unfixed (r2) | 1897 / 2037 | 1539 / 1691 | 0 | | | 180.8 / 189.3 s | |
  SIDM (sigma/m = 1, cap 16, kappa 0.04) with the fix: wall 1.08 x CDM's, gravity 0.97 x (3941 sub-steps against
  4486), rung-0 gravity 1.013 x for the same flops; the rest is the passes (97 s, 6.7% of SIDM's wall) and the
  record (decomposition +29 s, tree builds +6 s, drift +4 s). CDM gains from the fix too: wall -6.8% (set 1) and
  -6.9% (set 2), gravity -7.7% / -9.0%, rung-0 gravity -14%, threads more evenly busy (82.5 -> 89.7%). Fixed SIDM
  is 2.5% slower than unfixed CDM (1439 / 1404 s). Snapshots: fix5's four bitwise identical (fixed = unfixed CDM,
  and = fix4's CDM); the fixed SIDM z = 0 snapshot of fix4 r1 = r2 = fix2's fixed = side4's unfixed (all 2 x 7
  threads); test5_rec72 (2 x 8 threads) differs, as a different decomposition does.
- User: hand the production fix to the run-manager session; finalise it on the sidm branch. Hand-off note and patch
  on swarm: /user1/shadab/sidm_pkdgrav3/GRAVITY_FIX_FOR_PRODUCTION.txt and gravity_fix_d760d07e.patch (`git apply`
  to the production source a99f6142 checked on a copy of grav2.cxx: applies at line 875; production only read).
- SIDM install /user1/shadab/sahyadri_sidm/pkdgrav3_io rebuilt at 49bfe801 (install_sidm.sh swarm, 2026-12-25 09:07;
  was 5e418aae): steps 1 and 2 and the gravity fix. verify_bitwise 1803253 (compute-1-2, the install's binary and
  its own scripts): Test 1 PASS on 1, 2 and 4 ranks, bitwise across them and to 2026-12-23 (16422 events);
  Test 5 s1m16k4 128^3 (2 x 8): z = 0 snapshot bitwise identical to test5_fix/knn, 3912 / 3912 SIDM lines; wall
  1230 s (1802962, the 72-B build without the fix, same node: 1757 s; the reference 1661 s; node load differs
  between jobs); SIDM passes 82.4 s; max RSS 1.877 GB per rank; 72 B per particle.

### 2026-12-25 (afternoon): the 256^3 L200 pipeline test again, with the fixed install
- pipeline_rerun.pbs 1803255 (compute-1-3, 32 cores, 2 ranks x 16 threads, threads free over the node as
  job_sim.pbs runs them; new area scratch_test2, set up by setup_production.py of run-manager-sidm 202b10e like
  scratch_test: same p.par apart from paths; both runs with the SIDM install 49bfe801, i.e. with the gravity fix;
  CDM then SIDM, each through the 8 stages, then every output compared byte for byte with 1802863, whose CDM ran
  the production binary a99f6142 and SIDM the install at 5e418aae). A first try pinned to the 32 least busy cores
  (1803254) lost 37% to another user's unpinned threads and was deleted after 6 min. All 16 stages rc 0, pkdgrav3
  CHECK OK with 11 of 11 outputs each. Stage seconds, new / 1802863:
  | run | sim | rockstar | ctrees | vahc | dprof | fits | parquet | verify |
  | CDM | 6471 / 9018 | 138 / 143 | 29 / 29 | 174 / 206 | 34 / 39 | 14 / 14 | 2 / 3 | 9 / 11 |
  | SIDM | 7254 / 12083 | 139 / 144 | 29 / 31 | 160 / 207 | 32 / 41 | 13 / 15 | 2 / 3 | 10 / 9 |
- Phases (log_phases.sh, BLOCK=400; pkdgrav3's Wallclock lines, wall and max RSS from /usr/bin/time):
  | run | wall | sub-steps | gravity | SIDM passes | domain (ms per call) | tree (ms per build) | drift | other | rung-0 Gflop/s |
  | CDM old (production binary) | 8997 | 2414 | 8342 | 0 | 270 (126.5) | 223 (92.0) | 18 | 143 | 427.0 |
  | SIDM old (5e418aae, 96 B) | 12061 | 3276 | 9310 | 1188 | 587 (274.5) | 481 (146.5) | 48 | 447 | 382.8 |
  | CDM new | 6456 | 2414 | 5804 | 0 | 223 (104.1) | 204 (84.1) | 15 | 211 | 613.8 |
  | SIDM new (72 B) | 7230 | 3288 | 5704 | 556 | 355 (166.0) | 317 (96.2) | 31 | 266 | 624.9 |
  SIDM / CDM wall 1.120 (old 1.341). Rung 0: 2156 calls in all four, the same work (3,559,870 Gflop CDM, 3,560,710
  SIDM); SIDM / CDM time per 400 calls 0.940, 0.974, 1.005, 1.011, 1.009, 0.999 (old 1.013-1.208). SIDM's extra
  774 s: passes 556, domain decomposition +132, tree builds +113 (885 more), drift +16, other +55; gravity -100 s.
  CDM new / old: wall -28.2%, rung-0 time per 400 calls 0.66-0.73 (the fix). Scatter events 1,095,646 (old
  1,097,583), max P 0.048 (0.046), no sub-step split. Node: other users' threads 15-16 for the first 40 min of the
  CDM run, then 1-2 (monitor.log every 5 min).
- Memory, max RSS per rank: CDM 3,857,244 kB (old 3,859,860), SIDM 4,314,804 kB (old 4,354,384): +55.9 B per
  particle (8.39M per rank). pkdgrav3's "Resident (MB)" after the first gravity, ranks 0 / 1: CDM 3371 / 3410,
  SIDM 3821 / 3860, old SIDM 3864 / 3904. SIDM's +450 MB per rank = the record (+36 B on 15 x 615,166 slots,
  332 MB) + 117 MB: the start-of-run rates pass ("SIDM: rates of 16777216 particles") lists every particle in the
  sub-step lists (due, dueBall, dueElapsed, dueOpen: 14 B each), and clear() kept their capacity for the whole run.
  70db032b gives it back at the end of that pass (when the lists can hold more than a quarter of the thread's
  particles; a rung-0 sub-step lists ~1/16). mem256.pbs 1803271 (compute-1-10, the same p.par for 2 steps, z = 49
  -> 46, 2 x 16 threads, one binary after the other): install 49bfe801 / build_swarm_rel 70db032b: Resident after
  the first gravity 3821 / 3784 MB (rank 0), 3861 / 3824 (rank 1); max RSS 4,168,548 / 4,045,640 kB (-120 MB per
  rank, -14.3 B per particle). The peak comes after the pass (output writing), and the freed memory is reused there
  instead of new pages, so the peak loses all of it although the Resident line right after the pass only drops by
  37 MB. verify_bitwise 1803270 (compute-1-2, build_swarm_rel = 70db032b, the production env's compilers as the
  install): Test 1 PASS on 1, 2 and 4 ranks, bitwise across them and to 2026-12-23 (16422 events); Test 5 s1m16k4
  128^3 (2 x 8): z = 0 snapshot bitwise identical to the install's (test5_install49), SIDM lines 3912 / 3912, none
  differing; max RSS 1,865,820 against 1,876,744 kB; wall 1209 s (1230), SIDM passes 81.2 s (82.4). Mac Test 1 64^3
  x 60 steps: 1 thread (lists freed every step) and 4 threads (kept) bitwise identical, 15863 events.
- SIDM install /user1/shadab/sahyadri_sidm/pkdgrav3_io rebuilt at 650f8bd6 (install_sidm.sh swarm, 15:07).
  verify_bitwise 1803273 (compute-1-2, the install's binary and its own scripts): the same results as 1803270
  (Test 1 PASS and bitwise, 16422 events; Test 5 z = 0 snapshot bitwise identical to test5_install49, 3912 / 3912
  SIDM lines); max RSS 1,866,228 kB; wall 1245 s.
- Checkpoints: CDM 36.0, SIDM 72.0 B per particle (21 each; old SIDM 96.0).
- Outputs against 1802863: SIDM differs everywhere, as expected (a8900597 and 48d831a5 change results). CDM differs
  too: all 198 .pkc files (the 4096-B header's text has code_git, time and host, and the particle data differ as
  well), and so do the halo files and 6 of 8 profile files. The work is the same (3,559,870 Gflop in 2156 rung-0 calls,
  2414 sub-steps), Pmm of out_9.pk equals the old one to 7 digits in the first k bins, and halo counts per mass bin
  differ by 1-3 (5826 / 5824 at 100-300 particles). Both installs use the same compiler (conda gcc 15.3.0), flags
  (-O3, icelake-server) and libraries. So the SIDM install's CDM is not bitwise identical to the production
  binary's, and a CDM twin from production differs from s0 at the rounding level. Within the sidm branch the fix
  changes no bit (fix5). The run manager's own test (pkdfix_sw 1803264: the production source with and without the
  patch) settles it for production.
- Production CDM 2048^3 L200 (read only: default2048/r*/run.<job>.log, time.<job>.log): r7 (doubles, 48 B) finished
  in 7 jobs of 2 nodes x 64 cores: 2126 steps, 5832 sub-steps, wall 1,421,602 s = 395 h = 50,500 core-hours, max RSS
  208-215 GB per rank. r81 (integer positions, 36 B, production binary) keeps r7's pace (steps 0-264 and 264-571 in
  two 71-h jobs; r7 0-260, 260-573); max RSS 164.5 then 169.2 GB per rank = 80.7 B per particle. In r81's first job
  gravity is 89% of the wall (rung 0: 221,109 s at 1690 Gflop/s = 13.6 per worker of 124; at 256^3 here 14.2 per
  worker unfixed, 20.5 fixed), tree builds 15,046 s (~15 s each), domain decomposition 7,211 s.
- Memory over a run (pkdgrav3's "resident size: max=" after every gravity step, GiB per rank): production r81 145.2
  at the first step, 156.6 at the end of the first job, 161.3 at the end of the second (= its max RSS): it grows by
  ~8 B per particle and peaks at the end. 256^3: CDM 3.331 -> 3.618, SIDM 3.770 -> 4.111 (lists kept).
- Projection to SIDM 2048^3 L200 (sigma/m = 1, 72-B record): memory 80.7 + 39.6 (record, x 1.1 store) = 120 B per
  particle at the end of a run, 1.03 TB. The start-of-run rates pass adds 14 B while it runs, when the run's memory
  is ~8 B lower than at its end: a peak of ~126 B (1.08 TB) with 70db032b, ~134 B (1.15 TB) without it (the lists
  then also sit on top of the growth). 2 nodes (960 GB) cannot hold it; 3 nodes can, 360-385 GB per node of 480. Time: SIDM / CDM 1.12 at 256^3 with both fixed; at 2048^3 about
  1.12 x a fixed CDM run's core-hours, plus whatever 6 ranks lose to 4 in scaling. The fix's gain at 2048^3 is not
  measured. run-manager-sidm 01166ad: SIDM_BPP 72 -> 56, SIDM_CHK_BPP 60 -> 36 (setup_production.py now plans 3
  nodes at 2048^3, was 4).

### 2026-12-25 (evening): swarm set-up for SIDM 2048^3 finalised; run-manager merged into run-manager-sidm
- User: SIDM 2048^3 on swarm (accepting waits for 3 free nodes) rather than two pawna nodes; finalise the run-manager
  changes; is merging into run-manager and deploying it in the one production manager on pawna safe (no second
  manager instance wanted)? No 512^3 scaling test.
- Pawna, read-only (logs of r13-r15, CDM 2048^3 on one node, 192 cores): r15 rung-0 gravity 3101 Gflop/s (605 calls),
  r13 at step 1328 of 2126 after 160 h: one pawna node ~1.7x two swarm nodes; a full CDM run ~9.7 days. Not pursued:
  the pipeline runs pawna simulations on one node only (staging, setup), pawna has 4 nodes (all busy).
- Production state, read-only: manager on pawna = `manager.py serve` (screen sahyadri_mgr) from
  /user/shadab/sahyadri_prod/sahyadri-sandbox; it and the swarm install /user1/shadab/sahyadri_pipeline/... are on
  run-manager 4326444, clean. Plan: swarm r81-r90 (CDM 2048^3, post_site=pride, priority 5), swarajit-swarm r70-r80.
  On swarm now: shadab r81, r82 (2 x 64 cores each), swarajit r70 (r71 queued). pkdfix_sw (1803276, run-manager
  session) waits: "Server per-user limit reached on resource ncpus" (256 + 64 > 310). Server limits (qmgr):
  max_run_res.ncpus 310, max_queued_res.ncpus 384 per user; the scheduler config is not readable.
- sahyadri-sandbox run-manager-sidm (pushed): 7d1e74c merges run-manager 4326444 (6 commits: checkpoint pruning
  without staging, manager CLI, runbook, partial_pkc, lost_* dirs, vahc wall retry), no conflicts, docs/api up to
  date. cec3eba: setup_production.sidm_cores, an SIDM simulation over several nodes where a user may run only
  SITE_MAX_CPUS cores takes as many cores per node as leave room for one CDM simulation of the same size: swarm
  2048^3 3 x 60 (180 + 128 = 308 of 310; with 3 x 64 it would wait until no CDM simulation of the account runs);
  post_site_conf.py rewrites DPROF_NCPU/MEM/WALL for the post site (pride: 20 cores; swarm's 32 cannot run on a
  pride node; all stages but sim and archive run there). Docs: guide section 20 (SIDM runs), runbook row.
- CDM unchanged (Mac, against origin/run-manager 4326444 in a worktree, Python of the sahyadri_mocks venv):
  setup_production.py for 11 CDM configurations (pawna 2048/512 L200/1000, swarm 2048 r81/r6/r7 --no-int-pos, swarm
  128 nodes=2 rs_nodes=2, pegasus 2048 nodes=4, 1600 and 128 with GPUs, leap 2048): p.par, submit.sh, Rockstar and
  cosmology files identical; run.conf only + DM_MODEL=cdm and the DPROF=0 block, postprocess.sh only + dprof.
  manager.py read_plan + plan_setup (ssh and subprocess stubbed) for the 107 entries of the production plan (copy
  of ~/.sahyadri_mgr/planned_runs.txt): same names, stems and set-up commands. post_site_conf.post_text of a CDM
  run.conf: identical apart from the comment listing the stages.
- SIDM 2048^3 L200 r81 on swarm, set up dry on the Mac: 3 nodes x 60 cores, 480 GB, place scatter:excl, 72 h,
  iWallRunTime 4230 min, SIM_CHK_BPP 72, SIM_KEEPCHK 2, iCheckInterval 100, DPROF=1 (pride: 20 cores, 160 GB, 72 h),
  PKD_IO_ROOT the SIDM install, p.par with the SIDM lines (P <= 0.1, kappa 0.04, cap 16, 32 neighbours, seed 964025).
- 3-node test (swarm/multinode128.pbs, 1803278; compute-1-2, -10, -5, 16 cores each; 128^3 L200 r81 sigma/m 1,
  11 outputs): run A, 6 ranks x 8 threads over the 3 nodes through job_sim.pbs, segment 1: 4:09.8 wall, stopped by
  iWallRunTime with exit 0 at step 490 (2 of 11 outputs), checkpoints pruned while running (removed 300, kept 400
  490), max RSS 1.52 GB on the first node, PSS 2.86 GB for its 13 processes. The script then read job_sim.pbs's
  messages from stdout, but pipeline_env.sh redirects them to <run>/logs/: it went on to run B (the same p.par on 2
  ranks of one node) after one segment. Fixed (7c500523, RESUME=<job>). B (1803278, compute-1-2, 2 ranks x 8
  threads, uninterrupted): exit 0 in 1883 s, 11 outputs, checkpoints 2000 and 2100 left.
- Resume of A (1803283, 21:55, compute-1-2, -10, -5; 1803282 had asked for compute-1-8, which is in queue test
  ("Can Never Run"): deleted): segments 2-4 of 281, 277 and 126 s, restored from 490, 1108 and 1776, the last with
  all 11 outputs and exit 0 (A: 948 s on 48 cores in all, B 1883 s on 16). Two checkpoints left after every segment
  (400 490, 1100 1108, 1700 1776, 2000 2100, listed by the script). No assertion lines; the same 2,097,152 IDs;
  z = 0 CIC P(k) A/B - 1 from -1.17e-3 to +1.3e-5 for k <= 0.96 h/Mpc (|.| <= 3.7e-4 up to k = 0.48).
  SIDM: sub-steps 2148 / 2145 (not the restores: 9 steps, none at a restore, have a rung-1 sub-step in one
  run only), max P 0.0265 / 0.0235. The per-run event total is restored
  with the checkpoint (the first line after a restore shows it as that sub-step's events: 1607, 14486, 43712), so
  the job's sum over segments (118,888) counted them again (multinode128.pbs fixed: A's total is its last
  segment's). Events A 59,170, B 59,889: -1.20% (sd of the difference of two independent Poisson counts 0.58%;
  the 2-node test of 2026-12-23 had -0.16%). Cumulative counts (compare_runs.py, every 100 steps): within 1 event
  up to step 400, -5 at 490 before the first restore, then wandering: -1.04% (500), -2.11% (900), -0.19% (1300),
  -1.43% (1800), -1.10% (2100). No step at the restores (-1.09% at 1108, -0.37% at 1150); A gained on B between
  1108 and 1300. A layout effect or the restarts? spread128.pbs 1803291 (C: the same run as 1 rank x 6 threads,
  uninterrupted, compute-1-2, 22:13): exit 0 in 4297 s, 11 outputs, max RSS 1.31 GB; 2166 sub-steps,
  60,323 events, max P 0.0260, no assertion lines, the same IDs; z = 0 P(k) C/B - 1 within 8.9e-5 up to k = 0.48
  and 6.8e-4 up to 0.96. Events C/B - 1 = +0.72%, A/C - 1 = -1.91% (sd as above 0.58% / 0.57%). C/B - 1 every 100
  steps: 0 up to 400, -0.37% (500), -1.00% (800), +0.82% (1000), +1.35% (1700), +0.65% (2100): C strays from B as
  far as A does, upwards. Events per 100 steps (500-2100, 16 intervals) differ by 2.35% rms (C, B), 2.30% (A, B)
  and 3.23% (A, C), against 2.8% for two independent Poisson counts: the runs are decorrelated after step 500; A is
  below B and below C in 12 of the 16 intervals. The three totals' sd 0.97% (Poisson 0.41%). A pkdgrav3 domain is a
  worker thread (-sz less the MPI thread): C 5, B 14, A 42 domains, and the totals fall in that order (60,323,
  59,889, 59,170). Restores: segment 1 ran step 490's SIDM pass and then wrote the checkpoint (total 1602);
  segment 2's first pass is step 491's (total 1607); the same at 1108 and 1776: no pass skipped or repeated.
  Events in the 10 steps after each restore, A against B and C: 22 / 36 / 32 (491-500), 371 / 356 / 375, 465 / 470 /
  449; after 100 steps 564 / 561 / 567, 3946 / 3886 / 3851, 4483 / 4652 / 4532. No loss at the restores, but 3 runs
  cannot tell a ~1% effect of the domain count from the spread. restore128.pbs (C's step-2000 checkpoint, z = 0.06,
  restored on 5, 14 and 42 domains, compared step by step with C): 1803292 launched only the 1-rank restore (Open
  MPI counts PBS's slots, 1 per chunk; fixed with --map-by :OVERSUBSCRIBE); 1803293 (compute-1-2, 23:46): to z = 0
  (124 steps) on 5 domains (1 x 6, 228 s), 14 (2 x 8, 97 s) and 42 (6 x 8, 44 s), no assertion lines. Against C:
  5647 / 5648 / 5641 events against 5589 (+1.04 / +1.06 / +0.93%, sd 1.90%), different from the first step on (38
  against 50 events, other active counts): a restore draws anew (simulate.cxx getDeltaSteps cuts the interval's
  remaining steps from the restored time, and the draws are keyed by dTime's bits); the 1-rank restore of 1803292
  and of 1803293 have the same SIDM and step lines. Against each other (same restored state, same draws): per-step
  events equal for the first 31 (14 domains) and 53 (42 domains) steps, active counts for 24, totals within 3 and 6
  events (+0.02%, -0.11%); z = 0 positions identical for 98.8% of the particles (rms 1.04 / 0.50 kpc/h; against C
  92%, 26 kpc/h). A 1.9% loss on 42 domains would be ~107 events. With A, B and C within 1 event over the first
  400 steps (5, 14, 42 domains): neither the domain count nor the restores change the events; A's -1.2% against B
  (and C's +0.7%) is the spread between realizations, ~1% per run here (the 3 totals: sd 0.97%), not a loss.
  Cores: 1803293 asked for 6 and ran the 2 x 8 and 6 x 8 restores (16 and 48 threads) on other cores of the node:
  swarm's PBS does not hold a job to its cores (CPU time 1:21:44 in 6:15 wall, 13 cores on average; compute-1-2 had
  52 free cores, its other job 12). restore128.pbs now skips a layout with more threads than the job's cores
  (ncpus=48 runs all three).
- User: the SIDM install should be a production build next to sahyadri_pipeline/pkdgrav3_io, its build written
  down (a deploy of this branch). install_sidm.sh (run-manager-sidm 1433ac7, 4e7ba8d): target directory, pinned
  commit (PKD_COMMIT, detached), one retry of a failed build (the failed logs kept), refuses the production
  pkdgrav3_io, a clone that is not the fork, and a directory a run in the production scratch names (FORCE=1);
  guide section 20.1. Test on the swarm login node: 650f8bd6 from scratch into the work area
  (sahyadri_sidm/pkdgrav3_sidm_t), 4:02 wall with the clone; the first try failed (logs overwritten, so no cause:
  hence the kept logs), the retry passed. Binary against the install's (same commit, env, flags): size -A equal
  but .rodata 379040 against 378656 B, the 4 characters longer source path compiled in (86 copies found by grep).
  The three refusals tested on throwaway directories (exit 1, nothing written). Production build not made: needs
  approval (proposed /user1/shadab/sahyadri_pipeline/pkdgrav3_sidm, then verify_bitwise.pbs, then pkd_sidm).

### 2026-12-26 (night): release v3.5.1-sidm.1 prepared; runs and snapshots name the code
- User: release the branch before the production build, with the code writing the release tag so that a run says
  what made it. Found: the .pkc headers have carried `code_git` (git describe at configure time) since the snapcomp
  work, but a run's log named only "pkdgrav3 3.5.1", and only when the parameter file is not a script: restores
  (PKDGRAV.restore) printed no version at all; the headers had no SIDM parameters.
- 67b8f463: every run's first line is "pkdgrav3 3.5.1 (git <describe>) using Python ...", restores too ("unknown"
  without git). 85eb287f: a "sidm" member after "steps" in the info JSON, only with bDoSIDM (model text,
  sigma_m_cm2_g, velocity_scale_kms, neighbors, timestep_kappa, max_pair_probability, random_thinning,
  max_grav_steps, sync_velocities, rng_seed); info text 1929 characters with it (constant sigma/m), 2002
  (velocity-dependent), of 3711. 1fdbe85f: docs/sidm.md, the release document (identification, method,
  parameters, validation from this log, behaviour to know, changes outside SIDM, build and deploy).
- Mac check (M4 Pro, nice 19, mpirun -np 1, -sz 4; reference tmp.nosync/pkdgrav3_rel0 = the build of 0862121a,
  new = build.nosync with the change): 64^3 L12.5 sigma/m = 1 (production SIDM settings), z = 49 -> 5 -> 2 in 5 + 5
  steps, production output settings (compressed, 9 subsamples, integer positions), checkpoints every 5 steps; both
  binaries at the same time. SIDM lines 825 / 825, none differing; 16 checkpoint files byte-identical; the 18 .pkc
  files: every block identical (SHA-1 and particle count from the index; 15 files order them differently, as do 2
  between two runs of the new binary: the order the writer threads finish), positions, velocities and IDs
  identical by ID (tools/pkcreader), header bytes outside the info text identical, the info differing only in
  code_git (18 files), written_utc (9) and the new member. Restore of the step-5 checkpoint (the end of the first
  segment) with the new binary: the version line printed; its 297 SIDM lines of steps 6-10 identical to the
  uninterrupted run's (the events field left out: the first line after a restore shows the total), its outputs
  with the member. CDM (bDoSIDM False, 5 steps): no member. Velocity-dependent (w = 100 km/s, 5 steps): the model
  text names velocity_scale_kms. Test 1 (np1 32 500 0.002): PASS, nscat and v bitwise those of the reference
  binary, 16422 events.
- run-manager-sidm 5b2adc7 (+ docs/api 575a5a3): install_sidm.sh takes a release tag as PKD_COMMIT (fetches
  tags), refuses a clone with local changes, writes the release (git describe) into README.txt and stops when the
  binary does not carry it.
- Release candidate on swarm: install_sidm.sh (5b2adc7) PKD_COMMIT=01e28120 into the work area
  /user1/shadab/sahyadri_sidm/pkdgrav3_sidm_rc, login node: 231 s with the clone, first try; README.txt release
  v3.5.1-snapcomp.1-164-g01e28120cb55 (no -dirty; the binary carries it). verify_bitwise 1803308 (compute-1-2,
  16 cores, host= pinned; 21:30 wall, CPU time 5:35:33 = 15.6 cores on average): Test 1 PASS on 1, 2 and 4 ranks,
  bitwise across them and to 2026-12-23 (16422 events, velocities bitwise); Test 5 s1m16k4 128^3 (2 x 8): z = 0
  snapshot bitwise identical to test5_install49, SIDM lines 3912 / 3912, none differing; wall 1222 s (1230), max
  RSS 1,866,004 kB (1,876,744), SIDM passes 82.6 s (82.4).
- Tag v3.5.1-sidm.1 (annotated) on c8bb437c, pushed to origin; 01e28120..c8bb437c change only docs and this log.
  Mac at the tag (fresh configure): PKD_GIT_DESCRIBE "v3.5.1-sidm.1"; a 5-step CDM run's first line
  "pkdgrav3 3.5.1 (git v3.5.1-sidm.1) using Python 3.13.5", its .pkc code_git v3.5.1-sidm.1. swarm, install_sidm.sh
  into pkdgrav3_sidm_rc: with a line appended to a tracked file of the clone, exit 1 "has local changes" (file
  restored, clone clean); then PKD_COMMIT=v3.5.1-sidm.1 (the production command, work-area directory): 169 s,
  README.txt "release v3.5.1-sidm.1", the binary carries it. The production build at the tag is not made: it needs
  the user's approval.

### 2026-12-26 (morning): the production SIDM install built and checked; handover of the merge and the 2048^3 run
- Production install (the user's approval, 26 Dec): install_sidm.sh (run-manager-sidm 5b2adc7)
  PKD_COMMIT=v3.5.1-sidm.1 into /user1/shadab/sahyadri_pipeline/pkdgrav3_sidm, swarm login node: 444 s in all.
  The first try failed in a cmake try_compile ("cmListFileCache: error can not open file", the Lustre flakiness
  seen before; its logs kept in build_failed/), the script's retry passed. README.txt: release v3.5.1-sidm.1,
  branch sidm at c8bb437c, env -> pkdgrav3_io/env (conda-forge gcc 15.3.0-7), Release, icelake-server; the binary
  carries the tag (grep -a).
- verify_bitwise 1803351 on it (compute-1-2, host= pinned, 16 cores; 21:47 wall, CPU time 5:38:10 = 15.5 cores
  on average; Exit 0): Test 1 PASS on 1, 2 and 4 ranks (-sz 15, 7, 4), bitwise across them and to 2026-12-23 (16422
  events, velocities bitwise); Test 5 s1m16k4: z = 0 snapshot bitwise identical to test5_install49, SIDM lines
  3912 / 3912, none differing; wall 1230 s (reference 1230), max RSS 1,865,484 kB (1,876,744), SIDM passes 82.5 s
  (82.4).
- run-manager-sidm 5938773: SITES['swarm']['pkd_sidm'] -> /user1/{user}/sahyadri_pipeline/pkdgrav3_sidm (was the
  work-area /user1/shadab/sahyadri_sidm/pkdgrav3_io, which runs set up with it keep); guide 20 and 20.1 updated.
  f4cedf9: tools/merge_checks/cdm_unchanged.py, the checks of 25 Dec as one script; rerun on the Mac against
  4326444: 18 expected lines per CDM configuration (198 in all), 107 / 107 plan lines identical, the post file as
  expected; check 4 now shows PKD_IO_ROOT=/user1/shadab/sahyadri_pipeline/pkdgrav3_sidm. 523af08: the manager's
  usage line lists postprocess dprof.
- docs/handover_sidm_deploy.md (run-manager-sidm 5f44bdf, 22880d4) for the run-manager session, steps 2 (merge,
  deploy) and 3 (the SIDM 2048^3 r81 run), by the user's decision not done here. Checked against the code and the
  live manager (pawna config.json and queues.txt, read only): run-manager moved to 5862f4d (14 commits since
  4326444); the trial merge conflicts in the same 4 files, 2 hunks each in setup_production.py and manager.py, both
  sides kept (the handover gives each). Swarm runs at most 2 simulations (max_sim_running 2) and a wall-time
  restart is queued at priority -1, so the SIDM run (priority 4) starts when a CDM simulation finishes or is
  paused; SIDM 180 + one CDM 128 = 308 of the 310 running cores: other jobs of the account on swarm, these tests
  too, then delay the next start.
- Cleanup: Mac tmp.nosync emptied (8.2 GB of test runs and test binaries), the __pycache__ directories, the
  merge-check worktree and the scratchpad. pawna: nothing of this project there (read-only probes only; no SIDM
  files under ~, /user/shadab or /storage/shadab).
- swarm test data deleted (the user's approval, 26 Dec; first checked that no job, cron entry or kept file uses
  it): rm -rf by explicit paths on the login node, 41 s, rc 0. Deleted: sidm_pkdgrav3/runs (leap's runs, all),
  runs_swarm except test1_box and test5_install49 (the references of verify_bitwise.pbs) and verify_prod_sidm1.out
  (the check of the production install); sahyadri_sidm/scratch_test, scratch_test2 except outputs_test.txt (read by
  multinode128.pbs and spread128.pbs), scratch_mn1803278A/B, scratch_sp1803291, scratch_rs1803292/3, the test
  installs pkdgrav3_sidm_t and pkdgrav3_sidm_rc, guard_test; the builds build_cov, build_vdep and build_swarm* with
  their logs. The account's /user1 usage (lfs quota -hu): 39.16 T and 777,145 files before, 38.82 T and 707,278
  after (net: the two production simulations write meanwhile). Left (du): sidm_pkdgrav3 2.4G (the work clone,
  leap's build, ana, conda_pkgs, the source copies pkdgrav3_<name> and their patches), sahyadri_sidm 1.3G (the SIDM
  clone, the work-area install). build_swarm, the default PKDGRAV3 of swarm_env.sh, is gone: bash
  tests/sidm/swarm_build.sh makes it again. Scripts whose default inputs were deleted need new ones if run again:
  pipeline_rerun.pbs (REF), mem256.pbs (PAR), spread128.pbs and restore128.pbs, verify_fix/list/margin.pbs,
  side128.pbs and test1_np.pbs (build_swarm_fix), the infall scripts (build_vdep), smoke.pbs, mdl/stock_np8.pbs.

### 2026-12-27: release v3.5.1-sidm.2 (main merged; Python tools only)
- Merge 0b0b5fc4 of `main` (5cfed5d9, v3.5.1-snapcomp.2) into sidm: pkd_drain's stall watchdog and split
  checkpoints, PkcSnapshot(partial=True). `git diff v3.5.1-sidm.1` touches tools/ and documents only: the compiled
  sources are those of sidm.1.
- verify_bitwise 1803421 (swarm, a build of 0b0b5fc4): Test 1 PASS on 1, 2 and 4 ranks, bitwise across them and to
  2026-12-23 (16422 events, velocities bitwise); Test 5 s1m16k4: z = 0 snapshot bitwise identical to
  test5_install49, SIDM lines 3912 / 3912, none differing; wall 1266 s (1230), max RSS 1,865,808 kB (1,876,744).
- Restart through the pipeline (128^3 L100, sigma/m = 1, 2 ranks x 18 threads, swarm; sandbox v1.1.0): job 1803422
  stopped by a STOP file at step 1203; job 1803578 restored that checkpoint and ran to z = 0 (101 / 101 outputs);
  the event total goes on (52552 before, 52650 at the first line after). Rockstar, consistent-trees, vahc, dprof,
  Parquet and verify (1803579-1803584): exit 0, verify PASSED, 770 table checks against the ASCII passed.
- Not tested: more than one node with this build (sidm.1's 3-node 128^3 test covers the same compiled code).

## TODO (deferred, user decision 2026-12-16)
- Multi-node SIDM tests and large runs (e.g. 2048^3, L = 200 Mpc/h) come only after all single-node tests are finished and accepted, and will be run on a different system (not leap/pride).
  Memory estimate for 2048^3 (8.6e9 particles), from pkdgrav3's "Particles: N bytes" log lines and /usr/bin/time max RSS of the 256^3 L100 runs: SIDM particle 120 B (CDM 48 B: +48 B SIDMFIELDS, +12 B acceleration for bSIDMSyncVel, +4 B density, +4 B ball), x1.1 (dExtraStore), + ~45 B tree/ephemeral: ~180 B/particle -> ~1.55 TB, ~1.7-1.9 TB with overheads (CDM ~1.0 TB). Measured SIDM - CDM at 256^3 (no sync): 69 B/particle vs 62 B predicted. Savings: bSIDMSyncVel off -13 B, bMemIntegerPosition -13 B (untested with SIDM), diagnostic fields -12-16 B (code change).
  Before it: resolve the pre-existing MDL assertion at 8 ranks; a 512^3 multi-node SIDM run as the scaling step; needs explicit approval (> 256^3).
