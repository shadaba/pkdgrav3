# Self-interacting dark matter (branch `sidm`): release v3.5.1-sidm.2

pkdgrav3 3.5.1 with the compressed snapshot output of `v3.5.1-snapcomp.1` and Monte Carlo self-interacting dark
matter (SIDM): elastic, isotropic scattering with a constant or velocity-dependent cross-section. Branch `sidm` of
https://github.com/shadaba/pkdgrav3, release tag `v3.5.1-sidm.2`. Every test and measurement behind this page,
with how it was made, is in [tests/sidm/WORKLOG.md](../tests/sidm/WORKLOG.md).

`v3.5.1-sidm.2` (27 Dec 2026) has the compiled sources of `v3.5.1-sidm.1`: runs give the same results, and one
release can restart the other's checkpoints. It adds the Python tools of branch `main` at `v3.5.1-snapcomp.2`:
`pkd_drain` abandons and retries a stalled copy and drains checkpoints split between two directories, and
`PkcSnapshot(partial=True)` reads snapshots archived in part.

## Which code ran a simulation

| where | what it says |
|---|---|
| first line of every run's log (a restore too) | `pkdgrav3 3.5.1 (git v3.5.1-sidm.2) using Python 3.x.y` |
| every compressed snapshot, info JSON (`.pkc` header) | `sim.code_git`: the same string; `sidm`: the model and its parameters ([snapcomp_format.md](snapcomp_format.md)) |
| an install made by sahyadri-sandbox `install_sidm.sh` | its `README.txt`: release, commit, compilers, build flags |

The string is `git describe` of the source tree, taken when CMake configures the build: the tag when built at it,
`v3.5.1-sidm.2-<commits>-g<hash>` from a later commit, `-dirty` with local changes. Configure again after a
checkout (`tools/pegasus/compile_pegasus.sh` always does), or the string names the previous source.

## Method

The scheme is described in [sidm/sidm.h](../sidm/sidm.h); in short:
- Every active dark-matter particle i takes its `nSIDMNeighbors` nearest neighbours as candidate partners (kernel:
  the M4 spline with support at the distance of the last neighbour). The pair probability over i's SIDM step is
  P_ij = 1/2 m_j (sigma(v)/m) v W(r_ij, h_i) dt_i, v the relative speed, all physical; the pair is evaluated from
  j's side as well, hence the 1/2.
- Candidates (a draw below P_ij) carry a random 64-bit key; pairs are executed in increasing key order, in parallel
  rounds, as a serial code that took one pair at a time would. A scatter is isotropic in the pair's centre-of-mass
  frame, computed in double precision (velocities are stored as float).
- sigma/m = (sigma/m)_0, or (sigma/m)_0 / (1 + v^2/w^2)^2 with w = `dSIDMVelScale`.
- SIDM step dt_SIDM = kappa / (rho <(sigma/m) v>), rho and the 1D velocity dispersion sigma_1D from the same
  kernel, <.> over the pair speeds of a Maxwellian of that dispersion (constant sigma/m: <v> = 4 sigma_1D / sqrt(pi)).
  With `bSIDMRungs` a particle is evaluated at a gravity step with
  probability q = dt_grav / min(dt_SIDM, `dSIDMMaxGravSteps` dt_grav), over dt_grav / q (unbiased random thinning).
  A sub-step whose largest P_ij exceeds `dSIDMMaxPairProb` is scattered in several passes. With `bSIDMSyncVel` the
  velocities are synchronised to the scatter time (the KDK velocity of each particle at that time).
- Random numbers are counter-based (a hash of the seed, the time, the particle IDs and a stream number): the results
  do not depend on the number of MPI ranks or threads. Particle IDs are needed (`bMemUnordered = False`).

## Parameters

All in [parameters.toml](../parameters.toml), section "Self-Interacting Dark Matter".

| parameter | default | meaning | Sahyadri SIDM runs |
|---|---|---|---|
| `bDoSIDM` | False | enable scattering | True |
| `dSIDMCrossSection` | 0 | (sigma/m)_0 in cm^2/g | 1 |
| `dSIDMVelScale` | 0 | w in km/s; <= 0: constant sigma/m | 0 |
| `nSIDMNeighbors` | 32 | neighbours: kernel size and candidate partners | 32 |
| `dSIDMTimestepKappa` | 0.04 | SIDM step safety factor kappa | 0.04 |
| `dSIDMMaxPairProb` | 0.1 | bound on P_ij (above it: passes of dt/n) | 0.1 |
| `bSIDMRungs`, `dSIDMMaxGravSteps` | True, 16 | per-particle SIDM steps by random thinning, at most 16 gravity steps | True, 16 |
| `bSIDMSyncVel` | True | scatter synchronised velocities | True |
| `iSIDMSeed` | 42 | base seed of the draws | the IC seed |

## Validation

| test | result |
|---|---|
| 1: uniform box, scattering rate, conservation | PASS (leap, Mac); bitwise identical on 1, 2 and 4 ranks (leap; swarm, `verify_bitwise.pbs`) |
| 1v: velocity-dependent sigma/m | PASS: event count, rate against particle speed, time step against the closed form |
| 2: thermalisation of a cold-hot mixture | PASS (relaxation rate 0.836 Gamma against 0.808 expected, KS p = 1.0) |
| 3: Hernquist halo, sigma/m = 1 | PASS over 0.5-3.5 Gyr: cored (density slope > -0.5), isothermal, dE/E0 -1.6e-5; converged in N, softening and time step |
| 4: Hernquist halo, sigma/m = 50 | PASS: gravothermal collapse (density at the 100 central particles x135 by 0.50 Gyr), max P 0.038, max abs(dE/E0) 1.4e-4 |
| 5: 128^3 L12.5 cosmological box, sigma/m = 1 | PASS: z = 0 P(k) against CDM 3.3e-4 (criterion < 1%), wall +23.5% (leap); scattering rate 0.993-1.015 of an independent prediction in every 10-step block from z = 22 to 0, constant and velocity-dependent sigma/m |
| 6: 256^3 L100, sigma/m = 1 | PASS: P(k) 1.4e-3 |
| 7: infall of a bound pair (1e11 + 1e10 Msun) into a 1e12 Msun host: CDM, sigma/m = 1, velocity-dependent | code checks PASS (and in the two follow-ups) |
| swarm 256^3 L200 CDM and SIDM twins (Sahyadri set-up) | all 8 stages of the Sahyadri pipeline, from pkdgrav3 through Rockstar and consistent-trees to its verify step; SIDM / CDM wall 1.12, max RSS +56 B per particle |
| swarm 128^3 L200, 6 ranks over 3 nodes, 3 restarts | all 11 outputs, the same IDs, z = 0 P(k) within 1.2e-3 of a one-node run for k <= 0.96 h/Mpc; events within the spread between realizations (~1%); one checkpoint restored on 5, 14 and 42 domains gives totals within 0.11% |
| release check (this tag against the code before it) | Mac: Test 1 bitwise; a 64^3 SIDM run with compressed output: SIDM lines and checkpoints identical, every snapshot block identical (a file orders its blocks as the writer threads finish, which varies from run to run), headers differ only in `code_git`, time and the new `sidm` block. swarm, the candidate built by `install_sidm.sh` (job 1803308): Test 1 PASS, bitwise on 1, 2 and 4 ranks and to the reference (16422 events); Test 5's z = 0 snapshot and its 3912 SIDM lines bitwise those of the 650f8bd6-era install |

## Behaviour to know

- **Restores.** A restore from a checkpoint inside a segment (between two `dRedTo` outputs: production's
  checkpoints every 100 steps and at the wall-time stop) cuts the segment's remaining steps from the restored time,
  which changes the later times in their last bits, and the draws are keyed by the time: from there the run is
  another, equally valid realization, not bitwise the uninterrupted one (swarm, 128^3). A restore at the end of a
  segment reproduced the uninterrupted run (Mac release check, 64^3: all 297 later SIDM lines identical). The event
  total is kept in the checkpoint (per-particle counters).
- **Spread between realizations.** At 128^3 L200 with sigma/m = 1, runs on 5, 14 and 42 domains agree to 1 event
  for the first 400 steps, then decorrelate; their totals differ by ~1% (sd 0.97%; Poisson 0.41%): compare runs at
  that level.
- **Cost and memory.** 256^3 L200 on swarm: SIDM / CDM wall 1.12, both with the gravity fix below. Projection for
  2048^3 L200 with sigma/m = 1: ~1.12 x the core-hours of a CDM run with the fix (plus what 6 ranks lose to 4 in
  scaling, not measured); memory ~120 B per particle (1.03 TB) at the end of a run, a peak of ~126 B (1.08 TB) in
  the start-of-run rates pass: 3 swarm nodes of 480 GB hold it, 2 do not.
- **Limits.** `bDualTree` is not supported. With several ranks use `-sz` 4 or more per rank (fewer leaves MDL
  without its dedicated MPI thread, which stock pkdgrav3 does not support). 8 ranks on one leap node hit an MDL
  assertion of stock pkdgrav3; 6 ranks over 3 swarm nodes ran clean.

## Changes outside SIDM (since v3.5.1-snapcomp.1)

- Gravity (`gravity/grav2.cxx`, d760d07e): pkdGravInteract sets the sink's acceleration input again, as pkdgrav3
  did before upstream 13284008. Unset, it held stale heap bytes, often subnormal floats, which x86 cores handle
  slowly, so gravity's speed depended on the run's history: an SIDM run without scatters had 1.34-1.43 x CDM's
  gravity time, and the 256^3 L200 CDM run on swarm took 28% less wall with the fix. The value enters only with
  `bGravStep` (off by default and in Sahyadri); without it, forces, potentials, rungs and snapshots are bitwise
  unchanged.
- MDL (`mdl2/mpi/mdl.cxx`, 8956f9e5, d28be9f5): cache flush messages from other ranks could arrive, or be
  combined, after a cache had closed (SIGSEGV in two SIDM halo runs on leap, 4 ranks); messages are now counted per
  peer and waited for, and the last queued flushes are combined before the cache closes.
- Tree build (`domains/tree.cxx`, 8334ce70): no acceleration sum or box of balls when the tree keeps neither
  (results unchanged).
- Provenance: the log's first line (above) and the info JSON's `sidm` block.
- From branch `main`: `pkc_to_gadget --blocks`, `--from-hdf5`, version-3 cosmology; snapcomp CMake fix.

## Build and deploy

- Any machine: as pkdgrav3 ([install.rst](install.rst)), from the tag (`git checkout v3.5.1-sidm.2`).
- Sahyadri on swarm: `PKD_COMMIT=v3.5.1-sidm.2 bash scripts/pkdgrav3_pipeline/install_sidm.sh swarm <dir>` in
  sahyadri-sandbox (its guide, section 20.1), which builds with `tools/pegasus/compile_pegasus.sh` (CMake Release,
  `TARGET_ARCHITECTURE=icelake-server`, the production conda compilers); check the build with
  `tests/sidm/swarm/verify_bitwise.pbs` (Test 1 on 1, 2 and 4 ranks; Test 5 bitwise against a reference).
