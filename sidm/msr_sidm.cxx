/*  This file is part of PKDGRAV3 (http://www.pkdgrav.org/).
 *  Self-interacting dark matter (SIDM): master-side setup and the per-sub-step scattering call.
 *
 *  PKDGRAV3 is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 */
#ifdef HAVE_CONFIG_H
    #include "config.h"
#else
    #include "pkd_config.h"
#endif
#include "master.h"
#include <cmath>
#include <cstring>
#include "smooth/smoothfcn.h"
#include "sidm/sidm.h"
#include "sidm/sidmstats.h"

/*
** Units. With a physical unit system (dMsolUnit and dKpcUnit given, or a cosmological box set up
** from nGrid/dBoxSize) dSIDMCrossSection is in cm^2/g and dSIDMVelScale in km/s. Without one
** (pure code units, e.g. the unit tests) both are taken to be in code units.
**
** Comoving runs: positions are comoving and the stored velocity is v = a^2 dx/dt, so the physical
** peculiar velocity is v/a and a comoving kernel density is divided by a^3 to make it physical.
** The scattering itself is a rotation of the relative velocity in the CM frame; it is applied to
** the stored velocities directly (the factor a cancels).
*/
static int bSIDMElapsed = 0; // set by SIDMScatter for the smooth passes of its sub-step
static int bSIDMSync = 0;    // velocity synchronisation table below is valid (SIDMScatter)
static double dSIDMSyncFac[sidmParams::nSyncRungs];
static int nSIDMPasses = 1; // passes of the current sub-step (pair probability bound, dSIDMMaxPairProb)
static int iSIDMPass = 0;   // current pass, 0 .. nSIDMPasses - 1

void MSR::SIDMSetSMF(SMF* smf, double dTime, double dDelta) {
    sidmParams& s = smf->sidm;
    const bool bPhysicalUnits = (parameters.has_dMsolUnit() && parameters.has_dKpcUnit()) || parameters.get_nGrid() > 0;
    if (bPhysicalUnits) {
        const double gMass = units.dMsolUnit * MSOLG;
        const double cmLength = units.dKpcUnit * KPCCM;
        s.dSigmaCode = parameters.get_dSIDMCrossSection() * gMass / (cmLength * cmLength);
        s.dKmPerSec = units.dKmPerSecUnit;
    }
    else {
        s.dSigmaCode = parameters.get_dSIDMCrossSection();
        s.dKmPerSec = 1.0;
    }
    s.dWKms = parameters.get_dSIDMVelScale();
    const double a = Comove() ? csmTime2Exp(csm, dTime) : 1.0;
    s.dVelFac = 1.0 / a;
    s.dRhoFac = 1.0 / (a * a * a);
    s.dDelta = dDelta;
    s.dKappa = parameters.get_dSIDMTimestepKappa();
    s.dDtFrac = 1.0 / double(nSIDMPasses);
    s.nNeighbors = parameters.get_nSIDMNeighbors();
    s.bElapsed = bSIDMElapsed;
    s.bSync = bSIDMSync;
    for (int r = 0; r < sidmParams::nSyncRungs; ++r) s.dSyncFac[r] = bSIDMSync ? dSIDMSyncFac[r] : 0.0;
    s.uSeed = uint64_t(parameters.get_iSIDMSeed());
    uint64_t bits;
    static_assert(sizeof(bits) == sizeof(dTime));
    std::memcpy(&bits, &dTime, sizeof(bits));
    s.uStep = iSIDMPass == 0 ? bits : sidmMix(bits ^ (uint64_t(iSIDMPass) * 0x9e3779b97f4a7c15ULL)); // own draws per pass
}

/* End of an SIDM sub-step: clear the sub-step state of the particles it involved (sidm/sidm_work.h) */
static void SIDMFinish(mdl::mdlClass* mdl, ServiceSIDMStats::input in) {
    in.iMode = SIDMStatsInput::FINISH;
    ServiceSIDMStats::output st;
    mdl->RunService<ServiceSIDMStats>(sizeof(in), &in, &st, sizeof(st));
}

/*
** One SIDM sub-step. bSIDMRungs (main time-stepping loop): at the end of each of its gravity steps a
** particle is evaluated with probability q = min(1, dtGrav / min(fDtSIDM, dSIDMMaxGravSteps dtGrav)),
** over dt = dtGrav / q (unbiased random thinning; see sidm/sidmstats.cxx). Otherwise (Python
** drivers) every active particle scatters over its gravity step dDelta / 2^rung. Call with a built tree. Main loop: after
** the gravity pass (closing and opening kicks) of the sub-step, with bSIDMSyncVel scattering every
** particle's velocity at the sub-step time. Python drivers: velocities as stored.
*/
void MSR::SIDMScatter(double dTime, double dDelta, uint8_t uRung, bool bSIDMRungs, double dStep, bool bKickOpen, bool bRateOnly) {
    const int nNeighbors = parameters.get_nSIDMNeighbors();
    if (parameters.get_bMemUnordered()) {
        print_error("ERROR: bDoSIDM requires particle ids: set bMemUnordered = False\n");
        Exit(1);
    }
    if (parameters.get_bDualTree()) {
        print_error("ERROR: bDoSIDM does not support bDualTree yet\n");
        Exit(1);
    }
    /*
    ** Rounds: scatter the mutually smallest open keys, then recompute the open candidates of the
    ** proposers. A cheap reduction (ServiceSIDMStats) counts the open candidates, so a sub-step
    ** without candidates costs one smooth pass and one with events 1 + 2 x rounds.
    */
    static uint64_t nScatterPrev = 0;
    bSIDMElapsed = bSIDMRungs;
    bSIDMSync = dStep >= 0.0 && parameters.get_bSIDMSyncVel();
    ServiceSIDMStats::input in;
    in.dDelta = dDelta;
    in.dMaxGravSteps = parameters.get_dSIDMMaxGravSteps();
    in.bElapsed = bSIDMRungs;
    in.uSeed = uint64_t(parameters.get_iSIDMSeed());
    static_assert(sizeof(in.uStep) == sizeof(dTime));
    std::memcpy(&in.uStep, &dTime, sizeof(in.uStep));
    in.iMode = SIDMStatsInput::PREPARE; // mark the particles that take an SIDM step now
    in.bFull = uRung == 0;              // top step: clear every particle (sidm/sidm_work.h)
    in.iPad = 0;
    ServiceSIDMStats::output st;
    mdl->RunService<ServiceSIDMStats>(sizeof(in), &in, &st, sizeof(st));
    const double dCoverNow = st.dCover;
    in.iMode = SIDMStatsInput::COUNT;
    /*
    ** Velocity synchronisation (main loop, dStep >= 0). Called after the gravity pass of the sub-step, so a
    ** particle that was just kicked (rung >= uRung) stores v(t) + a(t) K(t, dt/2) with the acceleration
    ** just computed, or v(t) if the opening kick was deferred (bKickOpen false, output steps). dStep counts
    ** top-level steps, so its fraction s is an exact binary fraction: a particle on rung r is the fraction
    ** u = frac(s 2^r) through its step (u = 0: just kicked), tau = u dt_r after its opening kick at
    ** t0 = dTime - tau, and its velocity at dTime is v + a (K(t0, tau) - K(t0, dt_r/2)).
    ** Only the rungs up to the deepest one in use are needed (PREPARE: gravity changes only the rungs of
    ** active particles, and the others are on shallower rungs), and K(t0, 0) = 0 exactly: from 2 x 64
    ** integrals to at most 2 x uRung + (deepest - uRung + 1) on the master, while the workers wait.
    */
    if (bSIDMSync) {
        const double s = dStep - std::floor(dStep);
        const int nRungs = std::min({sidmParams::nSyncRungs, int(parameters.get_iMaxRung()) + 1, int(st.iMaxRungActive) + 1});
        for (int r = 0; r < sidmParams::nSyncRungs; ++r) {
            dSIDMSyncFac[r] = 0.0;
            if (r >= nRungs) continue;
            const double dt = std::ldexp(dDelta, -r);
            const double x = std::ldexp(s, r);
            const double u = x - std::floor(x);
            if (u == 0.0 && !bKickOpen) continue; // synchronised already
            const double tau = u * dt;
            const double t0 = dTime - tau;
            if (Comove()) dSIDMSyncFac[r] = (tau > 0.0 ? csmComoveKickFac(csm, t0, tau) : 0.0) - csmComoveKickFac(csm, t0, 0.5 * dt);
            else dSIDMSyncFac[r] = tau - 0.5 * dt;
        }
    }
    /*
    ** Pair probability bound (dSIDMMaxPairProb = Pcap > 0). The first proposal pass measures the largest P_ij
    ** of the sub-step over the full SIDM steps. If it exceeds Pcap the candidates are discarded and the
    ** sub-step is scattered in n = ceil(max P / (0.95 Pcap)) passes, each over dt/n with its own draws
    ** (uStep mixed with the pass number) and the velocities left by the previous pass: n independent
    ** sub-intervals, so the expected number of events is unchanged while every P_ij is ~ max P / n.
    ** The 0.95 leaves room for P_ij that grow because a scatter raised a relative speed. A pair can scatter
    ** once per pass. Only rare sub-steps (a particle on a stale, too long SIDM step) need more than one pass.
    */
    const double dPcap = parameters.get_dSIDMMaxPairProb();
    nSIDMPasses = 1;
    iSIDMPass = 0;
    uint64_t nKNN = 0;
    int nRounds = 0;
    double dPmaxPass = 0.0;
    for (int iPass = 0; iPass < nSIDMPasses; ++iPass) {
        iSIDMPass = iPass;
        ReSmooth(dTime, dDelta, SMX_SIDM_PROPOSE_GATHER, 1); // also resets the sub-step state
        mdl->RunService<ServiceSIDMStats>(sizeof(in), &in, &st, sizeof(st));
        if (st.nNotDone) {
            nKNN += st.nNotDone;
            Smooth(dTime, dDelta, SMX_SIDM_PROPOSE, 1, nNeighbors);
            mdl->RunService<ServiceSIDMStats>(sizeof(in), &in, &st, sizeof(st));
        }
        if (bRateOnly) { // start of a run: only the rates (fDtSIDM) for the first gravity rungs; nothing scatters
            print("SIDM: rates of {} particles (start of run), min dtSIDM {:.3e}\n", st.nActive, st.dtMinActive);
            SIDMFinish(mdl, in);
            return;
        }
        if (iPass == 0 && nSIDMPasses == 1 && dPcap > 0.0 && st.fPmaxActive > dPcap) {
            nSIDMPasses = std::min(1024, int(std::ceil(st.fPmaxActive / (0.95 * dPcap))));
            iPass = -1; // discard these candidates; start again with dt / nSIDMPasses
            continue;
        }
        dPmaxPass = std::max(dPmaxPass, st.fPmaxActive);
        int nRoundsPass = 0;
        while (st.nOpen > 0) {
            if (++nRoundsPass > 64) {
                print_warning("WARNING: SIDM: {} open candidates left after 64 rounds; dropped\n", st.nOpen);
                break;
            }
            ReSmooth(dTime, dDelta, SMX_SIDM_SCATTER, 1);
            // Always repropose after a scatter round: with the new velocities a proposer may accept pairs
            // it had rejected, so the open count can only be known after this pass.
            ReSmooth(dTime, dDelta, SMX_SIDM_REPROPOSE, 1);
            mdl->RunService<ServiceSIDMStats>(sizeof(in), &in, &st, sizeof(st));
        }
        nRounds += nRoundsPass;
    }
    const int nPasses = nSIDMPasses;
    nSIDMPasses = 1;
    iSIDMPass = 0;
    SIDMFinish(mdl, in);
    /* Next SIDM rung of the particles evaluated this sub-step (their velocities are final now) */
    /* Diagnostics: events this sub-step, largest pair probability, smallest SIDM time step */
    // Coverage: summed SIDM step of the evaluated particles, in units of dDelta; over a run it should equal
    // N x (number of top-level steps): every particle evaluated over every interval exactly once.
    static double dCoverTotal = 0.0;
    dCoverTotal += dCoverNow;
    const uint64_t nEvents = (st.nScatterTotal - std::min(nScatterPrev, st.nScatterTotal)) / 2;
    nScatterPrev = st.nScatterTotal;
    // max P: largest P_ij of the passes that scattered (with several passes, over dt / passes)
    print("SIDM: active {} events {} (total {}) rounds {} max P {:.3e} min dtSIDM {:.3e} kNN {} rung {} cover {:.6e} passes {}\n", st.nActive, nEvents,
          st.nScatterTotal / 2, nRounds, dPmaxPass, st.dtMinActive, nKNN, uRung, dCoverTotal, nPasses);
    const double dPwarn = dPcap > 0.0 ? dPcap : 0.1;
    if (dPmaxPass > dPwarn) print_warning("WARNING: SIDM: max P_ij = {:.3f} > {:.3f}\n", dPmaxPass, dPwarn);
}

/*
** The SIDM model and its parameters for the info text of compressed snapshots (msr_writecompressed.cxx): the member
** ',"sidm":{...}' after "steps"; empty without bDoSIDM. Its keys differ from those of the other sections (Rockstar's
** pkc reader finds "E_z" by name); docs/snapcomp_format.md lists them.
*/
std::string MSR::SIDMInfoJson() {
    if (!parameters.get_bDoSIDM()) return "";
    const double w = parameters.get_dSIDMVelScale();
    return fmt::format(",\"sidm\":{{\"model\":\"elastic isotropic scattering, {}\",\"sigma_m_cm2_g\":{:.10g},\"velocity_scale_kms\":{:.10g},"
                       "\"neighbors\":{},\"timestep_kappa\":{:.6g},\"max_pair_probability\":{:.6g},\"random_thinning\":{},\"max_grav_steps\":{:.6g},"
                       "\"sync_velocities\":{},\"rng_seed\":{}}}",
                       w > 0.0 ? "sigma/m = sigma_m_cm2_g / (1 + (v/velocity_scale_kms)^2)^2, v the relative speed of the pair" : "constant sigma/m",
                       parameters.get_dSIDMCrossSection(), w > 0.0 ? w : 0.0, parameters.get_nSIDMNeighbors(), parameters.get_dSIDMTimestepKappa(),
                       parameters.get_dSIDMMaxPairProb(), parameters.get_bSIDMRungs() ? "true" : "false", parameters.get_dSIDMMaxGravSteps(),
                       parameters.get_bSIDMSyncVel() ? "true" : "false", parameters.get_iSIDMSeed());
}
