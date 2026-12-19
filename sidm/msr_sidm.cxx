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
    s.nNeighbors = parameters.get_nSIDMNeighbors();
    s.bElapsed = bSIDMElapsed;
    s.bSync = bSIDMSync;
    for (int r = 0; r < sidmParams::nSyncRungs; ++r) s.dSyncFac[r] = bSIDMSync ? dSIDMSyncFac[r] : 0.0;
    s.uSeed = uint64_t(parameters.get_iSIDMSeed());
    uint64_t bits;
    static_assert(sizeof(bits) == sizeof(dTime));
    std::memcpy(&bits, &dTime, sizeof(bits));
    s.uStep = bits;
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
    /*
    ** Velocity synchronisation (main loop, dStep >= 0). Called after the gravity pass of the sub-step, so a
    ** particle that was just kicked (rung >= uRung) stores v(t) + a(t) K(t, dt/2) with the acceleration
    ** just computed, or v(t) if the opening kick was deferred (bKickOpen false, output steps). dStep counts
    ** top-level steps, so its fraction s is an exact binary fraction: a particle on rung r is the fraction
    ** u = frac(s 2^r) through its step (u = 0: just kicked), tau = u dt_r after its opening kick at
    ** t0 = dTime - tau, and its velocity at dTime is v + a (K(t0, tau) - K(t0, dt_r/2)).
    */
    bSIDMSync = dStep >= 0.0 && parameters.get_bSIDMSyncVel();
    if (bSIDMSync) {
        const double s = dStep - std::floor(dStep);
        const int nRungs = std::min(sidmParams::nSyncRungs, int(parameters.get_iMaxRung()) + 1);
        for (int r = 0; r < sidmParams::nSyncRungs; ++r) {
            dSIDMSyncFac[r] = 0.0;
            if (r >= nRungs) continue;
            const double dt = std::ldexp(dDelta, -r);
            const double x = std::ldexp(s, r);
            const double u = x - std::floor(x);
            if (u == 0.0 && !bKickOpen) continue; // synchronised already
            const double tau = u * dt;
            const double t0 = dTime - tau;
            dSIDMSyncFac[r] = Comove() ? csmComoveKickFac(csm, t0, tau) - csmComoveKickFac(csm, t0, 0.5 * dt) : tau - 0.5 * dt;
        }
    }
    ServiceSIDMStats::input in;
    in.dDelta = dDelta;
    in.dMaxGravSteps = parameters.get_dSIDMMaxGravSteps();
    in.bElapsed = bSIDMRungs;
    in.uSeed = uint64_t(parameters.get_iSIDMSeed());
    static_assert(sizeof(in.uStep) == sizeof(dTime));
    std::memcpy(&in.uStep, &dTime, sizeof(in.uStep));
    in.iMode = SIDMStatsInput::PREPARE; // mark the particles that take an SIDM step now
    ServiceSIDMStats::output st;
    mdl->RunService<ServiceSIDMStats>(sizeof(in), &in, &st, sizeof(st));
    const double dCoverNow = st.dCover;
    in.iMode = SIDMStatsInput::COUNT;
    ReSmooth(dTime, dDelta, SMX_SIDM_PROPOSE_GATHER, 1);
    mdl->RunService<ServiceSIDMStats>(sizeof(in), &in, &st, sizeof(st));
    const uint64_t nKNN = st.nNotDone;
    if (nKNN) {
        Smooth(dTime, dDelta, SMX_SIDM_PROPOSE, 1, nNeighbors);
        mdl->RunService<ServiceSIDMStats>(sizeof(in), &in, &st, sizeof(st));
    }
    if (bRateOnly) { // start of a run: only the rates (fDtSIDM) for the first gravity rungs; nothing scatters
        print("SIDM: rates of {} particles (start of run), min dtSIDM {:.3e}\n", st.nActive, st.dtMinActive);
        return;
    }
    int nRounds = 0;
    while (st.nOpen > 0) {
        if (++nRounds > 64) {
            print_warning("WARNING: SIDM: {} open candidates left after 64 rounds; dropped\n", st.nOpen);
            break;
        }
        ReSmooth(dTime, dDelta, SMX_SIDM_SCATTER, 1);
        // Always repropose after a scatter round: with the new velocities a proposer may accept pairs
        // it had rejected, so the open count can only be known after this pass.
        ReSmooth(dTime, dDelta, SMX_SIDM_REPROPOSE, 1);
        mdl->RunService<ServiceSIDMStats>(sizeof(in), &in, &st, sizeof(st));
    }
    /* Next SIDM rung of the particles evaluated this sub-step (their velocities are final now) */
    /* Diagnostics: events this sub-step, largest pair probability, smallest SIDM time step */
    // Coverage: summed SIDM step of the evaluated particles, in units of dDelta; over a run it should equal
    // N x (number of top-level steps): every particle evaluated over every interval exactly once.
    static double dCoverTotal = 0.0;
    dCoverTotal += dCoverNow;
    const uint64_t nEvents = (st.nScatterTotal - std::min(nScatterPrev, st.nScatterTotal)) / 2;
    nScatterPrev = st.nScatterTotal;
    print("SIDM: active {} events {} (total {}) rounds {} max P {:.3e} min dtSIDM {:.3e} kNN {} rung {} cover {:.6e}\n", st.nActive, nEvents,
          st.nScatterTotal / 2, nRounds, st.fPmaxActive, st.dtMinActive, nKNN, uRung, dCoverTotal);
    if (st.fPmaxActive > 0.1) print_warning("WARNING: SIDM: max P_ij = {:.3f} > 0.1 (reduce dSIDMTimestepKappa or the time step)\n", st.fPmaxActive);
}
