/*  This file is part of PKDGRAV3 (http://www.pkdgrav.org/).
 *  SIDM parameters passed to the smooth functions inside SMF (filled by MSR::SIDMSetSMF).
 */
#ifndef SIDM_SIDM_PARAMS_H
#define SIDM_SIDM_PARAMS_H
#include <cstdint>

struct sidmParams {
    double dSigmaCode; // (sigma/m)_0 in code units (code length^2 / code mass)
    double dWKms;      // velocity scale w in km/s; <= 0: constant cross-section
    double dKmPerSec;  // code velocity -> km/s
    double dVelFac;    // stored velocity -> physical peculiar velocity (code units): 1/a when comoving
    double dRhoFac;    // comoving kernel (1/volume) -> physical: 1/a^3 when comoving
    double dDelta;     // top-level time step (code time); a particle on rung r has dt = dDelta / 2^r
    double dKappa;     // SIDM time step safety factor
    double dDtFrac;    // fraction of the SIDM step scattered in this pass: 1 / (number of passes of the sub-step)
    uint64_t uSeed;    // base seed (iSIDMSeed)
    uint64_t uStep;    // identifies the sub-step (bits of dTime), so draws differ between steps
    int nNeighbors;    // target neighbour number of the SIDM kernel (nSIDMNeighbors)
    int bElapsed;      // SIDM step = fElapsed * dDelta (bSIDMRungs); otherwise dDelta / 2^rung
    int bSync;         // synchronise velocities before scattering (bSIDMSyncVel, main time-stepping loop)
    /* Velocity synchronisation (bSync): with the KDK scheme a particle on rung r stores v(t0) + a(t0) K(t0, dt/2)
    ** (opening kick) while the scatter happens at a time t0 + tau inside or at the end of its step. Its
    ** velocity at that time is v + a accFac dSyncFac[r], dSyncFac[r] = K(t0, tau) - K(t0, dt/2). */
    static constexpr int nSyncRungs = 64;
    double dSyncFac[nSyncRungs];
};

#endif
