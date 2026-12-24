/*  This file is part of PKDGRAV3 (http://www.pkdgrav.org/).
 *  Self-interacting dark matter (SIDM): Monte Carlo elastic scattering.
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
#include <cassert>
#include <cmath>
#include <algorithm>
#include "sidm/sidm.h"

using blitz::TinyVector;

/* Velocity of Q at the scatter time (sidm_params.h, bSync); the stored velocity otherwise */
static inline TinyVector<double, 3> sidmVel(const sidmParams& S, particleStore::ParticleReference& Q) {
    TinyVector<double, 3> v = Q.velocity();
    if (S.bSync && Q.have_acceleration()) {
        const auto& a = Q.acceleration();
        const double f = S.dSyncFac[Q.rung()] * Q.accFac();
        v += f * TinyVector<double, 3>(a[0], a[1], a[2]);
    }
    return v;
}

/* Kernel density and 1D velocity dispersion of particle P from its neighbour list, in float (as the float fields
** that held them did) */
static void sidmDensitySigma(PKD pkd, particleStore::ParticleReference& P, float fBall, int nSmooth, NN* nnList, float& fRho, float& fSigV) {
    const double ih = 2.0 / fBall; // fBall = 2h
    double rho = 0.0;
    TinyVector<double, 3> vsum(0.0);
    double v2sum = 0.0;
    for (int i = 0; i < nSmooth; ++i) {
        auto Q = pkd->particles[nnList[i].pPart];
        const double mw = Q.mass() * sidmKernelW(nnList[i].fDist2, ih);
        if (mw <= 0.0) continue;
        TinyVector<double, 3> v = Q.velocity();
        rho += mw;
        vsum += mw * v;
        v2sum += mw * dot(v, v);
    }
    fRho = rho;
    double sig2 = 0.0;
    if (rho > 0.0) {
        TinyVector<double, 3> vmean = vsum / rho;
        sig2 = v2sum / rho - dot(vmean, vmean);
        if (sig2 < 0.0) sig2 = 0.0;
    }
    fSigV = sqrt(sig2 / 3.0);
}

/* SIDM time step: kappa / (rho_phys <sigma v>), <.> over the pair speeds of a local Maxwellian of 1D dispersion
** sigma_1D (constant sigma/m: sigma/m <v>, <v> = 4/sqrt(pi) sigma_1D) */
static float sidmDtSIDM(const sidmParams& S, float fRho, float fSigV) {
    const double vchar = 4.0 / sqrt(M_PI) * fSigV * S.dVelFac;
    const double rate = S.dWKms <= 0.0 ? fRho * S.dRhoFac * S.dSigmaCode * vchar // as before (bitwise)
                                       : fRho * S.dRhoFac * sidmMeanSigmaV(S, fSigV * S.dVelFac);
    return rate > 0.0 ? S.dKappa / rate : HUGE_VALF;
}

/* SMX_SIDM_DENSITY (diagnostic, tests/sidm/phase1): ball(), density() and the SIDM time step fDtSIDM of the proposals */
void sidmDensity(particleStore::ParticleReference& P, float fBall, int nSmooth, NN* nnList, SMF* smf) {
    float fRho, fSigV;
    sidmDensitySigma(smf->pkd, P, fBall, nSmooth, nnList, fRho, fSigV);
    P.set_ball(fBall); // a field of its own only with bMemBall (tests/sidm/phase1/check_density.py)
    P.set_density(fRho);
    P.sidm().fDtSIDM = sidmDtSIDM(smf->sidm, fRho, fSigV);
}

/* Local index of a particle of this thread (a combine's destination) */
static inline int32_t sidmLocalIndex(PKD pkd, const void* p) {
    return int32_t((static_cast<const char*>(p) - reinterpret_cast<const char*>(pkd->Particle(0))) / ptrdiff_t(pkd->particles.ParticleSize()));
}
/* Slot of the active particle P in the sub-step's list (sidm/sidm_work.h), set by the loop over due[] that called the pass */
static inline int32_t sidmSlot(PKD pkd, particleStore::ParticleReference& P) {
    const int32_t j = pkd->sidmw.iSlot;
    assert(j >= 0 && size_t(j) < pkd->sidmw.due.size() && pkd->sidmw.due[j] == sidmLocalIndex(pkd, &P));
    return j;
}

/*
** Candidate search shared by SMX_SIDM_PROPOSE and SMX_SIDM_REPROPOSE: evaluate the pairs (P->Q) of
** the neighbour list, and record the smallest open candidate key on P and on each Q.
*/
static void sidmCandidates(PKD pkd, const sidmParams& S, particleStore::ParticleReference& P, float fBall, int nSmooth, NN* nnList, bool) {
    auto& ps = P.sidm();
    const int32_t j = sidmSlot(pkd, P);
    const double dt = S.dDtFrac * (S.bElapsed ? S.dDelta * double(pkd->sidmw.dueElapsed[j]) : S.dDelta / double(uint64_t(1) << P.rung()));
    const double ih = 2.0 / fBall;
    const uint64_t idP = P.order();
    const TinyVector<double, 3> vP = sidmVel(S, P);
    double pmax = 0.0;
    uint64_t best = ps.uKey;
    uint32_t nOpen = 0;
    for (int i = 0; i < nSmooth; ++i) {
        auto Q = pkd->particles[nnList[i].pPart];
        if (!Q.is_dark()) continue;
        const uint64_t idQ = Q.order();
        if (idQ == idP) continue;
        const double w = sidmKernelW(nnList[i].fDist2, ih);
        if (w <= 0.0) continue;
        const TinyVector<double, 3> dv = vP - sidmVel(S, Q);
        const double v = sqrt(dot(dv, dv)) * S.dVelFac;
        const double prob = 0.5 * Q.mass() * sidmSigma(S, v) * v * w * S.dRhoFac * dt;
        if (prob > pmax) pmax = prob;
        if (sidmUniform(sidmHash(S.uSeed, S.uStep, idP, idQ, SIDM_STREAM_ACCEPT)) >= prob) continue;
        const uint64_t k = sidmPairKey(S, idP, idQ);
        auto& qs = Q.sidm();
        if (k <= ps.uLastKey || k <= qs.uLastKey) continue; // executed, or ordered before a scatter already done
        ++nOpen;
        if (k < best) best = k;
        if (k < qs.uKey) {
            qs.uKey = k;
            if (nnList[i].iPid == pkd->Self()) pkd->sidmw.mark(nnList[i].iIndex); // own particle (others: combine)
        }
    }
    ps.uKey = best;
    if (float(pmax) > pkd->sidmw.fPmax) pkd->sidmw.fPmax = pmax; // the stats' max over the proposers (float, as before)
    if (nOpen) ps.uFlags |= SIDM_FLAG_PROPOSER;
    else ps.uFlags &= ~SIDM_FLAG_PROPOSER;
    pkd->sidmw.dueOpen[j] = uint16_t(nOpen);
}

static void sidmKeyMin(PKD pkd, void* dst, const void* src) {
    auto P1 = pkd->particles[static_cast<PARTICLE*>(dst)];
    auto P2 = pkd->particles[static_cast<const PARTICLE*>(src)];
    const uint64_t k = P2.sidm().uKey;
    if (k < P1.sidm().uKey) {
        P1.sidm().uKey = k;
        pkd->sidmw.mark(sidmLocalIndex(pkd, dst));
    }
}
/* Round 1 also carries the fDtSIDM hints (sidmHintNeighbours): cached copies start at HUGE_VALF */
static void sidmKeyDtMin(PKD pkd, void* dst, const void* src) {
    sidmKeyMin(pkd, dst, src);
    auto P1 = pkd->particles[static_cast<PARTICLE*>(dst)];
    auto P2 = pkd->particles[static_cast<const PARTICLE*>(src)];
    P1.sidm().fDtSIDM = std::min(P1.sidm().fDtSIDM, P2.sidm().fDtSIDM);
}
static void sidmInitRound1(PKD pkd, void* pIn) {
    auto p = pkd->particles[static_cast<PARTICLE*>(pIn)];
    p.sidm().uKey = SIDM_NO_KEY;
    p.sidm().fDtSIDM = HUGE_VALF;
}
/*
** With per-particle SIDM steps (bElapsed) a particle's fDtSIDM dates from its last evaluation, which
** can be several of its gravity steps ago: a particle on a long step that falls into a dense core
** keeps a far too long fDtSIDM, both for its gravity rung and for its thinning. A particle that
** has just been evaluated passes its fresh value to its neighbours: fDtSIDM_Q <= 2 fDtSIDM_P (the
** factor 2 leaves the scatter of the density estimates between neighbours alone).
*/
/* Only neighbours that are not active this sub-step take hints: an active one sets its own fresh fDtSIDM in
** this pass (an assignment), and a hint from another thread can be combined into it before or after that
** assignment, so the result would depend on timing (runs not reproducible). */
static void sidmHintNeighbours(PKD pkd, const sidmParams& S, particleStore::ParticleReference& P, int nSmooth, NN* nnList) {
    if (!S.bElapsed) return;
    const float fHint = 2.0f * P.sidm().fDtSIDM;
    for (int i = 0; i < nSmooth; ++i) {
        auto Q = pkd->particles[nnList[i].pPart];
        if (!Q.is_dark() || sidmActive(Q)) continue;
        auto& qs = Q.sidm();
        if (fHint < qs.fDtSIDM) qs.fDtSIDM = fHint;
    }
}

static_assert(sizeof(SIDMFIELDS) == 24, "modules/PKDGRAV.py reads SIDMFIELDS as 6 x 4 bytes");

/*
** SMX_SIDM_PROPOSE_GATHER resets the sub-step state and makes the first proposal of every active particle
** (sidm/sidm_knn.cxx); SMX_SIDM_PROPOSE (stock kNN) handles those not done (nSIDMNeighbors > nSmooth only).
** Both keep the kNN radius as the gather radius of the later rounds (sidm/sidm_work.h) and set fDtSIDM.
*/
/* The resets of the passes visit the marked blocks only (sidm/sidm_work.h): no other particle holds
** sub-step state. They write a particle only where a value changes. */
static void sidmResetSubStep(PKD pkd) {
    pkd->sidmw.fPmax = 0.0f;
    pkd->sidmw.for_marked(pkd->Local(), [pkd](int32_t i) {
        auto p = pkd->particles[i];
        auto& s = p.sidm();
        if (s.uKey != SIDM_NO_KEY) s.uKey = SIDM_NO_KEY;
        if (s.uLastKey != 0) s.uLastKey = 0;
        const uint32_t f = s.uFlags & (SIDM_FLAG_DUE | SIDM_KEEP);
        if (f != s.uFlags) s.uFlags = f;
    });
}
void SmoothHelperSIDMProposeGather::init(void* pIn) {
    sidmInitRound1(pkd, pIn);
}
void SmoothHelperSIDMProposeGather::combine(void* dst, const void* src, const void* key) {
    sidmKeyDtMin(pkd, dst, src);
}
void SmoothHelperSIDMProposeGather::initialize_local() {
    sidmResetSubStep(pkd);
}

void SmoothHelperSIDMPropose::init(void* pIn) {
    sidmInitRound1(pkd, pIn);
}
void SmoothHelperSIDMPropose::combine(void* dst, const void* src, const void* key) {
    sidmKeyDtMin(pkd, dst, src);
}
void SmoothHelperSIDMPropose::initialize_local() {
} // runs after SMX_SIDM_PROPOSE_GATHER, which reset the sub-step

void sidmPropose(particleStore::ParticleReference& P, float fBall, int nSmooth, NN* nnList, SMF* smf) {
    PKD pkd = smf->pkd;
    const sidmParams& S = smf->sidm;
    float fRho, fSigV;
    sidmDensitySigma(pkd, P, fBall, nSmooth, nnList, fRho, fSigV);
    pkd->sidmw.dueBall[sidmSlot(pkd, P)] = fBall;
    auto& ps = P.sidm();
    ps.fDtSIDM = sidmDtSIDM(S, fRho, fSigV);
    sidmCandidates(pkd, S, P, fBall, nSmooth, nnList, true);
    sidmHintNeighbours(pkd, S, P, nSmooth, nnList);
    ps.uFlags |= SIDM_FLAG_DONE;
}

/*
** SMX_SIDM_REPROPOSE: later rounds (gather within the kNN radius of round 1; only particles that proposed last round)
*/
void SmoothHelperSIDMRepropose::init(void* pIn) {
    auto p = pkd->particles[static_cast<PARTICLE*>(pIn)];
    p.sidm().uKey = SIDM_NO_KEY;
}
void SmoothHelperSIDMRepropose::combine(void* dst, const void* src, const void* key) {
    sidmKeyMin(pkd, dst, src);
}
void SmoothHelperSIDMRepropose::initialize_local() {
    pkd->sidmw.for_marked(pkd->Local(), [this](int32_t i) {
        auto p = pkd->particles[i];
        if (p.sidm().uKey != SIDM_NO_KEY) p.sidm().uKey = SIDM_NO_KEY;
    });
}
void sidmRepropose(particleStore::ParticleReference& P, float fBall, int nSmooth, NN* nnList, SMF* smf) {
    sidmCandidates(smf->pkd, smf->sidm, P, fBall, nSmooth, nnList, false);
}

/*
** SMX_SIDM_SCATTER
*/
void SmoothHelperSIDMScatter::init(void* pIn) {
    auto p = pkd->particles[static_cast<PARTICLE*>(pIn)];
    p.sidm().uFlags &= ~SIDM_FLAG_SCATTERED;
}
void SmoothHelperSIDMScatter::combine(void* dst, const void* src, const void* key) {
    auto P1 = pkd->particles[static_cast<PARTICLE*>(dst)];
    auto P2 = pkd->particles[static_cast<const PARTICLE*>(src)];
    if (P2.sidm().uFlags & SIDM_FLAG_SCATTERED) {
        P1.velocity() = P2.velocity();
        P1.sidm().uFlags = (P1.sidm().uFlags & ~SIDM_NSCATTER_MASK) | (P2.sidm().uFlags & SIDM_NSCATTER_MASK); // its count
        P1.sidm().uLastKey = P2.sidm().uLastKey;
        pkd->sidmw.mark(sidmLocalIndex(pkd, dst)); // marked already (it held the key); kept for safety
    }
}
void SmoothHelperSIDMScatter::initialize_local() {
    pkd->sidmw.for_marked(pkd->Local(), [this](int32_t i) {
        auto p = pkd->particles[i];
        if (p.sidm().uFlags & SIDM_FLAG_SCATTERED) p.sidm().uFlags &= ~SIDM_FLAG_SCATTERED;
    });
}

void sidmScatter(particleStore::ParticleReference& P, float fBall, int nSmooth, NN* nnList, SMF* smf) {
    PKD pkd = smf->pkd;
    const sidmParams& S = smf->sidm;
    auto& ps = P.sidm();
    if (ps.uKey == SIDM_NO_KEY || !(ps.uFlags & SIDM_FLAG_PROPOSER)) return;
    const uint64_t idP = P.order();
    for (int i = 0; i < nSmooth; ++i) {
        auto Q = pkd->particles[nnList[i].pPart];
        if (!Q.is_dark()) continue;
        const uint64_t idQ = Q.order();
        if (idQ == idP) continue;
        const uint64_t k = sidmPairKey(S, idP, idQ);
        if (k != ps.uKey) continue;
        auto& qs = Q.sidm();
        if (qs.uKey != k) return; // Q has a smaller open key: wait for a later round
        /* Elastic, isotropic scattering in the centre-of-mass frame (double precision). */
        const double mi = P.mass(), mj = Q.mass(), M = mi + mj;
        /* Scatter the synchronised velocities and apply the change to the stored ones */
        const TinyVector<double, 3> vi = sidmVel(S, P), vj = sidmVel(S, Q);
        const TinyVector<double, 3> si = vi - TinyVector<double, 3>(P.velocity()), sj = vj - TinyVector<double, 3>(Q.velocity());
        const TinyVector<double, 3> vcm = (mi * vi + mj * vj) / M;
        const TinyVector<double, 3> dv = vi - vj;
        const double vrel = sqrt(dot(dv, dv));
        const double cth = 2.0 * sidmUniform(sidmHash(S.uSeed, S.uStep, idP, idQ, SIDM_STREAM_COSTH)) - 1.0;
        const double phi = 2.0 * M_PI * sidmUniform(sidmHash(S.uSeed, S.uStep, idP, idQ, SIDM_STREAM_PHI));
        const double sth = sqrt(std::max(0.0, 1.0 - cth * cth));
        const TinyVector<double, 3> e(sth * cos(phi), sth * sin(phi), cth);
        P.velocity() = vcm + (mj / M) * vrel * e - si;
        Q.velocity() = vcm - (mi / M) * vrel * e - sj;
        ps.uFlags = sidmAddScatter(ps.uFlags);
        qs.uFlags = sidmAddScatter(qs.uFlags);
        pkd->sidmw.nScatterSum += 2; // the counts summed by ServiceSIDMStats
        ps.uLastKey = k;
        qs.uLastKey = k;
        qs.uFlags |= SIDM_FLAG_SCATTERED;
        return;
    }
}
