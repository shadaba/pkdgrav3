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
#include <cmath>
#include <algorithm>
#include "sidm/sidm.h"

using blitz::TinyVector;

/* Kernel density and 1D velocity dispersion of particle P from its neighbour list. */
static void sidmDensitySigma(PKD pkd, particleStore::ParticleReference& P, float fBall, int nSmooth, NN* nnList) {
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
    P.set_ball(fBall);
    P.set_density(rho);
    double sig2 = 0.0;
    if (rho > 0.0) {
        TinyVector<double, 3> vmean = vsum / rho;
        sig2 = v2sum / rho - dot(vmean, vmean);
        if (sig2 < 0.0) sig2 = 0.0;
    }
    P.sidm().fSigV = sqrt(sig2 / 3.0);
}

void sidmDensity(particleStore::ParticleReference& P, float fBall, int nSmooth, NN* nnList, SMF* smf) {
    sidmDensitySigma(smf->pkd, P, fBall, nSmooth, nnList);
}

/*
** Candidate search shared by SMX_SIDM_PROPOSE and SMX_SIDM_REPROPOSE: evaluate the pairs (P->Q) of
** the neighbour list, and record the smallest open candidate key on P and on each Q.
*/
static void sidmCandidates(PKD pkd, const sidmParams& S, particleStore::ParticleReference& P, float fBall, int nSmooth, NN* nnList, bool bCountDraws) {
    auto& ps = P.sidm();
    const double dt = S.dDelta / double(uint64_t(1) << P.rung());
    const double ih = 2.0 / fBall;
    const uint64_t idP = P.order();
    const TinyVector<double, 3> vP = P.velocity();
    double pmax = ps.fPmax;
    uint64_t best = ps.uKey;
    uint32_t nOpen = 0;
    for (int i = 0; i < nSmooth; ++i) {
        auto Q = pkd->particles[nnList[i].pPart];
        if (!Q.is_dark()) continue;
        const uint64_t idQ = Q.order();
        if (idQ == idP) continue;
        const double w = sidmKernelW(nnList[i].fDist2, ih);
        if (w <= 0.0) continue;
        const TinyVector<double, 3> dv = vP - TinyVector<double, 3>(Q.velocity());
        const double v = sqrt(dot(dv, dv)) * S.dVelFac;
        const double prob = 0.5 * Q.mass() * sidmSigma(S, v) * v * w * S.dRhoFac * dt;
        if (prob > pmax) pmax = prob;
        if (sidmUniform(sidmHash(S.uSeed, S.uStep, idP, idQ, SIDM_STREAM_ACCEPT)) >= prob) continue;
        if (bCountDraws) ++ps.nPropose;
        const uint64_t k = sidmPairKey(S, idP, idQ);
        auto& qs = Q.sidm();
        if (k <= ps.uLastKey || k <= qs.uLastKey) continue; // executed, or ordered before a scatter already done
        ++nOpen;
        if (k < best) best = k;
        if (k < qs.uKey) qs.uKey = k;
    }
    ps.uKey = best;
    ps.fPmax = pmax;
    if (nOpen) ps.uFlags |= SIDM_FLAG_PROPOSER;
    else ps.uFlags &= ~SIDM_FLAG_PROPOSER;
    ps.uFlags = sidmSetNOpen(ps.uFlags, nOpen);
}

static void sidmKeyMin(PKD pkd, void* dst, const void* src) {
    auto P1 = pkd->particles[static_cast<PARTICLE*>(dst)];
    auto P2 = pkd->particles[static_cast<const PARTICLE*>(src)];
    P1.sidm().uKey = std::min(P1.sidm().uKey, P2.sidm().uKey);
}

static_assert(sizeof(SIDMFIELDS) == 48, "modules/PKDGRAV.py reads SIDMFIELDS as 12 x 4 bytes");

/*
** SMX_SIDM_PROPOSE_GATHER resets the sub-step state; SMX_SIDM_PROPOSE (kNN) then handles the
** active particles that were not done. Both set ball, density, fSigV, fDtSIDM and fBallNext.
*/
static void sidmResetSubStep(PKD pkd) {
    for (auto& p : pkd->particles) {
        auto& s = p.sidm();
        s.uKey = SIDM_NO_KEY;
        s.uLastKey = 0;
        s.uFlags = 0;
        if (p.is_active()) s.fPmax = 0.0f;
    }
}
void SmoothHelperSIDMProposeGather::init(void* pIn) {
    auto p = pkd->particles[static_cast<PARTICLE*>(pIn)];
    p.sidm().uKey = SIDM_NO_KEY;
}
void SmoothHelperSIDMProposeGather::combine(void* dst, const void* src, const void* key) {
    sidmKeyMin(pkd, dst, src);
}
void SmoothHelperSIDMProposeGather::initialize_local() {
    sidmResetSubStep(pkd);
}

void SmoothHelperSIDMPropose::init(void* pIn) {
    auto p = pkd->particles[static_cast<PARTICLE*>(pIn)];
    p.sidm().uKey = SIDM_NO_KEY;
}
void SmoothHelperSIDMPropose::combine(void* dst, const void* src, const void* key) {
    sidmKeyMin(pkd, dst, src);
}
void SmoothHelperSIDMPropose::initialize_local() {} // runs after SMX_SIDM_PROPOSE_GATHER, which reset the sub-step

void sidmPropose(particleStore::ParticleReference& P, float fBall, int nSmooth, NN* nnList, SMF* smf) {
    PKD pkd = smf->pkd;
    const sidmParams& S = smf->sidm;
    sidmDensitySigma(pkd, P, fBall, nSmooth, nnList);
    auto& ps = P.sidm();
    /* SIDM time step: kappa / (rho_phys sigma(<v>)/m <v>), <v> = mean pair speed of a Maxwellian = 4/sqrt(pi) sigma_1D */
    const double vchar = 4.0 / sqrt(M_PI) * ps.fSigV * S.dVelFac;
    const double rate = P.density() * S.dRhoFac * sidmSigma(S, vchar) * vchar;
    ps.fDtSIDM = rate > 0.0 ? S.dKappa / rate : HUGE_VALF;
    sidmCandidates(pkd, S, P, fBall, nSmooth, nnList, true);
    ps.uFlags |= SIDM_FLAG_DONE;
    ps.fBallNext = SIDM_GATHER_MARGIN * fBall; // gather radius for the next SIDM step of this particle
}

/*
** SMX_SIDM_PROPOSE_GATHER: nnList holds all dark particles (self included) within the gather radius
** fBallNext. If it has at least nNeighbors of them, the nNeighbors nearest are exactly the kNN list,
** so the kernel (fBall = distance to the nNeighbors-th) is the one of SMX_SIDM_PROPOSE; otherwise
** the particle is left to the kNN pass. A kNN ball keeps the pair rate estimate unbiased:
** E[sum_j W(r_ij, r_k/2)] = n for Poisson points, which a ball tuned to the local density does not give.
*/
void sidmProposeGather(particleStore::ParticleReference& P, float fBallGather, int nSmooth, NN* nnList, SMF* smf) {
    const int k = smf->sidm.nNeighbors;
    if (nSmooth < k) return;
    auto byDist = [](const NN& a, const NN& b) { return a.fDist2 < b.fDist2; };
    std::nth_element(nnList, nnList + (k - 1), nnList + nSmooth, byDist);
    std::sort(nnList, nnList + k, byDist);
    sidmPropose(P, float(sqrt(nnList[k - 1].fDist2)), k, nnList, smf);
}

/*
** SMX_SIDM_REPROPOSE: later rounds (gather within ball; only particles that proposed last round)
*/
void SmoothHelperSIDMRepropose::init(void* pIn) {
    auto p = pkd->particles[static_cast<PARTICLE*>(pIn)];
    p.sidm().uKey = SIDM_NO_KEY;
}
void SmoothHelperSIDMRepropose::combine(void* dst, const void* src, const void* key) {
    sidmKeyMin(pkd, dst, src);
}
void SmoothHelperSIDMRepropose::initialize_local() {
    for (auto& p : pkd->particles) p.sidm().uKey = SIDM_NO_KEY;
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
        P1.sidm().nScatter = P2.sidm().nScatter;
        P1.sidm().uLastKey = P2.sidm().uLastKey;
    }
}
void SmoothHelperSIDMScatter::initialize_local() {
    for (auto& p : pkd->particles) p.sidm().uFlags &= ~SIDM_FLAG_SCATTERED;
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
        const TinyVector<double, 3> vi = P.velocity(), vj = Q.velocity();
        const TinyVector<double, 3> vcm = (mi * vi + mj * vj) / M;
        const TinyVector<double, 3> dv = vi - vj;
        const double vrel = sqrt(dot(dv, dv));
        const double cth = 2.0 * sidmUniform(sidmHash(S.uSeed, S.uStep, idP, idQ, SIDM_STREAM_COSTH)) - 1.0;
        const double phi = 2.0 * M_PI * sidmUniform(sidmHash(S.uSeed, S.uStep, idP, idQ, SIDM_STREAM_PHI));
        const double sth = sqrt(std::max(0.0, 1.0 - cth * cth));
        const TinyVector<double, 3> e(sth * cos(phi), sth * sin(phi), cth);
        P.velocity() = vcm + (mj / M) * vrel * e;
        Q.velocity() = vcm - (mi / M) * vrel * e;
        ++ps.nScatter;
        ++qs.nScatter;
        ps.uLastKey = k;
        qs.uLastKey = k;
        qs.uFlags |= SIDM_FLAG_SCATTERED;
        return;
    }
}
