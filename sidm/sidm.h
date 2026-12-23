/*  This file is part of PKDGRAV3 (http://www.pkdgrav.org/).
 *  Self-interacting dark matter (SIDM): Monte Carlo elastic scattering.
 *
 *  PKDGRAV3 is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 */
#ifndef SIDM_SIDM_H
#define SIDM_SIDM_H

#include <cstdint>
#include <cmath>
#include "pkd.h"
#include "smooth/smoothfcn.h"

/*
** Kernel convention (same as SMX_DENSITY): fBall is the distance to the
** nSIDMNeighbors-th neighbour and is the support radius 2h of the M4 cubic spline,
**   W(r,h) = 1/(pi h^3) * { 1 - 1.5 q^2 + 0.75 q^3   (q < 1)
**                           0.25 (2-q)^3           (1 <= q < 2) },  q = r/h.
**
** Scattering scheme (one sub-step, active dark-matter particles only). The candidate pairs of the
** sub-step are executed in increasing order of a random 64-bit pair key, as a serial code that
** processed pairs one at a time would do, but in parallel rounds:
**
**  SMX_SIDM_PROPOSE_GATHER, then SMX_SIDM_PROPOSE (round 1; combiner cache on the neighbours):
**    the gather pass resets the sub-step state, gathers the dark particles within 1.2 x ball() (SIDM_FLAG_BALL), 1.2 x
**    the particle's previous kNN ball and, when at least nSIDMNeighbors are found, keeps the nearest
**    nSIDMNeighbors: the same neighbour list and ball as the kNN search, much cheaper. The kNN pass
**    handles the active particles left over (first step, or the gather found too few).
**    Both
**    stores ball() = fBall, density(), sidm().fSigV and sidm().fDtSIDM for the active particle i,
**    then for every neighbour j evaluates, from i's side,
**        P_ij = 1/2 m_j (sigma(v)/m) v W(r_ij, h_i) dt_i      (physical v, physical W, dt_i of i's rung)
**    The pair is evaluated again from j's side when j is active, hence the 1/2.
**    A draw u_ij = U(seed, step, id_i, id_j) < P_ij makes (i->j) a candidate with key
**    K_ij = K(seed, step, id_i, id_j). A candidate is still open while K_ij > uLastKey of both
**    particles (uLastKey: key of the particle's last scatter in this sub-step). Every particle keeps
**    the minimum open key it takes part in (combine = min).
**  SMX_SIDM_SCATTER (gather within ball()):
**    an active i whose key K is its own proposal (i->j) and for which j holds the same key scatters
**    with j: isotropic in the CM frame, in double precision,
**        v_i' = v_cm + m_j/(m_i+m_j) |v_ij| e,   v_j' = v_cm - m_i/(m_i+m_j) |v_ij| e,
**    and sets uLastKey = K on both. Only the proposer applies the scatter.
**  SMX_SIDM_REPROPOSE (rounds 2, 3, ...; gather within ball(); only particles that proposed):
**    recomputes the open candidates with the current velocities, then SMX_SIDM_SCATTER again,
**    until no particle holds an open key. Each round executes at least the globally smallest open
**    key, and in practice nearly all of them, so few rounds are needed when P_ij << 1.
**
** Random numbers are counter-based (hash of seed, step, ordered particle ids, stream), so they do
** not depend on the number of ranks or threads. Requires particle ids (bMemUnordered = false).
*/

void sidmDensity(particleStore::ParticleReference& p, float fBall, int nSmooth, NN* nnList, SMF* smf);
using SmoothHelperSIDMDensity = SmoothHelperAsymmetric;

void sidmPropose(particleStore::ParticleReference& p, float fBall, int nSmooth, NN* nnList, SMF* smf);
class SmoothHelperSIDMPropose : public SmoothHelper {
    virtual void init(void* pIn) override final;
    virtual void combine(void* dst, const void* src, const void* key) override final;
    virtual void initialize_local() override final;

  public:
    explicit SmoothHelperSIDMPropose(pkdContext* pkd) : SmoothHelper(pkd, true) {}
};

/* Resets the sub-step state of all particles, so it is the first pass of a sub-step */
class SmoothHelperSIDMProposeGather : public SmoothHelper {
    virtual void init(void* pIn) override final;
    virtual void combine(void* dst, const void* src, const void* key) override final;
    virtual void initialize_local() override final;

  public:
    explicit SmoothHelperSIDMProposeGather(pkdContext* pkd) : SmoothHelper(pkd, true) {}
};

void sidmRepropose(particleStore::ParticleReference& p, float fBall, int nSmooth, NN* nnList, SMF* smf);
class SmoothHelperSIDMRepropose : public SmoothHelper {
    virtual void init(void* pIn) override final;
    virtual void combine(void* dst, const void* src, const void* key) override final;
    virtual void initialize_local() override final;

  public:
    explicit SmoothHelperSIDMRepropose(pkdContext* pkd) : SmoothHelper(pkd, true) {}
};

void sidmScatter(particleStore::ParticleReference& p, float fBall, int nSmooth, NN* nnList, SMF* smf);
class SmoothHelperSIDMScatter : public SmoothHelper {
    virtual void init(void* pIn) override final;
    virtual void combine(void* dst, const void* src, const void* key) override final;
    virtual void initialize_local() override final;

  public:
    explicit SmoothHelperSIDMScatter(pkdContext* pkd) : SmoothHelper(pkd, true) {}
};

constexpr uint64_t SIDM_NO_KEY = UINT64_MAX;
constexpr uint32_t SIDM_FLAG_SCATTERED = 1u; // set on a cached copy whose velocity was changed by SMX_SIDM_SCATTER
constexpr uint32_t SIDM_FLAG_PROPOSER = 2u;  // the particle proposed at least one open candidate this round
constexpr uint32_t SIDM_FLAG_DONE = 4u;      // the particle made its first proposal of this sub-step
constexpr uint32_t SIDM_FLAG_DUE = 8u;       // the particle's SIDM step ends at this sub-step (set by ServiceSIDMStats PREPARE)
constexpr int SIDM_RUNG_SHIFT = 4;           // uFlags bits 4..9: gravity rung at the particle's last SIDM evaluation
constexpr uint32_t SIDM_RUNG_MASK = 63u << SIDM_RUNG_SHIFT;
constexpr uint32_t SIDM_FLAG_BALL = 1u << 10; // ball() holds the kernel ball of the last SIDM step: gather within margin x ball()
constexpr int SIDM_NOPEN_SHIFT = 16;          // uFlags bits 16..31: open candidates this particle proposed (minus the one it executed)
constexpr float SIDM_GATHER_MARGIN = 1.2f;    // gather radius / last kNN ball (1.2^3 = 1.7 x nSIDMNeighbors gathered)
/* Gather radius of a particle's next SIDM step (0: none, use kNN) */
template <typename P>
static inline float sidmGatherBall(const P& p) {
    return (p.sidm().uFlags & SIDM_FLAG_BALL) ? SIDM_GATHER_MARGIN * p.ball() : 0.0f;
}
/* A particle takes an SIDM step at this sub-step (see MSR::SIDMScatter) */
template <typename P>
static inline bool sidmActive(const P& p) {
    return p.is_dark() && (p.sidm().uFlags & SIDM_FLAG_DUE);
}

static inline uint32_t sidmNOpen(uint32_t uFlags) {
    return uFlags >> SIDM_NOPEN_SHIFT;
}
static inline uint32_t sidmSetNOpen(uint32_t uFlags, uint32_t n) {
    return (uFlags & ((1u << SIDM_NOPEN_SHIFT) - 1)) | (n << SIDM_NOPEN_SHIFT);
}

/* Cubic spline M4 kernel W(r,h), normalised in 3D; r2 = r^2, ih = 1/h. */
static inline double sidmKernelW(double r2, double ih) {
    const double q2 = r2 * ih * ih;
    double w;
    if (q2 < 1.0) {
        const double q = sqrt(q2);
        w = 1.0 - 1.5 * q2 + 0.75 * q2 * q;
    }
    else if (q2 < 4.0) {
        const double t = 2.0 - sqrt(q2);
        w = 0.25 * t * t * t;
    }
    else w = 0.0;
    return w * M_1_PI * ih * ih * ih;
}

/* splitmix64 finaliser: a bijective 64-bit mixer */
static inline uint64_t sidmMix(uint64_t z) {
    z += 0x9e3779b97f4a7c15ULL;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}
/* Counter-based hash of (seed, step, ordered pair, stream). */
static inline uint64_t sidmHash(uint64_t seed, uint64_t step, uint64_t idA, uint64_t idB, uint64_t stream) {
    uint64_t h = sidmMix(seed ^ 0x5349444d5f534545ULL);
    h = sidmMix(h ^ step);
    h = sidmMix(h ^ idA);
    h = sidmMix(h ^ (idB * 0xd1b54a32d192ed03ULL));
    return sidmMix(h ^ stream);
}
static inline double sidmUniform(uint64_t h) {
    return (h >> 11) * 0x1.0p-53;
} /* [0,1) */
enum : uint64_t { SIDM_STREAM_ACCEPT = 1, SIDM_STREAM_KEY = 2, SIDM_STREAM_COSTH = 3, SIDM_STREAM_PHI = 4, SIDM_STREAM_THIN = 5 };
static inline uint64_t sidmPairKey(const sidmParams& s, uint64_t idA, uint64_t idB) {
    uint64_t k = sidmHash(s.uSeed, s.uStep, idA, idB, SIDM_STREAM_KEY);
    return k == SIDM_NO_KEY ? k - 1 : k;
}

/* Cross-section per unit mass (code units) at physical relative speed v (code units). */
static inline double sidmSigma(const sidmParams& s, double v) {
    if (s.dWKms <= 0.0) return s.dSigmaCode;
    const double x = v * s.dKmPerSec / s.dWKms;
    const double d = 1.0 + x * x;
    return s.dSigmaCode / (d * d);
}

/* e^b E1(b), b > 0: series for b < 1, Lentz continued fraction 1/(b+1- 1/(b+3- 4/(b+5- ...))) otherwise. */
static inline double sidmExpE1(double b) {
    if (b < 1.0) {
        double t = 1.0, s = 0.0;
        for (int k = 1; k < 40; ++k) {
            t *= -b / k;
            s += t / k;
        }
        return exp(b) * (-0.57721566490153286 - log(b) - s);
    }
    double B = b + 1.0, C = 1e300, D = 1.0 / B, h = D;
    for (int i = 1; i < 300; ++i) {
        const double a = -double(i) * i;
        B += 2.0;
        D = 1.0 / (a * D + B);
        C = B + a / C;
        const double del = C * D;
        h *= del;
        if (fabs(del - 1.0) < 1e-15) break;
    }
    return h;
}

/*
** <sigma(v) v> over the relative speeds of two Maxwellian particles of 1D dispersion sig1D (physical, code
** units): v is Maxwellian with dispersion s = sqrt(2) sig1D. With b = w^2 / (2 s^2),
**   <sigma v> = (sigma/m)_0 s sqrt(2/pi) 2 b^2 [(1 + b) e^b E1(b) - 1]
** (-> (sigma/m)_0 <v> = (sigma/m)_0 4 sig1D / sqrt(pi) for w -> infinity). Used for the SIDM time step:
** sigma(<v>) <v> underestimates it when w < <v> (by 1.6x at w = sig1D, 4x at w = 0.3 sig1D).
*/
static inline double sidmMeanSigmaV(const sidmParams& s, double sig1D) {
    const double vmean = 4.0 / sqrt(M_PI) * sig1D;
    if (s.dWKms <= 0.0) return s.dSigmaCode * vmean;
    if (sig1D <= 0.0) return 0.0;
    const double w = s.dWKms / s.dKmPerSec, sr = M_SQRT2 * sig1D;
    const double b = w * w / (2.0 * sr * sr);
    const double ib = 1.0 / b;
    const double H = b > 1e3 ? ib * ib * (1.0 - ib * (4.0 - ib * (18.0 - 96.0 * ib))) : (1.0 + b) * sidmExpE1(b) - 1.0;
    return s.dSigmaCode * sr * sqrt(2.0 / M_PI) * 2.0 * b * b * H;
}

#endif
