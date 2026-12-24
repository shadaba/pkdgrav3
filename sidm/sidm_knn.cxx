/*  This file is part of PKDGRAV3 (http://www.pkdgrav.org/).
 *  Self-interacting dark matter (SIDM): first proposal of a sub-step, by kNN over its active particles.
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
#include <vector>
#include "smooth/smooth.h"
#include "sidm/sidm.h"
#include "sidm/sidm_knn.h"

using blitz::TinyVector;

/*
** SMX_SIDM_PROPOSE_GATHER: every active particle of the sub-step (pkd->sidmw.due, sidm/sidm_work.h) finds its
** nSIDMNeighbors nearest dark particles and makes its first proposal (sidmPropose).
**
** This is smSmooth's kNN search (smSmoothSingle and pqSearch, smooth/smooth.cxx): one priority queue carried from
** one particle to the next, which in bucket order is already close to the next particle's list. Two changes:
**  - a local particle in the queue is flagged with SIDM_FLAG_INQ in its SIDM flags, not by clearing pkdgrav3's
**    "marked" flag. smSmooth first sets "marked" on every local particle, which at 2048^3 on 3 nodes (~46M
**    particles per thread) would cost more than the pass itself at most sub-steps. The flag is set only while
**    a particle is in the queue (remote particles use the hash of remote queue entries, as in pqSearch);
**  - only dark particles are neighbours, as in the later rounds (bGatherDark).
** With dark matter only, the neighbour lists, their order and so the results are those of smSmooth's kNN.
** It replaces a gather of all particles within 1.2 x the last ball per bucket (sidm_node.cxx, removed), which cost
** about twice as much per active particle (Test 5, 128^3, swarm).
*/

// smooth/smooth.cxx: hash of the remote particles in a priority queue
void smHashAdd(SMX smx, void* p);
void smHashDel(SMX smx, void* p);
int smHashPresent(SMX smx, void* p);

namespace {
auto getCellKnn(PKD pkd, int iCell, int id) {
    return (id == pkd->Self()) ? pkd->tree[iCell] : pkd->tree[pkd->mdl->Fetch<KDN>(CID_CELL, iCell, id)];
}

/* pqSearch with the queue flag of a local particle in its SIDM flags, dark particles only */
PQ* sidmSearch(SMX smx, PQ* pq, TinyVector<double, 3> r) {
    PKD pkd = smx->pkd;
    auto mdl = pkd->mdl;
    const int idSelf = pkd->Self();
    struct smContext::stStack* S = smx->ST;
    int iCell, id;
    int sp = 0;
    double fDist2;
    TinyVector<double, 3> dr;

    auto kdn = getCellKnn(pkd, pkd->iTopTree[ROOT], id = idSelf);
    while (1) {
        while (kdn->is_cell()) {
            auto [iLower, idLower, iUpper, idUpper] = kdn->get_child_cells(id);
            kdn = getCellKnn(pkd, iLower, idLower);
            auto min1 = kdn->bound().mindist(r);
            kdn = getCellKnn(pkd, iUpper, idUpper);
            auto min2 = kdn->bound().mindist(r);
            if (min1 < min2) {
                if (min1 > pq->fDist2) goto NoIntersect;
                S[sp].id = idUpper;
                S[sp].iCell = iUpper;
                S[sp].min = min2;
                ++sp;
                id = idLower;
                iCell = iLower;
                kdn = getCellKnn(pkd, iCell, id);
            }
            else {
                if (min2 > pq->fDist2) goto NoIntersect;
                S[sp].id = idLower;
                S[sp].iCell = iLower;
                S[sp].min = min1;
                ++sp;
                id = idUpper;
                iCell = iUpper;
            }
        }
        /* Now at a bucket */
        if (id == idSelf) {
            for (auto pj = kdn->lower(); pj <= kdn->upper(); ++pj) {
                auto p = pkd->particles[pj];
                if (!p.is_dark()) continue;
                dr = r - p.position();
                fDist2 = dot(dr, dr);
                if (fDist2 <= pq->fDist2) {
                    auto& s = p.sidm();
                    if (s.uFlags & SIDM_FLAG_INQ) continue; // already in the queue
                    if (pq->iPid == idSelf) {
                        if (pq->pPart != smx->pSentinel) pkd->particles[pq->iIndex].sidm().uFlags &= ~SIDM_FLAG_INQ;
                    }
                    else {
                        smHashDel(smx, pq->pPart);
                        mdl->Release(CID_PARTICLE, pq->pPart);
                        pq->iPid = idSelf;
                    }
                    pq->pPart = &p;
                    pq->fDist2 = fDist2;
                    pq->dr = dr;
                    pq->iIndex = pj;
                    s.uFlags |= SIDM_FLAG_INQ;
                    PQ_REPLACE(pq);
                }
            }
        }
        else {
            for (auto pj = kdn->lower(); pj <= kdn->upper(); ++pj) {
                auto p = pkd->particles[mdl->Fetch<PARTICLE>(CID_PARTICLE, pj, id)];
                if (!p.is_dark()) continue;
                if (smHashPresent(smx, &p)) continue;
                dr = r - p.position();
                fDist2 = dot(dr, dr);
                if (fDist2 <= pq->fDist2) {
                    if (pq->iPid == idSelf) {
                        if (pq->pPart != smx->pSentinel) pkd->particles[pq->iIndex].sidm().uFlags &= ~SIDM_FLAG_INQ;
                    }
                    else {
                        smHashDel(smx, pq->pPart);
                        mdl->Release(CID_PARTICLE, pq->pPart);
                    }
                    auto q = pkd->particles[mdl->Acquire<PARTICLE>(CID_PARTICLE, pj, id)];
                    pq->pPart = &q;
                    pq->fDist2 = fDist2;
                    pq->dr = dr;
                    pq->iIndex = pj;
                    pq->iPid = id;
                    smHashAdd(smx, &q);
                    PQ_REPLACE(pq);
                }
            }
        }

    NoIntersect:
        if (sp) {
            --sp;
            if (S[sp].min > pq->fDist2) goto NoIntersect;
            id = S[sp].id;
            iCell = S[sp].iCell;
            kdn = getCellKnn(pkd, iCell, id);
        }
        else return pq;
    }
}
} // namespace

uint64_t sidmProposeKnn(SMX smx, SMF* smf) {
    PKD pkd = smx->pkd;
    const int k = smf->sidm.nNeighbors;
    // The hash of remote queue entries holds smx->nSmooth (nSmooth, default 64): with more neighbours, leave every
    // active particle to the kNN pass (SMX_SIDM_PROPOSE, which sizes its own).
    if (k > smx->nSmooth) return 0;

    /* The queue, loaded with the sentinel (smSmoothInitialize) */
    std::vector<PQ> Q(k);
    PQ* q = Q.data();
    PQ_INIT(q, k);
    auto sentinel = pkd->particles[smx->pSentinel];
    for (int i = 0; i < k; ++i) {
        q[i].pPart = smx->pSentinel;
        q[i].iIndex = pkd->Local();
        q[i].iPid = pkd->Self();
        q[i].dr = sentinel.position();
        q[i].fDist2 = dot(q[i].dr, q[i].dr);
    }
    TinyVector<double, 3> rLast(0.0);

    uint64_t nSmoothed = 0;
    auto& W = pkd->sidmw;
    for (int32_t j = 0; j < int32_t(W.due.size()); ++j) {
        auto p = pkd->particles[W.due[j]];
        W.iSlot = j;
        /* smSmoothSingle: move the queue to this particle and search */
        auto p_r = p.position();
        if (smx->bPeriodic) {
            for (int j = 0; j < 3; ++j) {
                if (p_r[j] > rLast[j] + 0.5 * pkd->fPeriod[j]) rLast[j] += pkd->fPeriod[j];
                else if (p_r[j] < rLast[j] - 0.5 * pkd->fPeriod[j]) rLast[j] -= pkd->fPeriod[j];
            }
        }
        for (int j = 0; j < k; ++j) {
            q[j].dr += p_r - rLast;
            q[j].fDist2 = dot(q[j].dr, q[j].dr);
        }
        TinyVector<double, 3> r = p_r;
        rLast = p_r;
        PQ* pq;
        PQ_BUILD(q, k, pq);
        pq = sidmSearch(smx, pq, r);
        if (smx->bPeriodic) {
            double fBall = sqrt(pq->fDist2);
            TinyVector<int, 3> iStart = floor((p_r - fBall) / pkd->fPeriod + 0.5);
            TinyVector<int, 3> iEnd = floor((p_r + fBall) / pkd->fPeriod + 0.5);
            for (int ix = iStart[0]; ix <= iEnd[0]; ++ix) {
                r[0] = p_r[0] - ix * pkd->fPeriod[0];
                for (int iy = iStart[1]; iy <= iEnd[1]; ++iy) {
                    r[1] = p_r[1] - iy * pkd->fPeriod[1];
                    for (int iz = iStart[2]; iz <= iEnd[2]; ++iz) {
                        r[2] = p_r[2] - iz * pkd->fPeriod[2];
                        if (ix || iy || iz) pq = sidmSearch(smx, pq, r);
                    }
                }
            }
        }
        const double fBall = sqrt(pq->fDist2);
        sidmPropose(p, fBall, k, q, smf);
        pkd->mdl->CacheCheck();
        ++nSmoothed;
    }
    W.iSlot = -1;

    /* smSmoothFinish: release the remote entries, clear the flag of the local ones */
    for (int i = 0; i < k; ++i) {
        if (q[i].iPid == pkd->Self()) {
            if (q[i].pPart != smx->pSentinel) pkd->particles[q[i].iIndex].sidm().uFlags &= ~SIDM_FLAG_INQ;
        }
        else {
            smHashDel(smx, q[i].pPart);
            pkd->mdl->Release(CID_PARTICLE, q[i].pPart);
        }
    }
    return nSmoothed;
}
