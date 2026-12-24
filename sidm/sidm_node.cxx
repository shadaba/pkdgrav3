/*  This file is part of PKDGRAV3 (http://www.pkdgrav.org/).
 *  Self-interacting dark matter (SIDM): bucket-wise first proposal of a sub-step.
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
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <vector>
#include "smooth/smooth.h"
#include "sidm/sidm.h"
#include "sidm/sidm_node.h"

using blitz::TinyVector;

/*
** SMX_SIDM_PROPOSE_GATHER, one tree walk per bucket instead of one per particle.
**
** For every bucket with active dark particles that have a gather radius (SIDM_FLAG_BALL), collect
** once all dark particles within the bucket box grown by the largest gather radius. Each active
** particle then takes from that list the particles within its own gather radius and, if there are
** at least nSIDMNeighbors, its nSIDMNeighbors nearest: the kNN neighbour list. Distances are computed
** as in smGather, (r_i - image offset) - r_j, so the lists, and the results, are the same as with
** one gather per particle. Remote neighbours are acquired from the combiner cache only for the
** nSIDMNeighbors that are used. Particles with too few are left for the kNN pass.
*/
namespace {
struct Candidate {
    TinyVector<double, 3> r;   // position of the neighbour
    TinyVector<double, 3> off; // periodic image offset of the sink (r_i - off is the sink image)
    PARTICLE* p;               // local particle, nullptr when remote
    int iIndex, iPid;
};

auto getCellSIDM(PKD pkd, int iCell, int id) {
    return (id == pkd->Self()) ? pkd->tree[iCell] : pkd->tree[pkd->mdl->Fetch<KDN>(CID_CELL, iCell, id)];
}

/* All dark particles within the box |x - c| <= A (componentwise) around the image centre c */
void collect(SMX smx, const TinyVector<double, 3>& c, const TinyVector<double, 3>& A, const TinyVector<double, 3>& off, std::vector<Candidate>& list) {
    PKD pkd = smx->pkd;
    auto mdl = pkd->mdl;
    auto S = smx->ST;
    int sp = 0, id = pkd->Self(), iCell = pkd->iTopTree[ROOT];
    auto kdn = getCellSIDM(pkd, iCell, id);
    while (1) {
        auto bnd = kdn->bound();
        if (!any(abs(bnd.center() - c) - bnd.apothem() - A > 0.)) {
            if (kdn->is_cell()) {
                int idUpper, iUpper;
                std::tie(iCell, id, iUpper, idUpper) = kdn->get_child_cells(id);
                kdn = getCellSIDM(pkd, iCell, id);
                S[sp].id = idUpper;
                S[sp].iCell = iUpper;
                S[sp].min = 0.0;
                ++sp;
                continue;
            }
            for (auto pj = kdn->lower(); pj <= kdn->upper(); ++pj) {
                const bool bLocal = (id == pkd->Self());
                PARTICLE* pp;
                if (bLocal) {
                    auto ql = pkd->particles[pj];
                    pp = &ql;
                }
                else pp = mdl->Fetch<PARTICLE>(CID_PARTICLE, pj, id);
                auto q = pkd->particles[pp];
                if (!q.is_dark()) continue;
                const TinyVector<double, 3> r = q.position();
                if (all(abs(c - r) <= A)) list.push_back({r, off, bLocal ? pp : nullptr, int(pj), id});
            }
        }
        if (sp) {
            --sp;
            id = S[sp].id;
            iCell = S[sp].iCell;
            kdn = getCellSIDM(pkd, iCell, id);
        }
        else break;
    }
}
} // namespace

uint64_t sidmProposeNodes(SMX smx, SMF* smf) {
    // Test switch: SIDM_KNN_ONLY=1 leaves every active particle to the kNN pass (same neighbour lists and results)
    static const bool bKnnOnly = std::getenv("SIDM_KNN_ONLY") != nullptr;
    if (bKnnOnly) return 0;
    PKD pkd = smx->pkd;
    auto mdl = pkd->mdl;
    const int k = smf->sidm.nNeighbors;
    uint64_t nSmoothed = 0;
    std::vector<PARTICLE*> sinks;
    std::vector<Candidate> list;
    std::vector<std::pair<double, int>> near;
    std::vector<NN> nn(k);
    auto byDist = [](const std::pair<double, int>& a, const std::pair<double, int>& b) { return a.first < b.first; };

    // The active particles by bucket, as listed by ServiceSIDMStats PREPARE (sidm/sidm_work.h)
    const auto& W = pkd->sidmw;
    for (size_t g = 0; g < W.dueBucket.size(); ++g) {
        const size_t j1 = g + 1 < W.dueBucket.size() ? size_t(W.dueBucket[g + 1]) : W.due.size();
        sinks.clear();
        TinyVector<double, 3> lo(HUGE_VAL), hi(-HUGE_VAL);
        for (size_t j = W.dueBucket[g]; j < j1; ++j) {
            auto p = pkd->particles[W.due[j]];
            if (!(sidmGatherBall(p) > 0.0f)) continue;
            const TinyVector<double, 3> r = p.position();
            lo = blitz::min(lo, r);
            hi = blitz::max(hi, r);
            sinks.push_back(&p);
        }
        if (sinks.empty()) continue;
        // The box around the sinks (not the whole bucket): with one or two active particles in a bucket,
        // as in most sub-steps, it is ~3x smaller in volume.
        const TinyVector<double, 3> c = 0.5 * (lo + hi);
        TinyVector<double, 3> A(0.0);
        for (PARTICLE* ps : sinks) {
            auto P = pkd->particles[ps];
            A = blitz::max(A, abs(P.position() - c) + double(sidmGatherBall(P)));
        }

        list.clear();
        if (smx->bPeriodic) {
            const TinyVector<int, 3> iStart{floor((c - A) / pkd->fPeriod + 0.5)};
            const TinyVector<int, 3> iEnd{floor((c + A) / pkd->fPeriod + 0.5)};
            TinyVector<double, 3> off;
            for (int ix = iStart[0]; ix <= iEnd[0]; ++ix) {
                off[0] = ix * pkd->fPeriod[0];
                for (int iy = iStart[1]; iy <= iEnd[1]; ++iy) {
                    off[1] = iy * pkd->fPeriod[1];
                    for (int iz = iStart[2]; iz <= iEnd[2]; ++iz) {
                        off[2] = iz * pkd->fPeriod[2];
                        collect(smx, c - off, A, off, list);
                    }
                }
            }
        }
        else collect(smx, c, A, TinyVector<double, 3>(0.0), list);

        for (PARTICLE* ps : sinks) {
            auto P = pkd->particles[ps];
            const TinyVector<double, 3> rP = P.position();
            const double R = sidmGatherBall(P);
            const double R2 = R * R;
            near.clear();
            for (int j = 0; j < int(list.size()); ++j) {
                const TinyVector<double, 3> dr = (rP - list[j].off) - list[j].r; // as smGather: r = R_i - offset, dr = r - r_j
                const double d2 = dot(dr, dr);
                if (d2 <= R2) near.emplace_back(d2, j);
            }
            if (int(near.size()) < k) continue; // left for the kNN pass
            std::nth_element(near.begin(), near.begin() + (k - 1), near.end(), byDist);
            std::sort(near.begin(), near.begin() + k, byDist);
            for (int m = 0; m < k; ++m) {
                const Candidate& C = list[near[m].second];
                nn[m].pPart = C.p ? C.p : mdl->Acquire<PARTICLE>(CID_PARTICLE, C.iIndex, C.iPid);
                nn[m].fDist2 = near[m].first;
                nn[m].dr = (rP - C.off) - C.r;
                nn[m].iIndex = C.iIndex;
                nn[m].iPid = C.iPid;
            }
            sidmPropose(P, float(sqrt(near[k - 1].first)), k, nn.data(), smf);
            for (int m = 0; m < k; ++m)
                if (nn[m].iPid != pkd->Self()) mdl->Release(CID_PARTICLE, nn[m].pPart);
            ++nSmoothed;
        }
        mdl->CacheCheck();
    }
    return nSmoothed;
}
