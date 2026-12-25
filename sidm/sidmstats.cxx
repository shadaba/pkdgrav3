/*  This file is part of PKDGRAV3 (http://www.pkdgrav.org/).
 *  SIDM sub-step services: the particles due now (PREPARE), counts over them (COUNT), the end of a sub-step (FINISH).
 */
#include <cassert>
#include <cmath>
#include <vector>
#include "sidm/sidmstats.h"
#include "pkd.h"
#include "sidm/sidm.h"

static_assert(std::is_standard_layout_v<ServiceSIDMStats::output>);

/* Clear the sub-step state of p, keeping the flags in uKeep; writes only what changes */
static inline void sidmClear(particleStore::ParticleReference& p, uint32_t uKeep) {
    auto& s = p.sidm();
    if (s.uKey != SIDM_NO_KEY) s.uKey = SIDM_NO_KEY;
    if (s.uLastKey != 0) s.uLastKey = 0;
    const uint32_t f = s.uFlags & uKeep;
    if (f != s.uFlags) s.uFlags = f;
}

/*
** PREPARE: mark the particles whose SIDM step ends at this sub-step (SIDM_FLAG_DUE) and list them (sidmWork).
** Only gravity-active particles can be due, so the walk visits the buckets whose rung range, from the tree
** build of this sub-step, reaches an active rung. Gravity changes the rungs of active particles only, so these
** buckets hold every particle that is active now. Buckets come in particle order (left child first), so the
** particles are visited in the order of a loop over all of them.
*/
static void sidmPrepare(PKD pkd, const SIDMStatsInput& in, SIDMStats& out) {
    auto& W = pkd->sidmw;
    const int32_t nLocal = pkd->Local();
    W.clear_due();
    if (in.bFull || !W.bInit) {
        uint64_t n = 0;
        for (auto& p : pkd->particles) {
            sidmClear(p, SIDM_KEEP);
            if (p.is_dark()) n += sidmNScatter(p.sidm().uFlags);
        }
        for (auto b : W.blocks) W.marked[b] = 0;
        W.blocks.clear();
        W.nScatterSum = n;
        W.bInit = true;
    }
    const size_t nBlocks = (size_t(nLocal) >> sidmWork::nBlockBits) + 1;
    if (W.marked.size() < nBlocks) W.marked.resize(nBlocks, 0);

    std::vector<int> S;
    int iNode = ROOT;
    int32_t iLast = -1;
    while (true) {
        auto node = pkd->tree[iNode];
        if (node->is_active(pkd->uMinRungActive, pkd->uMaxRungActive)) {
            if (node->is_cell()) {
                S.push_back(node->rchild());
                iNode = node->lchild();
                continue;
            }
            assert(node->lower() > iLast);
            iLast = node->upper();
            const auto nDue0 = W.due.size();
            for (int32_t i = node->lower(); i <= node->upper(); ++i) {
                auto p = pkd->particles[i];
                if (!p.is_dark() || !p.is_active()) continue;
                out.iMaxRungActive = std::max(out.iMaxRungActive, int32_t(p.rung()));
                auto& s = p.sidm();
                bool bDue = true;
                float fElapsed = 0.0f; // the SIDM step of this sub-step, kept in the particle's slot (sidm/sidm_work.h)
                if (in.bElapsed) {
                    /* Random thinning, at the end of each gravity step dtGrav: evaluate with probability
                    ** q = min(1, dtGrav / T), T = min(fDtSIDM, dMaxGravSteps dtGrav), and then over
                    ** dt = dtGrav / q. The expected number of scatters per gravity step is exactly that
                    ** of evaluating every step, whatever q is, because the choice uses its own draw.
                    ** fDtSIDM = 0 (never evaluated): q = 1. fDtSIDM dates from the last evaluation: if the
                    ** gravity rung has deepened by k since then, the density has likely risen (rho ~ 1/t_dyn^2),
                    ** so T uses fDtSIDM / 4^k. */
                    const int iRung = p.rung();
                    const double dtGrav = 1.0 / double(uint64_t(1) << iRung); // units of dDelta
                    double q = 1.0;
                    if (s.fDtSIDM > 0.0f) {
                        const int iRungEval = int((s.uFlags & SIDM_RUNG_MASK) >> SIDM_RUNG_SHIFT);
                        const int k = std::max(0, iRung - iRungEval);
                        const double dtSIDM = std::ldexp(double(s.fDtSIDM) / in.dDelta, -2 * k);
                        const double T = std::min(in.dMaxGravSteps * dtGrav, dtSIDM);
                        q = std::min(1.0, dtGrav / T);
                    }
                    const uint64_t id = p.order();
                    bDue = q >= 1.0 || sidmUniform(sidmHash(in.uSeed, in.uStep, id, id, SIDM_STREAM_THIN)) < q;
                    fElapsed = dtGrav / q;
                    if (bDue) s.uFlags = (s.uFlags & ~SIDM_RUNG_MASK) | (uint32_t(std::min(iRung, 63)) << SIDM_RUNG_SHIFT);
                }
                if (!bDue) continue;
                out.dCover += in.bElapsed ? double(fElapsed) : 1.0 / double(uint64_t(1) << p.rung());
                s.uFlags |= SIDM_FLAG_DUE;
                W.add_due(i, fElapsed);
                W.mark(i);
            }
            if (W.due.size() > nDue0) W.dueBucket.push_back(int32_t(nDue0));
        }
        if (S.empty()) break;
        iNode = S.back();
        S.pop_back();
    }
}

/* FINISH: no particle keeps sub-step state after the sub-step (the invariant of sidm/sidm_work.h) */
static void sidmFinish(PKD pkd) {
    auto& W = pkd->sidmw;
    W.for_marked(pkd->Local(), [pkd](int32_t i) {
        auto p = pkd->particles[i];
        sidmClear(p, SIDM_KEEP);
    });
    for (auto b : W.blocks) W.marked[b] = 0;
    W.blocks.clear();
    W.clear_due();
    // A sub-step lists at most ~1/16 of the particles at rung 0 (thinning); the start-of-run rates pass lists all
    W.release_if_over(std::max<size_t>(size_t(1) << 16, size_t(pkd->Local()) / 4));
}

int ServiceSIDMStats::Service(PST pst, void* vin, int nIn, void* vout, int nOut) {
    auto& out = *static_cast<output*>(vout);
    const auto& in = *static_cast<const input*>(vin);
    auto pkd = pst->plcl->pkd;
    out.nScatterTotal = 0;
    out.nActive = 0;
    out.nOpen = 0;
    out.nNotDone = 0;
    out.fPmaxActive = 0.0;
    out.dCover = 0.0;
    out.dtMinActive = HUGE_VAL;
    out.iMaxRungActive = -1;
    out.iPad = 0;
    if (!pkd->particles.present(PKD_FIELD::oSIDM)) return sizeof(output);
    if (in.iMode == SIDMStatsInput::FINISH) {
        sidmFinish(pkd);
        return sizeof(output);
    }
    if (in.iMode == SIDMStatsInput::PREPARE) sidmPrepare(pkd, in, out);
    const auto& W = pkd->sidmw;
    for (size_t j = 0; j < W.due.size(); ++j) {
        auto p = pkd->particles[W.due[j]];
        const auto& s = p.sidm();
        ++out.nActive;
        if (!(s.uFlags & SIDM_FLAG_DONE)) ++out.nNotDone;
        if (s.uFlags & SIDM_FLAG_PROPOSER) out.nOpen += W.dueOpen[j];
        if (s.fDtSIDM > 0.0f) out.dtMinActive = std::min(out.dtMinActive, double(s.fDtSIDM));
    }
    out.fPmaxActive = pkd->sidmw.fPmax;
    out.nScatterTotal = pkd->sidmw.nScatterSum;
    return sizeof(output);
}
