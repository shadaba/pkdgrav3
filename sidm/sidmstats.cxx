/*  This file is part of PKDGRAV3 (http://www.pkdgrav.org/).
 *  SIDM diagnostics: reduction over all particles after a scattering sub-step.
 */
#include <cmath>
#include "sidm/sidmstats.h"
#include "pkd.h"
#include "sidm/sidm.h"

static_assert(std::is_standard_layout_v<ServiceSIDMStats::output>);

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
    if (!pkd->particles.present(PKD_FIELD::oSIDM)) return sizeof(output);
    for (auto& p : pkd->particles) {
        if (!p.is_dark()) continue;
        auto& s = p.sidm();
        out.nScatterTotal += s.nScatter;
        if (s.uFlags & SIDM_FLAG_PROPOSER) out.nOpen += sidmNOpen(s.uFlags);
        if (in.iMode == SIDMStatsInput::PREPARE) {
            bool bDue = p.is_active();
            if (in.bElapsed && bDue) {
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
                s.fElapsed = dtGrav / q;
                if (bDue) s.uFlags = (s.uFlags & ~SIDM_RUNG_MASK) | (uint32_t(std::min(iRung, 63)) << SIDM_RUNG_SHIFT);
            }
            if (bDue) out.dCover += in.bElapsed ? double(s.fElapsed) : 1.0 / double(uint64_t(1) << p.rung());
            if (bDue) s.uFlags |= SIDM_FLAG_DUE;
            else s.uFlags &= ~SIDM_FLAG_DUE;
        }
        if (sidmActive(p)) {
            ++out.nActive;
            if (!(s.uFlags & SIDM_FLAG_DONE)) ++out.nNotDone;
            out.fPmaxActive = std::max(out.fPmaxActive, double(s.fPmax));
            if (s.fDtSIDM > 0.0f) out.dtMinActive = std::min(out.dtMinActive, double(s.fDtSIDM));
        }
    }
    return sizeof(output);
}
