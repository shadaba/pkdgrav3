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
    const float fiDelta = 1.0 / in.dDelta;
    auto pkd = pst->plcl->pkd;
    out.nScatterTotal = 0;
    out.nActive = 0;
    out.nOpen = 0;
    out.nNotDone = 0;
    out.fPmaxActive = 0.0;
    out.dtMinActive = HUGE_VAL;
    if (!pkd->particles.present(PKD_FIELD::oSIDM)) return sizeof(output);
    for (auto& p : pkd->particles) {
        if (!p.is_dark()) continue;
        auto& s = p.sidm();
        out.nScatterTotal += s.nScatter;
        if (s.uFlags & SIDM_FLAG_PROPOSER) out.nOpen += sidmNOpen(s.uFlags);
        if (sidmActive(p, in.uRungLo)) {
            ++out.nActive;
            if (!(s.uFlags & SIDM_FLAG_DONE)) ++out.nNotDone;
            else if (in.bUpdateRungs) {
                /* next SIDM step: from fDtSIDM (same rounding as the gravity rungs), and it must start on this sub-step */
                const uint32_t r = pkdDtToRungInverse(s.fDtSIDM, fiDelta, in.uMaxRung - 1);
                s.uRungSIDM = std::max(r, in.uRungLo) + 1;
            }
            out.fPmaxActive = std::max(out.fPmaxActive, double(s.fPmax));
            if (s.fDtSIDM > 0.0f) out.dtMinActive = std::min(out.dtMinActive, double(s.fDtSIDM));
        }
    }
    return sizeof(output);
}
