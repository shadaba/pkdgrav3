/*  This file is part of PKDGRAV3 (http://www.pkdgrav.org/).
 *  SIDM diagnostics: reduction over all particles after a scattering sub-step.
 */
#include <cmath>
#include "sidm/sidmstats.h"
#include "pkd.h"

static_assert(std::is_standard_layout_v<ServiceSIDMStats::output>);

int ServiceSIDMStats::Service(PST pst, void* vin, int nIn, void* vout, int nOut) {
    auto& out = *static_cast<output*>(vout);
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
        const auto& s = p.sidm();
        out.nScatterTotal += s.nScatter;
        if (s.uFlags & 2u) out.nOpen += s.uFlags >> 8; // SIDM_FLAG_PROPOSER, open candidates (sidm/sidm.h)
        if (p.is_active()) {
            ++out.nActive;
            if (!(s.uFlags & 4u)) ++out.nNotDone; // SIDM_FLAG_DONE (sidm/sidm.h)
            out.fPmaxActive = std::max(out.fPmaxActive, double(s.fPmax));
            if (s.fDtSIDM > 0.0f) out.dtMinActive = std::min(out.dtMinActive, double(s.fDtSIDM));
        }
    }
    return sizeof(output);
}
