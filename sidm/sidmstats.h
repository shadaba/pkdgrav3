/*  This file is part of PKDGRAV3 (http://www.pkdgrav.org/).
 *  SIDM diagnostics: reduction over all particles after a scattering sub-step.
 */
#ifndef SIDM_SIDMSTATS_H
#define SIDM_SIDMSTATS_H
#include <cstdint>
#include <algorithm>
#include "TraversePST.h"

struct SIDMStats {
    std::uint64_t nScatterTotal; // sum of nScatter over all particles (= 2 x cumulative events)
    std::uint64_t nActive;       // active dark-matter particles
    std::uint64_t nNotDone;      // active dark particles without a proposal this sub-step (need the kNN pass)
    std::uint64_t nOpen;         // open candidate pairs still to be executed (sum over proposers)
    double fPmaxActive;          // largest pair probability evaluated by an active particle in its last step
    double dtMinActive;          // smallest SIDM time step limit among active particles
    SIDMStats() {}
    SIDMStats& operator+=(const SIDMStats& rhs) {
        nScatterTotal += rhs.nScatterTotal;
        nActive += rhs.nActive;
        nOpen += rhs.nOpen;
        nNotDone += rhs.nNotDone;
        fPmaxActive = std::max(fPmaxActive, rhs.fPmaxActive);
        dtMinActive = std::min(dtMinActive, rhs.dtMinActive);
        return *this;
    }
};

class ServiceSIDMStats : public TraverseCount<SIDMStats> {
  public:
    static constexpr std::string_view name = "SIDMStats";
    typedef void input;
    explicit ServiceSIDMStats(PST pst, std::string_view service_name = name, int nInBytes = 0) : TraverseCount(pst, service_name, nInBytes) {}

  protected:
    virtual int Service(PST pst, void* vin, int nIn, void* vout, int nOut);
};
#endif
