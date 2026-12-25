/*  pkdgrav-coarse: the master's side of the in-run halo finder (coarse/halo_otf.h). Called from NewTopStepKDK at an
 *  output step: HaloOTFFof before the gravity of the step (pkdgrav3's FOF on the tree of that step), HaloOTF after
 *  it, when positions, velocities and potentials are in sync. */
#include <cmath>
#include <filesystem>
#include <stdexcept>
#include <sys/resource.h>

#include "master.h"
#include "coarse/halo_otf.h"

namespace {
double tFof = 0; // the FOF of this output, s
bool bCalled = false;
} // namespace

// index of the output at the end of step iStep in nSteps, -1 when it is not one of them (a stop or an interval)
int MSR::HaloOTFSnap(int iStep) {
    const auto nSteps = parameters.get_nSteps();
    int64_t sum = 0;
    for (size_t i = 0; i < nSteps.size(); ++i) {
        sum += nSteps[i];
        if (sum == iStep) return int(i);
    }
    return -1;
}

void MSR::HaloOTFFof() {
    const double t0 = Time();
    NewFof(parameters.get_dHaloOTFLL() / std::cbrt(double(N)), parameters.get_nHaloOTFMin());
    tFof = Time() - t0;
}

void MSR::HaloOTF(int iSnap, double dTime) {
    if (mdl->Procs() > 1) throw std::runtime_error("bHaloOTF needs one process (threads only)");
    if (!csm->val.bComove) throw std::runtime_error("bHaloOTF needs a cosmological (comoving) run");
    if (parameters.get_bDualTree()) throw std::runtime_error("bHaloOTF does not work with bDualTree");
    const auto period = parameters.get_dPeriod();
    for (int d = 0; d < 3; ++d)
        if (period[d] != 1.0) throw std::runtime_error("bHaloOTF needs dPeriod = 1");
    const double t0 = Time();
    ServiceHaloOTF::input in{};
    const double a = csmTime2Exp(csm, dTime);
    const double L = units.dKpcUnit * 1e-3 * csm->val.h; // Mpc/h
    in.iSnap = iSnap;
    in.iSlot = iSnap & 3;
    in.bFirst = !bCalled;
    in.bPot = 1; // bHaloOTF adds the potential to the memory model; gravity sets it for every particle at this step
    in.nMin = int(parameters.get_nHaloOTFMin());
    in.nMin2 = int(parameters.get_nHaloOTFSplitMin2());
    in.nGap = int(parameters.get_nHaloOTFLinkGap());
    in.bSplitRsym = parameters.get_bHaloOTFSplitRsym();
    in.bSOExcl = parameters.get_bHaloOTFSOExcl();
    in.a = a;
    in.L = L;
    in.dVelFac = L * 100.0 / (csm->val.dHubble0 * a);            // code velocity -> peculiar km/s
    in.dPotFac = std::pow(L * 100.0 / csm->val.dHubble0, 2) / a; // code potential -> (km/s)^2
    in.dOmega0 = csm->val.dOmega0;
    in.dMass = in.dOmega0 * 2.77519737e11 * L * L * L / double(N); // Msun/h, as FastPM
    in.dSpacing = L / std::cbrt(double(N));
    in.dSplitLL = parameters.get_dHaloOTFSplitLL();
    in.dSplitRfac = parameters.get_dHaloOTFSplitRfac();
    in.dSplitRout = parameters.get_dHaloOTFSplitRout();
    in.dSplitSO = parameters.get_dHaloOTFSplitSO();
    in.dSplitLL2 = parameters.get_dHaloOTFSplitLL2();
    for (int d = 0; d < 3; ++d) in.dCenter[d] = fCenter[d];
    const std::string dir = parameters.get_achHaloOTFPath();
    std::filesystem::create_directories(dir);

    haloOTF::begin(nThreads);
    HaloOTFStats st[5];
    double tw[5];
    auto run = [&](int phase) {
        const double t = Time();
        in.iPhase = phase;
        mdl->RunService<ServiceHaloOTF>(sizeof(in), &in, &st[phase], sizeof(st[phase]));
        tw[phase] = Time() - t;
    };
    run(ServiceHaloOTF::PHASE_INDEX);
    uint64_t nG = 0, nPieces = 0;
    haloOTF::after_index(&nG, &nPieces);
    run(ServiceHaloOTF::PHASE_GROUPS);
    haloOTF::after_groups();
    run(ServiceHaloOTF::PHASE_KEYS);
    run(ServiceHaloOTF::PHASE_SO);
    const double tf = Time();
    const auto s = haloOTF::finish(in, dir, parameters.get_dHaloOTFLL());
    const double tFinish = Time() - tf;
    run(ServiceHaloOTF::PHASE_CLEAR);
    haloOTF::end();
    bCalled = true;

    struct rusage ru;
    getrusage(RUSAGE_SELF, &ru);
#ifdef __APPLE__
    const double maxrss = ru.ru_maxrss / 1e9; // bytes
#else
    const double maxrss = ru.ru_maxrss / 1e6; // kB
#endif
    const auto& g = st[ServiceHaloOTF::PHASE_GROUPS];
    const auto& o = st[ServiceHaloOTF::PHASE_SO];
    print("HaloOTF snap {} (z = {:.4f}): {} FOF groups of >= {} ({} particles, {} pieces on other threads), {} hosts ({} split), "
          "{} inside Rvir of a larger halo ({} split), {} links, {} halos with a progenitor; {} SO particle visits\n",
          iSnap, 1 / a - 1, nG, in.nMin, st[ServiceHaloOTF::PHASE_INDEX].n[0], nPieces, s.nHosts, s.nSplit, s.nSub, s.nSubSplit, s.nLinks, s.nWithProg, o.n[5]);
    print("HaloOTF snap {} time [s]: fof {:.2f} index {:.2f} groups {:.2f} (threads max {:.2f}, sum {:.2f}) keys {:.2f} "
          "SO {:.2f} (max {:.2f}, sum {:.2f}) host rule {:.2f} links {:.2f} write {:.2f} clear {:.2f} total {:.2f}; maxrss {:.2f} GB\n",
          iSnap, tFof, tw[0], tw[1], g.tmax[1], g.tsum[1], tw[2], tw[3], o.tmax[3], o.tsum[3], s.tHostRule, s.tLinks, s.tWrite, tw[4], tFof + Time() - t0,
          maxrss);
    (void)tFinish;
}
