/*  pkdgrav-coarse: halo catalogues computed while pkdgrav3 runs, at every output (bHaloOTF).
 *
 *  A port of FastPM's in-run halo finder (fastpm_pkd, src/halo_otf.c, with the "ysl15" settings) onto pkdgrav3's
 *  own FOF, so that both codes write the same tables (halo_table_io binary, read by
 *  pkdcompare/tools/otf_to_parquet.py):
 *    <achHaloOTFPath>/out_<snap>.fofso  FOF groups (b = dHaloOTFLL), split into hosts (dHaloOTFSplit*), with
 *                                       spherical-overdensity properties about the shrinking-sphere centre and
 *                                       the main progenitor at the previous output
 *    <achHaloOTFPath>/out_<snap>.links  every (progenitor, descendant, shared particles) pair
 *  snap is the output's index in nSteps (0 = first output). Positions Mpc/h in [0, L) (pkdgrav3 frame, as the
 *  compressed snapshots), velocities km/s (peculiar), masses Msun/h, radii kpc/h comoving, potentials (km/s)^2.
 *
 *  The run must be one process with threads, as the production runs on one node: after pkdgrav3's FOF everything
 *  works in shared memory. Phases (each a service on every thread; the master works in between):
 *    INDEX   each thread sorts its particles by FOF group and lists the pieces of groups homed elsewhere;
 *    GROUPS  each FOF group is gathered from the threads holding it and processed whole by one thread (groups
 *            taken largest first from a shared queue): split into hosts, centre, lowest potential, link pairs, and
 *            the host's key written to its particles;
 *    KEYS    the keys of split hosts get their final index; old keys past the link gap are cleared;
 *    SO      spherical overdensities from ball searches in every thread's tree (hosts largest first);
 *    CLEAR   the FOF group ids are cleared (gravity writes into pkd->ga otherwise).
 *  Each particle carries in a 4-byte field (PKD_MODEL_HALOKEY) the key of the last halo it was in, as FastPM's
 *  hprev: ((snap & 3) << 30) | (split host << 29) | (index + 1).
 *
 *  Not ported yet (FastPM options on in the ysl15 runs): tracked cores, the fragment step of the links, the .vahc,
 *  .tens and .vpot tables. Links restart at the first output of a run (no state in the checkpoints).
 */
#ifndef COARSE_HALO_OTF_H
#define COARSE_HALO_OTF_H
#include <cstdint>
#include <string>
#include "TraversePST.h"

struct HaloOTFStats {
    // summed over threads: 0 grouped particles, 1 FOF groups, 2 hosts, 3 split hosts, 4 link pairs,
    // 5 particles visited by the SO searches, 6 split keys set, 7 old keys cleared
    uint64_t n[8];
    double tmax[5]; // max over threads of the time in each phase
    double tsum[5]; // sum over threads
    HaloOTFStats& operator+=(const HaloOTFStats& r) {
        for (int i = 0; i < 8; ++i) n[i] += r.n[i];
        for (int i = 0; i < 5; ++i) {
            tmax[i] = tmax[i] > r.tmax[i] ? tmax[i] : r.tmax[i];
            tsum[i] += r.tsum[i];
        }
        return *this;
    }
};

class ServiceHaloOTF : public TraverseCount<HaloOTFStats> {
  public:
    static constexpr std::string_view name = "HaloOTF";
    enum { PHASE_INDEX = 0, PHASE_GROUPS = 1, PHASE_KEYS = 2, PHASE_SO = 3, PHASE_CLEAR = 4 };
    struct input {
        int iPhase;
        int iSnap, iSlot; // output index, and its key slot snap & 3
        int bFirst;       // first output of this run: clear every key
        int bPot;         // particles carry the potential
        int nMin, nMin2, nGap, bSplitRsym, bSOExcl;
        double a, L, dVelFac, dPotFac, dMass, dOmega0, dSpacing; // L, dSpacing (mean separation) in Mpc/h
        double dSplitLL, dSplitRfac, dSplitRout, dSplitSO, dSplitLL2;
        double dCenter[3];
    };
    explicit ServiceHaloOTF(PST pst) : TraverseCount(pst, name, sizeof(input)) {}

  protected:
    virtual int Service(PST pst, void* vin, int nIn, void* vout, int nOut) override;
};

// Master side, between the phases (the shared state lives in this process).
namespace haloOTF {
void begin(int nThreads);
void after_index(uint64_t* nGroups, uint64_t* nPieces); // numbers the groups, buckets the pieces, fills the queue
uint64_t after_groups();                                // numbers the hosts, fills the SO queue; returns hosts
struct Summary {
    uint64_t nHosts, nSplit, nSub, nSubSplit, nLinks, nWithProg;
    double tHostRule, tLinks, tWrite;
};
// host rule, merger links, tables; keeps the link state for the next output
Summary finish(const ServiceHaloOTF::input& in, const std::string& dir, double dLL);
void end();
} // namespace haloOTF
#endif
