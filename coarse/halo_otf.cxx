/*  pkdgrav-coarse: the in-run halo finder of halo_otf.h, a port of FastPM's src/halo_otf.c (fastpm_pkd): its
 *  stages 1b (split), 2 (merger links, without tracked cores and the fragment step), 3 (lowest potential), 4 (centre,
 *  SO passes 1, 1b and 2, host rule) and 6 (tables .fofso and .links). FOF (stage 1) is pkdgrav3's own.
 *  The comments name the FastPM code each piece follows; the numerics are the same. */
#include "coarse/halo_otf.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <cfloat>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

#include "pkd.h"
#include "group/group.h"

namespace {

constexpr double RHO_CRIT = 2.77519737e11; // (Msun/h) / (Mpc/h)^3, as Rockstar
constexpr double G_NEWTON = 4.30091727e-9; // Mpc (km/s)^2 / Msun
constexpr int NB = 50;                     // log radial bins of SO pass 1
constexpr double DEX = 2.5;                // they span R_search 10^-DEX .. R_search
constexpr int NB2 = 64;                    // linear bins of the SO refinement (pass 1b)
constexpr int NSO = 5;                     // thresholds: 200b, vir, 200c, 500c, 2500c
constexpr int NHALF = 64;                  // bins in r / Rvir for the half-mass radius
constexpr int SHRINK_NMIN = 10;            // the shrinking sphere stops below max(this, N / 100) members
constexpr int NSOA = 200;                  // split_so: radial steps of SOA_STEP rref
constexpr double SOA_STEP = 0.01;

[[noreturn]] void fail(const char* what) {
    std::fprintf(stderr, "HaloOTF: %s\n", what);
    std::fflush(stderr);
    std::abort();
}
double now() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}
double periodic(double d, double L) {
    if (d > 0.5 * L) d -= L;
    if (d < -0.5 * L) d += L;
    return d;
}
double wrap(double x, double L) {
    x = std::fmod(x, L);
    if (x < 0) x += L;
    if (x >= L) x -= L;
    return x;
}
// the frame of the compressed snapshots: (x - dCenter wrapped into [-0.5, 0.5) + 0.5) L, Mpc/h in [0, L)
double to_frame(double r, double c, double L) {
    double x = r - c;
    x -= std::floor(x + 0.5);
    return wrap((x + 0.5) * L, L);
}
uint32_t make_key(int slot, int split, int64_t g) {
    return (uint32_t(slot) << 30) | (uint32_t(split) << 29) | uint32_t(g + 1);
}
int64_t key_idx(uint32_t k) {
    return int64_t(k & 0x0fffffffu) - 1;
}
// so_excl: a particle with key k belongs to a halo of this output (slot cur) other than the one with key own
bool other_halo(uint32_t k, uint32_t cur, uint32_t own) {
    return k != 0 && (k >> 30) == cur && (k & ~(1u << 28)) != own;
}

struct Member {  // a FOF group member, gathered from the thread holding it
    float dx[3]; // position relative to the group's anchor (its first member), Mpc/h
    float v[3];  // km/s
    float pot;   // (km/s)^2
    uint32_t oldkey;
    uint64_t id;
    int32_t thr;
    uint32_t idx;
};

struct Core { // a split core: FOF at split_ll, or a fragment of one cut at split_ll2
    uint64_t minid;
    int64_t n;
    double x[3], v[3]; // centre of mass (anchor frame), mean velocity
};

struct Draft { // a host while its group is split
    int64_t n;
    double xcm[3], vfof[3];
    int64_t flags;
};

struct Host {
    int64_t ord, g; // its FOF group (ordinal, = g of the group's main host) and its final index
    int32_t j;      // 0 the group's main host, 1.. its split hosts
    int64_t length;
    double xcm[3], vfof[3], cen[3]; // Mpc/h, pkdgrav3 frame (not wrapped); km/s
    double phimin, rsearch;
    double rad[NSO], mass[NSO]; // 200b, vir, 200c, 500c, 2500c
    double vmax, rvmax, rs, vrms, xoff, voff, J[3], rhalf, vel[3];
    int64_t flags, prog, prog_n, nprog, pid, upid;
};

struct Pair { // particles of the old halo oldkey that are now in host (ord, j)
    uint32_t oldkey;
    int32_t j;
    int64_t ord, n;
};

struct Scratch { // per thread, reused from group to group
    std::vector<Member> M;
    std::vector<int32_t> hostOf, coreOf, fineOf, sel, sel2, lab, lab2, order, uf, cidx;
    std::vector<int64_t> cnt, cstart;
    std::vector<uint64_t> ckey, ukey;
    std::vector<uint32_t> keys;
    std::vector<int> stack;
};

struct ThreadState {
    PKD pkd = nullptr;
    std::vector<uint32_t> gstart, mem; // local members of each ga entry: mem[gstart[i] .. gstart[i + 1])
    std::vector<uint32_t> homeN;       // the home groups ga[1 .. nLocalGroups]: their total size
    struct Piece {
        int32_t home, homeIdx, gid;
    };
    std::vector<Piece> pieces; // ga entries of groups homed on another thread
    std::vector<Host> hosts;
    std::vector<Pair> pairs;
    Scratch sc;
};

struct Global {
    int nThreads = 0;
    std::vector<ThreadState> T;
    std::vector<int64_t> goff;                      // ordinal of the first home group of each thread
    std::vector<uint32_t> gn;                       // size of each group, by ordinal
    std::vector<int64_t> pstart;                    // pieces of group o: plist[pstart[o] .. pstart[o + 1])
    std::vector<std::pair<int32_t, int32_t>> plist; // (thread, ga index)
    std::vector<int64_t> queue;                     // work: group ordinals, then host indices, largest first
    std::atomic<size_t> next{0};
    std::vector<int64_t> splitoff; // split hosts of group o: nG + splitoff[o] + j - 1
    std::vector<Host*> H;          // hosts by final index
    int64_t nG = 0, nH = 0;
    // merger-link state per key slot (FastPM's HaloOTFState)
    int valid[4] = {0, 0, 0, 0}, snapof[4] = {0, 0, 0, 0};
    int64_t nown[4] = {0, 0, 0, 0};
    std::vector<uint8_t> hasdesc[4];
    bool have_prev = false;
};
Global G;

int ngap_of(const ServiceHaloOTF::input& in) {
    return in.nGap < 1 ? 1 : in.nGap > 3 ? 3 : in.nGap;
}
// FastPM KEY_OK: the key of a halo 1 .. ngap outputs back
bool key_ok(uint32_t k, const ServiceHaloOTF::input& in) {
    if (k == 0 || ((k >> 28) & 1)) return false;
    const int sl = int(k >> 30);
    if (!G.valid[sl]) return false;
    const int age = in.iSnap - G.snapof[sl];
    return age >= 1 && age <= ngap_of(in);
}
void home_of(int64_t ord, int& thr, int& idx) {
    thr = int(std::upper_bound(G.goff.begin(), G.goff.end(), ord) - G.goff.begin()) - 1;
    idx = int(ord - G.goff[thr]) + 1;
}
// group ordinal of a particle's ga entry gid on thread self
int64_t ord_of(PKD pkd, uint32_t gid) {
    if (int(gid) <= pkd->nLocalGroups) return G.goff[pkd->Self()] + gid - 1;
    const auto& e = pkd->ga[gid];
    return G.goff[e.id.iPid] + e.id.iIndex - 1;
}

/* ------------------------------------------------------------------ FOF among the members of one group */

// lab[k] = representative of the group of member M[sel[k]] at linking length ll (Mpc/h), union-find over cells of
// side ll / sqrt(3), whose points are all friends, and pairs of cells within reach (offsets up to 2 cells).
void fof_points(Scratch& S, const std::vector<int32_t>& sel, double ll, std::vector<int32_t>& lab) {
    const int64_t n = int64_t(sel.size());
    lab.resize(n);
    if (n == 0) return;
    const auto& M = S.M;
    double lo[3] = {DBL_MAX, DBL_MAX, DBL_MAX}, hi[3] = {-DBL_MAX, -DBL_MAX, -DBL_MAX};
    for (int64_t k = 0; k < n; ++k)
        for (int d = 0; d < 3; ++d) {
            lo[d] = std::min(lo[d], double(M[sel[k]].dx[d]));
            hi[d] = std::max(hi[d], double(M[sel[k]].dx[d]));
        }
    const double cs = ll / std::sqrt(3.0) * (1 - 1e-9), ll2 = ll * ll;
    int64_t nc[3];
    for (int d = 0; d < 3; ++d) nc[d] = int64_t((hi[d] - lo[d]) / cs) + 1;
    auto& key = S.ckey;
    auto& ord = S.order;
    key.resize(n);
    ord.resize(n);
    for (int64_t k = 0; k < n; ++k) {
        int64_t c[3];
        for (int d = 0; d < 3; ++d) {
            c[d] = int64_t((M[sel[k]].dx[d] - lo[d]) / cs);
            if (c[d] >= nc[d]) c[d] = nc[d] - 1;
        }
        key[k] = (uint64_t(c[0]) * nc[1] + c[1]) * nc[2] + c[2];
        ord[k] = int32_t(k);
    }
    std::sort(ord.begin(), ord.end(), [&](int32_t a, int32_t b) { return key[a] < key[b] || (key[a] == key[b] && a < b); });
    auto& cstart = S.cstart;
    auto& ukey = S.ukey;
    cstart.clear();
    ukey.clear();
    for (int64_t i = 0; i < n; ++i)
        if (i == 0 || key[ord[i]] != key[ord[i - 1]]) {
            cstart.push_back(i);
            ukey.push_back(key[ord[i]]);
        }
    const int64_t ncell = int64_t(ukey.size());
    cstart.push_back(n);
    auto& uf = S.uf;
    uf.resize(n);
    std::iota(uf.begin(), uf.end(), 0);
    auto find = [&](int32_t a) {
        while (uf[a] != a) {
            uf[a] = uf[uf[a]];
            a = uf[a];
        }
        return a;
    };
    auto unite = [&](int32_t a, int32_t b) {
        a = find(a);
        b = find(b);
        if (a == b) return;
        if (a < b) uf[b] = a;
        else uf[a] = b;
    };
    for (int64_t c = 0; c < ncell; ++c)
        for (int64_t i = cstart[c] + 1; i < cstart[c + 1]; ++i) unite(ord[cstart[c]], ord[i]);
    // the 62 offsets after (0, 0, 0) in [-2, 2]^3 (each pair of cells once) whose cells can hold friends
    static const std::vector<std::array<int, 3>> offs = [] {
        std::vector<std::array<int, 3>> o;
        for (int a = -2; a <= 2; ++a)
            for (int b = -2; b <= 2; ++b)
                for (int c = -2; c <= 2; ++c) {
                    if (a < 0 || (a == 0 && (b < 0 || (b == 0 && c <= 0)))) continue;
                    double g2 = 0;
                    for (int x : {a, b, c}) {
                        double gap = std::max(std::abs(x) - 1, 0);
                        g2 += gap * gap;
                    }
                    if (g2 <= 3.0) o.push_back({a, b, c}); // gap^2 in cells^2 <= (ll / cs)^2 = 3
                }
        return o;
    }();
    for (int64_t c = 0; c < ncell; ++c) {
        const int64_t cx = int64_t(ukey[c] / (uint64_t(nc[1]) * nc[2]));
        const int64_t cy = int64_t((ukey[c] / nc[2]) % nc[1]);
        const int64_t cz = int64_t(ukey[c] % nc[2]);
        for (const auto& o : offs) {
            const int64_t x = cx + o[0], y = cy + o[1], z = cz + o[2];
            if (x < 0 || x >= nc[0] || y < 0 || y >= nc[1] || z < 0 || z >= nc[2]) continue;
            const uint64_t nk = (uint64_t(x) * nc[1] + y) * nc[2] + z;
            const auto it = std::lower_bound(ukey.begin(), ukey.end(), nk);
            if (it == ukey.end() || *it != nk) continue;
            const int64_t b = it - ukey.begin();
            if (find(ord[cstart[c]]) == find(ord[cstart[b]])) continue;
            for (int64_t i = cstart[c]; i < cstart[c + 1]; ++i) {
                const auto& p = M[sel[ord[i]]];
                bool linked = false;
                for (int64_t j = cstart[b]; j < cstart[b + 1]; ++j) {
                    const auto& q = M[sel[ord[j]]];
                    const double dx = double(p.dx[0]) - q.dx[0], dy = double(p.dx[1]) - q.dx[1], dz = double(p.dx[2]) - q.dx[2];
                    if (dx * dx + dy * dy + dz * dz <= ll2) {
                        unite(ord[i], ord[j]);
                        linked = true;
                        break;
                    }
                }
                if (linked) break;
            }
        }
    }
    for (int64_t k = 0; k < n; ++k) lab[k] = find(int32_t(k));
}

// groups of lab with >= nmin members: index[k] = their number in order of first member, -1 for none
int64_t label_groups(Scratch& S, const std::vector<int32_t>& lab, int64_t nmin, std::vector<int32_t>& index) {
    const int64_t n = int64_t(lab.size());
    auto& cnt = S.cnt;
    cnt.assign(n, 0);
    for (int64_t k = 0; k < n; ++k) ++cnt[lab[k]];
    auto& cidx = S.cidx;
    cidx.assign(n, -1);
    index.assign(n, -1);
    int64_t ng = 0;
    for (int64_t k = 0; k < n; ++k) {
        const int32_t r = lab[k];
        if (cnt[r] < nmin) continue;
        if (cidx[r] < 0) cidx[r] = int32_t(ng++);
        index[k] = cidx[r];
    }
    return ng;
}

/* ------------------------------------------------------------------ stage 1b: split a FOF group into hosts */

// split_fragments (split_ll2): a core holding two or more finer cores is cut, one fragment per finer core
void cut_cores(const ServiceHaloOTF::input& in, Scratch& S, std::vector<Core>& cores) {
    const int64_t nmin2 = in.nMin2 > 0 ? in.nMin2 : in.nMin;
    const int64_t N = int64_t(S.M.size());
    S.sel2.clear();
    for (int64_t k = 0; k < N; ++k)
        if (S.coreOf[k] >= 0 && cores[S.coreOf[k]].n >= 2 * nmin2) S.sel2.push_back(int32_t(k));
    if (S.sel2.empty()) return;
    fof_points(S, S.sel2, in.dSplitLL2 * in.dSpacing, S.lab2);
    std::vector<int32_t> fidx;
    const int64_t nf = label_groups(S, S.lab2, nmin2, fidx);
    if (nf < 2) return;
    struct Fine {
        uint64_t minid;
        int64_t n;
        double x[3];
        int32_t parent;
    };
    std::vector<Fine> F(nf, Fine{UINT64_MAX, 0, {0, 0, 0}, -1});
    S.fineOf.assign(N, -1);
    for (size_t q = 0; q < S.sel2.size(); ++q) {
        if (fidx[q] < 0) continue;
        const int32_t k = S.sel2[q];
        Fine& f = F[fidx[q]];
        S.fineOf[k] = fidx[q];
        f.minid = std::min(f.minid, S.M[k].id);
        ++f.n;
        for (int d = 0; d < 3; ++d) f.x[d] += S.M[k].dx[d];
        f.parent = S.coreOf[k]; // a finer core lies in one core
    }
    for (auto& f : F)
        for (int d = 0; d < 3; ++d) f.x[d] /= double(f.n);
    // finer cores of each core: by size (descending), then minid (FastPM cmp_subrec)
    std::vector<int32_t> fo(nf);
    std::iota(fo.begin(), fo.end(), 0);
    std::sort(fo.begin(), fo.end(), [&](int32_t a, int32_t b) {
        if (F[a].parent != F[b].parent) return F[a].parent < F[b].parent;
        if (F[a].n != F[b].n) return F[a].n > F[b].n;
        return F[a].minid < F[b].minid;
    });
    const int64_t nc = int64_t(cores.size());
    std::vector<int64_t> fs(nc + 1, 0);
    for (auto& f : F) ++fs[f.parent + 1];
    for (int64_t c = 0; c < nc; ++c) fs[c + 1] += fs[c];
    bool anycut = false;
    for (int64_t c = 0; c < nc; ++c) anycut |= fs[c + 1] - fs[c] >= 2;
    if (!anycut) return;
    // each particle of a cut core to its finer core, else the nearest in units of their sizes, d^2 / n^(2/3)
    std::vector<Core> frag(nf, Core{0, 0, {0, 0, 0}, {0, 0, 0}});
    std::vector<int32_t> fragOf(N, -1);
    for (int64_t k = 0; k < N; ++k) {
        const int32_t c = S.coreOf[k];
        if (c < 0 || fs[c + 1] - fs[c] < 2) continue;
        int32_t bt = S.fineOf[k];
        if (bt < 0) {
            double best = DBL_MAX;
            for (int64_t t = fs[c]; t < fs[c + 1]; ++t) {
                const Fine& f = F[fo[t]];
                double d2 = 0;
                for (int d = 0; d < 3; ++d) {
                    const double dd = S.M[k].dx[d] - f.x[d];
                    d2 += dd * dd;
                }
                const double u = d2 * std::pow(double(f.n), -2.0 / 3);
                if (u < best) {
                    best = u;
                    bt = fo[t];
                }
            }
        }
        fragOf[k] = bt;
        Core& e = frag[bt];
        ++e.n;
        for (int d = 0; d < 3; ++d) {
            e.x[d] += S.M[k].dx[d];
            e.v[d] += S.M[k].v[d];
        }
    }
    // the new set: the cores that were not cut (in order), then the fragments (key: the finer core's minid)
    std::vector<Core> out;
    std::vector<int32_t> newc(nc, -1), newf(nf, -1);
    for (int64_t c = 0; c < nc; ++c)
        if (fs[c + 1] - fs[c] < 2) {
            newc[c] = int32_t(out.size());
            out.push_back(cores[c]);
        }
    for (int64_t f = 0; f < nf; ++f) {
        if (frag[f].n == 0) continue;
        Core e = frag[f];
        e.minid = F[f].minid;
        for (int d = 0; d < 3; ++d) {
            e.x[d] /= double(e.n);
            e.v[d] /= double(e.n);
        }
        newf[f] = int32_t(out.size());
        out.push_back(e);
    }
    for (int64_t k = 0; k < N; ++k) {
        if (S.coreOf[k] < 0) continue;
        S.coreOf[k] = fragOf[k] >= 0 ? newf[fragOf[k]] : newc[S.coreOf[k]];
        if (S.coreOf[k] < 0) fail("split_ll2: a particle lost its fragment");
    }
    cores.swap(out);
}

// split_so_radii: the main's SO radius (Delta_vir, outermost crossing) about the main core's centre of mass, from
// the radial counts of all the group's members in steps of SOA_STEP rref (linear in r^3 within the step)
double split_so_radius(const Scratch& S, const double xc[3], int64_t nmain, double rref1) {
    const double mref = rref1 * std::cbrt(double(nmain));
    double cnt[NSOA] = {};
    for (const auto& m : S.M) {
        double d2 = 0;
        for (int d = 0; d < 3; ++d) {
            const double dd = m.dx[d] - xc[d];
            d2 += dd * dd;
        }
        const double u = std::sqrt(d2) / (SOA_STEP * mref);
        if (u < NSOA) cnt[int(u)] += 1;
    }
    double cum[NSOA + 1];
    cum[0] = 0;
    for (int e = 0; e < NSOA; ++e) cum[e + 1] = cum[e] + cnt[e];
    int last = -1;
    for (int e = NSOA; e >= 1; --e) {
        const double xe = e * SOA_STEP;
        if (cum[e] >= 2 && cum[e] >= nmain * xe * xe * xe) {
            last = e;
            break;
        }
    }
    if (last < 0) return mref; // no dense centre: the usual radius
    if (last == NSOA) return NSOA * SOA_STEP * mref;
    const double x0 = last * SOA_STEP, x1 = (last + 1) * SOA_STEP;
    const double v0 = x0 * x0 * x0, v1 = x1 * x1 * x1, c0 = cum[last], c1 = cum[last + 1];
    const double slope = (c1 - c0) / (v1 - v0);
    double v = (c0 - slope * v0) / (nmain - slope); // c0 + slope (v - v0) = nmain v
    if (!(v >= v0)) v = v0;                         // the root is in [v0, v1]: outside only by rounding
    else if (!(v <= v1)) v = v1;
    return std::cbrt(v) * mref;
}

// FastPM stage 1b for one group: hostOf (0 = main host, j = split host j) and the drafts D[1..]
void split_group(const ServiceHaloOTF::input& in, Scratch& S, std::vector<Draft>& D) {
    const int64_t N = int64_t(S.M.size());
    const double mp = in.dMass, a3 = in.a * in.a * in.a, Om = in.dOmega0;
    const double Oma = Om / a3 / (Om / a3 + 1 - Om), xs = Oma - 1;
    const double rvf = std::cbrt(200.0 / ((18 * M_PI * M_PI + 82 * xs - 39 * xs * xs) / Oma)); // Rvir / R200b at equal N
    const double rfac = in.dSplitRfac * rvf, rho200 = 200 * Om * RHO_CRIT;
    auto r200 = [&](double n) { return std::cbrt(3 * n * mp / (4 * M_PI * rho200)); };
    // cores: FOF at split_ll among the members (each lies in one group: the cores of a FOF of all particles)
    S.sel.resize(N);
    std::iota(S.sel.begin(), S.sel.end(), 0);
    fof_points(S, S.sel, in.dSplitLL * in.dSpacing, S.lab);
    const int64_t nc0 = label_groups(S, S.lab, in.nMin, S.coreOf);
    if (nc0 == 0) return;
    std::vector<Core> cores(nc0, Core{UINT64_MAX, 0, {0, 0, 0}, {0, 0, 0}});
    for (int64_t k = 0; k < N; ++k) {
        const int32_t c = S.coreOf[k];
        if (c < 0) continue;
        Core& e = cores[c];
        e.minid = std::min(e.minid, S.M[k].id);
        ++e.n;
        for (int d = 0; d < 3; ++d) {
            e.x[d] += S.M[k].dx[d];
            e.v[d] += S.M[k].v[d];
        }
    }
    for (auto& e : cores)
        for (int d = 0; d < 3; ++d) {
            e.x[d] /= double(e.n);
            e.v[d] /= double(e.n);
        }
    if (in.dSplitLL2 > 0) cut_cores(in, S, cores);
    if (cores.size() < 2) return;
    // by size (descending), then minid (FastPM cmp_core); the first is the main core
    std::vector<int32_t> co(cores.size());
    std::iota(co.begin(), co.end(), 0);
    std::sort(co.begin(), co.end(), [&](int32_t a, int32_t b) {
        if (cores[a].n != cores[b].n) return cores[a].n > cores[b].n;
        return cores[a].minid < cores[b].minid;
    });
    int64_t nother = 0;
    bool any_other = false;
    for (size_t i = 1; i < co.size(); ++i)
        if (cores[co[i]].n >= in.nMin) {
            nother += cores[co[i]].n;
            any_other = true;
        }
    const Core& c0 = cores[co[0]];
    const int64_t nmain = std::max(N - nother, c0.n);
    struct Kept {
        double x[3], r;
        int32_t j;
    };
    std::vector<Kept> kc;
    const double rad0 = rfac * r200(double(nmain));
    kc.push_back({{c0.x[0], c0.x[1], c0.x[2]}, rad0, 0});
    if (in.dSplitSO > 0 && any_other) { // acceptance only: the outskirts keep the group-based radius
        const double rso = split_so_radius(S, c0.x, nmain, rvf * std::cbrt(3 * mp / (4 * M_PI * rho200)));
        if (rso > 0) kc[0].r = in.dSplitSO * rso;
    }
    std::vector<int32_t> hostOfCore(cores.size(), -1);
    for (size_t i = 1; i < co.size(); ++i) {
        const Core& c = cores[co[i]];
        if (c.n < in.nMin) continue;
        bool ok = true;
        for (const auto& k : kc) {
            double d2 = 0;
            for (int d = 0; d < 3; ++d) {
                const double dd = c.x[d] - k.x[d];
                d2 += dd * dd;
            }
            if (d2 < k.r * k.r) {
                ok = false;
                break;
            }
        }
        if (!ok) continue;
        const int32_t j = int32_t(D.size());
        hostOfCore[co[i]] = j;
        D.push_back({c.n, {c.x[0], c.x[1], c.x[2]}, {c.v[0], c.v[1], c.v[2]}, int64_t(1) << 9});
        D[0].n -= c.n;
        kc.push_back({{c.x[0], c.x[1], c.x[2]}, rfac * r200(double(c.n)), j});
    }
    if (D.size() == 1) return;
    // outskirts: a member outside the accepted cores joins the kept core nearest in units of its radius when that
    // is a split host within split_rout of it (split_rsym: the main core in the radius of its own core particles)
    kc[0].r = in.bSplitRsym ? rfac * r200(double(c0.n)) : rad0;
    const double rout2 = in.dSplitRout * in.dSplitRout;
    for (int64_t k = 0; k < N; ++k) {
        const int32_t c = S.coreOf[k];
        if (c >= 0 && hostOfCore[c] > 0) {
            S.hostOf[k] = hostOfCore[c];
            continue;
        }
        double best = DBL_MAX;
        int bt = -1;
        for (size_t t = 0; t < kc.size(); ++t) {
            double d2 = 0;
            for (int d = 0; d < 3; ++d) {
                const double dd = S.M[k].dx[d] - kc[t].x[d];
                d2 += dd * dd;
            }
            const double u = d2 / (kc[t].r * kc[t].r);
            if (u < best) {
                best = u;
                bt = int(t);
            }
        }
        if (bt > 0 && best < rout2) {
            S.hostOf[k] = kc[bt].j;
            ++D[kc[bt].j].n;
            --D[0].n;
        }
    }
}

/* ------------------------------------------------------------------ one FOF group (phase GROUPS) */

void process_group(int64_t ord, const ServiceHaloOTF::input& in, ThreadState& ts, HaloOTFStats& st) {
    Scratch& S = ts.sc;
    const double L = in.L, mp = in.dMass;
    S.M.clear();
    double anchor[3] = {0, 0, 0};
    auto gather = [&](int t, int gid) {
        auto& T = G.T[t];
        PKD pk = T.pkd;
        for (uint32_t q = T.gstart[gid]; q < T.gstart[gid + 1]; ++q) {
            const uint32_t i = T.mem[q];
            auto p = pk->particles[i];
            const auto r = p.position();
            double X[3];
            for (int d = 0; d < 3; ++d) X[d] = to_frame(r[d], in.dCenter[d], L);
            if (S.M.empty())
                for (int d = 0; d < 3; ++d) anchor[d] = X[d];
            Member m;
            for (int d = 0; d < 3; ++d) m.dx[d] = float(periodic(X[d] - anchor[d], L));
            const auto& v = p.velocity();
            for (int d = 0; d < 3; ++d) m.v[d] = float(v[d] * in.dVelFac);
            m.pot = in.bPot ? float(p.potential() * in.dPotFac) : 0.0f;
            m.oldkey = p.halo_key();
            m.id = p.order();
            m.thr = t;
            m.idx = i;
            S.M.push_back(m);
        }
    };
    int hthr, hidx;
    home_of(ord, hthr, hidx);
    gather(hthr, hidx);
    for (int64_t q = G.pstart[ord]; q < G.pstart[ord + 1]; ++q) gather(G.plist[q].first, G.plist[q].second);
    const int64_t N = int64_t(S.M.size());
    if (N != int64_t(G.gn[ord])) fail("a group's gathered members differ from its size");
    // FOF centre of mass and mean velocity (all members)
    Draft fofd{N, {0, 0, 0}, {0, 0, 0}, 0};
    {
        double sx[3] = {0, 0, 0}, sv[3] = {0, 0, 0};
        for (const auto& m : S.M)
            for (int d = 0; d < 3; ++d) {
                sx[d] += m.dx[d];
                sv[d] += m.v[d];
            }
        for (int d = 0; d < 3; ++d) {
            fofd.xcm[d] = sx[d] / N;
            fofd.vfof[d] = sv[d] / N;
        }
    }
    std::vector<Draft> D{fofd};
    S.hostOf.assign(N, 0);
    if (in.dSplitLL > 0 && N >= 2 * int64_t(in.nMin)) split_group(in, S, D);
    const int nh = int(D.size());
    // members of each host
    std::vector<int64_t> hs(nh + 1, 0);
    for (int64_t k = 0; k < N; ++k) ++hs[S.hostOf[k] + 1];
    for (int j = 0; j < nh; ++j) hs[j + 1] += hs[j];
    S.order.resize(N);
    {
        std::vector<int64_t> fill(hs.begin(), hs.end() - 1);
        for (int64_t k = 0; k < N; ++k) S.order[fill[S.hostOf[k]]++] = int32_t(k);
    }
    const double rhom = in.dOmega0 * RHO_CRIT;
    for (int j = 0; j < nh; ++j) {
        if (hs[j + 1] - hs[j] != D[j].n) fail("a host's members differ from its length");
        Host h{};
        h.ord = ord;
        h.j = j;
        h.g = -1;
        h.length = D[j].n;
        h.flags = D[j].flags;
        h.prog = h.pid = h.upid = -1;
        h.phimin = DBL_MAX;
        for (int d = 0; d < 3; ++d) {
            h.xcm[d] = anchor[d] + D[j].xcm[d];
            h.vfof[d] = D[j].vfof[d];
        }
        // centre: shrinking sphere over the host's members, from its centre of mass and R0 = 2.5 R200b(N)
        h.rsearch = 2.5 * std::cbrt(3 * h.length * mp / (4 * M_PI * 200 * rhom));
        double c[3] = {D[j].xcm[0], D[j].xcm[1], D[j].xcm[2]}, R = h.rsearch;
        const double nstop = std::max(h.length / 100.0, double(SHRINK_NMIN));
        for (int it = 0; it < 60; ++it) {
            double s[3] = {0, 0, 0}, n = 0;
            for (int64_t q = hs[j]; q < hs[j + 1]; ++q) {
                const auto& m = S.M[S.order[q]];
                const double dx = m.dx[0] - c[0], dy = m.dx[1] - c[1], dz = m.dx[2] - c[2];
                if (dx * dx + dy * dy + dz * dz < R * R) {
                    s[0] += dx;
                    s[1] += dy;
                    s[2] += dz;
                    n += 1;
                }
            }
            if (n < nstop) break;
            for (int d = 0; d < 3; ++d) c[d] += s[d] / n;
            R *= 0.85;
        }
        for (int d = 0; d < 3; ++d) h.cen[d] = anchor[d] + c[d];
        // lowest potential (stage 3), link pairs (stage 2), and the host's key
        S.keys.clear();
        for (int64_t q = hs[j]; q < hs[j + 1]; ++q) {
            const auto& m = S.M[S.order[q]];
            if (in.bPot && m.pot < h.phimin) h.phimin = m.pot;
            if (key_ok(m.oldkey, in)) S.keys.push_back(m.oldkey);
        }
        std::sort(S.keys.begin(), S.keys.end());
        for (size_t a = 0; a < S.keys.size();) {
            size_t b = a;
            while (b < S.keys.size() && S.keys[b] == S.keys[a]) ++b;
            ts.pairs.push_back({S.keys[a], j, ord, int64_t(b - a)});
            a = b;
        }
        // final for the main host (g = ord); for a split host its index in the group until phase KEYS
        const uint32_t nk = j == 0 ? make_key(in.iSlot, 0, ord) : (uint32_t(in.iSlot) << 30) | (1u << 29) | uint32_t(j);
        for (int64_t q = hs[j]; q < hs[j + 1]; ++q) {
            const auto& m = S.M[S.order[q]];
            G.T[m.thr].pkd->particles[m.idx].halo_key() = nk;
        }
        ts.hosts.push_back(h);
    }
    st.n[2] += nh;
    st.n[3] += nh - 1;
}

/* ------------------------------------------------------------------ stage 4: spherical overdensities */

// calls f(particle, dx[3] Mpc/h, r^2) for every particle of every thread within R (Mpc/h) of cen (periodic)
template <class F>
void ball(const double cen[3], double R, const ServiceHaloOTF::input& in, Scratch& S, uint64_t& nvisit, F&& f) {
    const double L = in.L, Rb = R / L, R2b = Rb * Rb, R2 = R * R;
    double cb[3];
    for (int d = 0; d < 3; ++d) cb[d] = wrap(cen[d], L) / L - 0.5 + in.dCenter[d];
    for (int t = 0; t < G.nThreads; ++t) {
        PKD pk = G.T[t].pkd;
        if (pk->Local() == 0) continue;
        for (int sx = -1; sx <= 1; ++sx)
            for (int sy = -1; sy <= 1; ++sy)
                for (int sz = -1; sz <= 1; ++sz) {
                    blitz::TinyVector<double, 3> cv(cb[0] + sx, cb[1] + sy, cb[2] + sz);
                    auto kdn = pk->tree[ROOT];
                    if (kdn->bound().mindist(cv) > R2b) continue;
                    auto& stack = S.stack;
                    stack.clear();
                    while (true) {
                        if (kdn->bound().mindist(cv) <= R2b) {
                            if (kdn->is_cell()) {
                                stack.push_back(kdn->rchild());
                                kdn = pk->tree[kdn->lchild()];
                                continue;
                            }
                            for (int pj = kdn->lower(); pj <= kdn->upper(); ++pj) {
                                auto p = pk->particles[pj];
                                const auto r = p.position();
                                const double dx[3] = {(r[0] - cv[0]) * L, (r[1] - cv[1]) * L, (r[2] - cv[2]) * L};
                                const double r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];
                                ++nvisit;
                                if (r2 < R2) f(p, dx, r2);
                            }
                        }
                        if (stack.empty()) break;
                        kdn = pk->tree[stack.back()];
                        stack.pop_back();
                    }
                }
    }
}

double klypin_c(double ratio2) {
    // solve 0.216 c / f(c) = (Vmax / Vvir)^2 for c >= 2.163 (Rockstar rs_klypin)
    auto gk = [](double c) { return 0.216 * c / (std::log(1 + c) - c / (1 + c)); };
    double lo = 2.163, hi = 1e4;
    if (ratio2 <= gk(lo)) return lo;
    if (ratio2 >= gk(hi)) return hi;
    for (int i = 0; i < 100; ++i) {
        const double mid = std::sqrt(lo * hi);
        if (gk(mid) < ratio2) lo = mid;
        else hi = mid;
    }
    return std::sqrt(lo * hi);
}

void so_host(Host& h, const ServiceHaloOTF::input& in, Scratch& S, HaloOTFStats& st) {
    const double mp = in.dMass, a = in.a, a3 = a * a * a, Om = in.dOmega0;
    const double Oma = Om / a3 / (Om / a3 + 1 - Om), xx = Oma - 1, rhom = Om * RHO_CRIT;
    const double thr[NSO] = {200 * rhom, (18 * M_PI * M_PI + 82 * xx - 39 * xx * xx) / Oma * rhom, 200 * rhom / Oma, 500 * rhom / Oma, 2500 * rhom / Oma};
    const uint32_t cur = uint32_t(in.iSlot), own = make_key(in.iSlot, h.j > 0, h.g);
    const bool excl = in.bSOExcl;
    // pass 1: log radial counts within R_search
    {
        const double R = h.rsearch, lr0 = std::log10(R) - DEX;
        double cnt[NB + 1] = {};
        ball(h.cen, R, in, S, st.n[5], [&](auto& p, const double* dx, double r2) {
            if (excl && other_halo(p.halo_key(), cur, own)) return;
            const double lr = 0.5 * std::log10(r2 > 0 ? r2 : 1e-300);
            int bin = lr < lr0 ? 0 : int(std::floor((lr - lr0) / DEX * NB)) + 1;
            if (bin > NB) bin = NB;
            cnt[bin] += 1;
        });
        double rk[NB + 1], cum[NB + 1], dens[NB + 1], acc = 0;
        for (int j = 0; j <= NB; ++j) {
            rk[j] = R * std::pow(10, -DEX + DEX * j / NB);
            acc += cnt[j];
            cum[j] = acc;
            dens[j] = cum[j] * mp / (4.0 / 3 * M_PI * rk[j] * rk[j] * rk[j]);
        }
        for (int t = 0; t < NSO; ++t) {
            h.rad[t] = h.mass[t] = 0;
            int jj = -1;
            for (int j = NB; j >= 0; --j)
                if (dens[j] >= thr[t] && cum[j] >= 2) {
                    jj = j;
                    break;
                }
            if (jj < 0) continue;
            if (jj == NB) {
                h.rad[t] = rk[NB];
                h.flags |= int64_t(1) << t;
            }
            else {
                const double f = (std::log(thr[t]) - std::log(dens[jj])) / (std::log(dens[jj + 1]) - std::log(dens[jj]));
                h.rad[t] = std::exp(std::log(rk[jj]) + f * (std::log(rk[jj + 1]) - std::log(rk[jj])));
            }
            h.mass[t] = thr[t] * 4.0 / 3 * M_PI * h.rad[t] * h.rad[t] * h.rad[t];
        }
        h.vmax = h.rvmax = 0;
        for (int j = 1; j <= NB; ++j) {
            if (rk[j] > h.rad[1]) break;
            const double v2 = G_NEWTON * cum[j] * mp / (a * rk[j]);
            if (v2 > h.vmax * h.vmax) {
                h.vmax = std::sqrt(v2);
                h.rvmax = rk[j];
            }
        }
    }
    // pass 1b: each SO radius refined with NB2 linear bins over [0.8, 1.2] x the estimate; M(r) = thr 4/3 pi r^3
    // solved within the crossing bin, the enclosed count linear in r^3
    {
        double rmax = 0;
        for (int t = 0; t < NSO; ++t) rmax = std::max(rmax, h.rad[t]);
        if (rmax > 0) {
            double cnt[NSO][NB2 + 1] = {};
            const double r0s[NSO] = {h.rad[0], h.rad[1], h.rad[2], h.rad[3], h.rad[4]};
            ball(h.cen, 1.2 * rmax, in, S, st.n[5], [&](auto& p, const double* dx, double r2) {
                if (excl && other_halo(p.halo_key(), cur, own)) return;
                const double rr = std::sqrt(r2);
                for (int t = 0; t < NSO; ++t) {
                    const double r0 = r0s[t];
                    if (r0 <= 0) continue;
                    const double u = (rr / r0 - 0.8) / 0.4 * NB2; // edge e at r0 (0.8 + 0.4 e / NB2)
                    if (u > NB2) continue;
                    const int e = u < 0 ? 0 : int(std::ceil(u)); // counted below every edge >= rr
                    cnt[t][e] += 1;
                }
            });
            for (int t = 0; t < NSO; ++t) {
                const double r0 = r0s[t];
                if (r0 <= 0 || (h.flags & (int64_t(1) << t))) continue;
                double cum[NB2 + 1], re[NB2 + 1], acc = 0;
                for (int e = 0; e <= NB2; ++e) {
                    acc += cnt[t][e];
                    cum[e] = acc; // particles with r <= re[e]
                    re[e] = r0 * (0.8 + 0.4 * e / NB2);
                }
                int last = -1;
                for (int e = NB2; e >= 0; --e)
                    if (cum[e] >= 2 && cum[e] * mp >= thr[t] * 4.0 / 3 * M_PI * re[e] * re[e] * re[e]) {
                        last = e;
                        break;
                    }
                if (last < 0 || last == NB2) continue; // crossing outside the window: keep pass 1
                const double v0 = re[last] * re[last] * re[last], v1 = re[last + 1] * re[last + 1] * re[last + 1];
                const double c0 = cum[last] * mp, c1 = cum[last + 1] * mp, kk = 4.0 / 3 * M_PI * thr[t];
                const double slope = (c1 - c0) / (v1 - v0);
                double v = (c0 - slope * v0) / (kk - slope);
                if (!(v >= v0)) v = v0; // the root is in [v0, v1]: outside only by rounding
                else if (!(v <= v1)) v = v1;
                h.rad[t] = std::cbrt(v);
                h.mass[t] = kk * v;
            }
        }
        h.rs = 0;
        if (h.rad[1] > 0 && h.vmax > 0) {
            const double vvir2 = G_NEWTON * h.mass[1] / (a * h.rad[1]);
            h.rs = h.rad[1] / klypin_c(h.vmax * h.vmax / vvir2);
        }
    }
    // pass 2: the core velocity (within 0.1 Rvir) and Rockstar's moments within Rvir (no unbinding)
    {
        const double rv = h.rad[1], rc = rv > 0 ? 0.1 * rv : 0.1 * h.rad[0], rmax = std::max(rv, rc);
        int64_t nv = 0, nm = 0;
        double vs[3] = {0, 0, 0}, m[10 + NHALF] = {};
        if (rmax > 0)
            ball(h.cen, rmax, in, S, st.n[5], [&](auto& p, const double* dx, double r2) {
                if (excl && other_halo(p.halo_key(), cur, own)) return;
                const auto& pv = p.velocity();
                const double vx = pv[0] * in.dVelFac, vy = pv[1] * in.dVelFac, vz = pv[2] * in.dVelFac;
                if (r2 < rc * rc) {
                    ++nv;
                    vs[0] += vx;
                    vs[1] += vy;
                    vs[2] += vz;
                }
                if (r2 < rv * rv) {
                    ++nm;
                    m[0] += vx;
                    m[1] += vy;
                    m[2] += vz;
                    m[3] += vx * vx + vy * vy + vz * vz;
                    m[4] += dx[0];
                    m[5] += dx[1];
                    m[6] += dx[2];
                    m[7] += dx[1] * vz - dx[2] * vy;
                    m[8] += dx[2] * vx - dx[0] * vz;
                    m[9] += dx[0] * vy - dx[1] * vx;
                    const int hb = int(std::sqrt(r2 / (rv * rv)) * NHALF);
                    m[10 + (hb < NHALF ? hb : NHALF - 1)] += 1;
                }
            });
        for (int d = 0; d < 3; ++d) h.vel[d] = nv > 0 ? vs[d] / nv : h.vfof[d];
        h.vrms = h.xoff = h.voff = h.rhalf = 0;
        h.J[0] = h.J[1] = h.J[2] = 0;
        if (nm > 0) {
            const double n = double(nm);
            const double vm[3] = {m[0] / n, m[1] / n, m[2] / n}, xm[3] = {m[4] / n, m[5] / n, m[6] / n};
            const double var = m[3] / n - (vm[0] * vm[0] + vm[1] * vm[1] + vm[2] * vm[2]);
            h.vrms = var > 0 ? std::sqrt(var) : 0;
            h.xoff = std::sqrt(xm[0] * xm[0] + xm[1] * xm[1] + xm[2] * xm[2]);
            const double dv[3] = {vm[0] - h.vel[0], vm[1] - h.vel[1], vm[2] - h.vel[2]};
            h.voff = std::sqrt(dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2]);
            const double* vc = h.vel; // sum dx x (v - vc) = sum dx x v - (sum dx) x vc; Rockstar: m a
            h.J[0] = mp * a * (m[7] - (m[5] * vc[2] - m[6] * vc[1]));
            h.J[1] = mp * a * (m[8] - (m[6] * vc[0] - m[4] * vc[2]));
            h.J[2] = mp * a * (m[9] - (m[4] * vc[1] - m[5] * vc[0]));
            const double half = 0.5 * n;
            double cum = 0;
            for (int j = 0; j < NHALF; ++j) {
                const double c = m[10 + j];
                if (cum + c >= half && c > 0) {
                    h.rhalf = rv * (j + (half - cum) / c) / NHALF;
                    break;
                }
                cum += c;
            }
        }
    }
}

/* ------------------------------------------------------------------ master: host rule, links, tables */

// Rockstar's host rule: pid = the least massive halo whose Rvir holds the centre and that is more massive (Mvir;
// equal mass: lower g), upid the most massive; flags bit 12 (FastPM host_rule, serial)
void host_rule(double L, uint64_t& nsub, uint64_t& nss) {
    const int64_t nH = G.nH;
    double cs = std::max(L / 2048, 0.25);
    int64_t nc = int64_t(L / cs);
    if (nc < 1) nc = 1;
    cs = L / nc;
    struct C {
        int64_t key, g;
        double x[3];
    };
    std::vector<C> ch(nH);
    for (int64_t g = 0; g < nH; ++g) {
        Host& h = *G.H[g];
        h.pid = h.upid = -1;
        C& c = ch[g];
        c.g = g;
        int64_t ic[3];
        for (int d = 0; d < 3; ++d) {
            c.x[d] = wrap(h.cen[d], L);
            ic[d] = std::min(int64_t(c.x[d] / cs), nc - 1);
        }
        c.key = (ic[0] * nc + ic[1]) * nc + ic[2];
    }
    std::sort(ch.begin(), ch.end(), [](const C& a, const C& b) { return a.key < b.key || (a.key == b.key && a.g < b.g); });
    std::vector<double> pm(nH, DBL_MAX), um(nH, -1);
    std::vector<int64_t> pg(nH, -1), ug(nH, -1);
    for (int64_t gp = 0; gp < nH; ++gp) {
        const Host& P = *G.H[gp];
        const double m = P.mass[1], r = P.rad[1];
        if (!(r > 0 && m > 0)) continue;
        double x[3];
        int64_t lo[3], hi[3];
        for (int d = 0; d < 3; ++d) {
            x[d] = wrap(P.cen[d], L);
            lo[d] = int64_t(std::floor((x[d] - r) / cs));
            hi[d] = int64_t(std::floor((x[d] + r) / cs));
            if (hi[d] - lo[d] >= nc) {
                lo[d] = 0;
                hi[d] = nc - 1;
            }
        }
        for (int64_t i = lo[0]; i <= hi[0]; ++i)
            for (int64_t j = lo[1]; j <= hi[1]; ++j)
                for (int64_t l = lo[2]; l <= hi[2]; ++l) {
                    const int64_t key = (((i % nc + nc) % nc) * nc + ((j % nc + nc) % nc)) * nc + ((l % nc + nc) % nc);
                    auto b = std::lower_bound(ch.begin(), ch.end(), key, [](const C& c, int64_t k) { return c.key < k; }) - ch.begin();
                    for (; b < nH && ch[b].key == key; ++b) {
                        const C& c = ch[b];
                        if (c.g == gp) continue;
                        const double cm = G.H[c.g]->mass[1];
                        if (!(m > cm || (m == cm && gp < c.g))) continue;
                        double r2 = 0;
                        for (int d = 0; d < 3; ++d) {
                            const double dx = periodic(c.x[d] - x[d], L);
                            r2 += dx * dx;
                        }
                        if (r2 >= r * r) continue;
                        if (m < pm[b] || (m == pm[b] && gp > pg[b])) {
                            pm[b] = m;
                            pg[b] = gp;
                        }
                        if (m > um[b] || (m == um[b] && gp < ug[b])) {
                            um[b] = m;
                            ug[b] = gp;
                        }
                    }
                }
    }
    nsub = nss = 0;
    for (int64_t b = 0; b < nH; ++b) {
        if (pg[b] < 0) continue;
        Host& h = *G.H[ch[b].g];
        h.pid = pg[b];
        h.upid = ug[b];
        h.flags |= int64_t(1) << 12;
        ++nsub;
        if (h.flags & (int64_t(1) << 9)) ++nss;
    }
}

struct LinkRow {
    int64_t prev, desc, n, main;
};

// FastPM stage 2 (without tracked cores and the fragment step): the descendant of an old halo is the new halo
// receiving most of its particles; an old halo from before the previous output only if it has none yet. The main
// progenitor of a new halo is the old halo giving it most particles among those choosing it.
void links(const ServiceHaloOTF::input& in, std::vector<LinkRow>& rows) {
    struct LP {
        uint32_t oldkey;
        int64_t g, n;
    };
    std::vector<LP> lp;
    for (auto& T : G.T)
        for (const auto& pr : T.pairs) lp.push_back({pr.oldkey, pr.j == 0 ? pr.ord : G.nG + G.splitoff[pr.ord] + pr.j - 1, pr.n});
    std::sort(lp.begin(), lp.end(), [](const LP& a, const LP& b) { return a.oldkey < b.oldkey || (a.oldkey == b.oldkey && a.g < b.g); });
    const int snap = in.iSnap;
    for (size_t a = 0; a < lp.size();) {
        size_t b = a, best = a;
        int64_t nbest = -1;
        for (; b < lp.size() && lp[b].oldkey == lp[a].oldkey; ++b)
            if (lp[b].n > nbest) {
                nbest = lp[b].n;
                best = b;
            }
        const uint32_t k0 = lp[a].oldkey;
        const int sl = int(k0 >> 30);
        const int64_t prev = key_idx(k0);
        const int age = snap - G.snapof[sl];
        const int64_t prevID = (int64_t(G.snapof[sl]) << 32) | prev;
        const bool locok = prev >= 0 && prev < G.nown[sl] && int64_t(G.hasdesc[sl].size()) == G.nown[sl];
        const bool eligible = locok && !(age > 1 && G.hasdesc[sl][prev]);
        if (eligible) G.hasdesc[sl][prev] = 1;
        for (size_t c = a; c < b; ++c) {
            if (age > 1 && !eligible) continue; // the leftovers of an old halo that has a descendant
            const bool isdesc = eligible && c == best;
            rows.push_back({prevID, (int64_t(snap) << 32) | lp[c].g, lp[c].n, isdesc ? 1 : 0});
            if (!isdesc) continue;
            Host& h = *G.H[lp[c].g];
            ++h.nprog;
            if (lp[c].n > h.prog_n || (lp[c].n == h.prog_n && prevID < h.prog)) {
                h.prog_n = lp[c].n;
                h.prog = prevID;
            }
        }
        a = b;
    }
}

struct Col {
    const char* name;
    char type; // 'q' int64, 'f' float32
};
char* put_q(char* b, int64_t v) {
    std::memcpy(b, &v, 8);
    return b + 8;
}
char* put_f(char* b, double v) {
    const float f = float(v);
    std::memcpy(b, &f, 4);
    return b + 4;
}
// halo_table_io binary (FastPM write_table): header lines, "#SAHYADRI-BINARY v1 rows=N dtype=[...]", the rows;
// written to path.part and renamed
void write_table(const std::string& path, const std::string& header, const std::vector<Col>& cols, const std::vector<char>& rows, int64_t nrows) {
    std::string h = header + "#SAHYADRI-BINARY v1 rows=" + std::to_string(nrows) + " dtype=[";
    for (size_t c = 0; c < cols.size(); ++c) h += std::string(c ? ", " : "") + "[\"" + cols[c].name + "\", \"" + (cols[c].type == 'q' ? "<i8" : "<f4") + "\"]";
    h += "]\n";
    const std::string part = path + ".part";
    FILE* fp = std::fopen(part.c_str(), "wb");
    if (!fp) throw std::runtime_error("HaloOTF: cannot write " + part);
    bool ok = std::fwrite(h.data(), 1, h.size(), fp) == h.size();
    if (!rows.empty()) ok = ok && std::fwrite(rows.data(), 1, rows.size(), fp) == rows.size();
    ok = (std::fclose(fp) == 0) && ok;
    if (!ok || std::rename(part.c_str(), path.c_str()) != 0) throw std::runtime_error("HaloOTF: cannot write " + path);
}

void write_fofso(const ServiceHaloOTF::input& in, const std::string& dir, double dLL) {
    const std::vector<Col> cols = {
        {"haloID", 'q'},       {"Nfof", 'q'},   {"x", 'f'},     {"y", 'f'},     {"z", 'f'},      {"vx", 'f'},      {"vy", 'f'},
        {"vz", 'f'},           {"x_cm", 'f'},   {"y_cm", 'f'},  {"z_cm", 'f'},  {"vx_fof", 'f'}, {"vy_fof", 'f'},  {"vz_fof", 'f'},
        {"Mfof", 'f'},         {"M200b", 'f'},  {"R200b", 'f'}, {"Mvir", 'f'},  {"Rvir", 'f'},   {"M200c", 'f'},   {"R200c", 'f'},
        {"M500c", 'f'},        {"R500c", 'f'},  {"Vmax", 'f'},  {"Rvmax", 'f'}, {"rs", 'f'},     {"phi_min", 'f'}, {"prog_haloID", 'q'},
        {"prog_nshared", 'q'}, {"n_prog", 'q'}, {"flags", 'q'}, {"pid", 'q'},   {"upid", 'q'},   {"M2500c", 'f'},  {"R2500c", 'f'},
        {"vrms", 'f'},         {"Xoff", 'f'},   {"Voff", 'f'},  {"Jx", 'f'},    {"Jy", 'f'},     {"Jz", 'f'},      {"Halfmass_Radius", 'f'}};
    size_t rs = 0;
    for (const auto& c : cols) rs += c.type == 'q' ? 8 : 4;
    const double L = in.L, mp = in.dMass;
    const int64_t snap = in.iSnap;
    std::vector<char> rows(rs * G.nH);
    for (int64_t g = 0; g < G.nH; ++g) {
        const Host& h = *G.H[g];
        char* b = rows.data() + g * rs;
        b = put_q(b, (snap << 32) | g);
        b = put_q(b, h.length);
        for (int d = 0; d < 3; ++d) b = put_f(b, wrap(h.cen[d], L));
        for (int d = 0; d < 3; ++d) b = put_f(b, h.vel[d]);
        for (int d = 0; d < 3; ++d) b = put_f(b, wrap(h.xcm[d], L));
        for (int d = 0; d < 3; ++d) b = put_f(b, h.vfof[d]);
        b = put_f(b, h.length * mp);
        b = put_f(b, h.mass[0]);
        b = put_f(b, h.rad[0] * 1000);
        b = put_f(b, h.mass[1]);
        b = put_f(b, h.rad[1] * 1000);
        b = put_f(b, h.mass[2]);
        b = put_f(b, h.rad[2] * 1000);
        b = put_f(b, h.mass[3]);
        b = put_f(b, h.rad[3] * 1000);
        b = put_f(b, h.vmax);
        b = put_f(b, h.rvmax * 1000);
        b = put_f(b, h.rs * 1000);
        b = put_f(b, h.phimin < DBL_MAX ? h.phimin : NAN);
        b = put_q(b, h.prog);
        b = put_q(b, h.prog_n);
        b = put_q(b, h.nprog);
        b = put_q(b, h.flags);
        b = put_q(b, h.pid >= 0 ? (snap << 32) | h.pid : -1);
        b = put_q(b, h.upid >= 0 ? (snap << 32) | h.upid : -1);
        b = put_f(b, h.mass[4]);
        b = put_f(b, h.rad[4] * 1000);
        b = put_f(b, h.vrms);
        b = put_f(b, h.xoff * 1000);
        b = put_f(b, h.voff);
        b = put_f(b, h.J[0]);
        b = put_f(b, h.J[1]);
        b = put_f(b, h.J[2]);
        b = put_f(b, h.rhalf * 1000);
    }
    char head[4096];
    std::snprintf(head, sizeof head,
                  "# pkdgrav3 on-the-fly halos (pkdgrav-coarse, the port of FastPM's halo_otf): FOF b = %g (>= %d particles), centre = shrinking "
                  "sphere over members (from the FOF centre of mass to < max(%d, Nfof/100) members), phi_min = lowest particle potential in the "
                  "group, spherical overdensity around the centre; a = %.6f, z = %.6f, particle mass %.6g Msun/h; positions Mpc/h (pkdgrav3 "
                  "frame), velocities km/s, masses Msun/h, radii kpc/h comoving; prog = main progenitor at the previous output; pid/upid = "
                  "least/most massive halo whose Rvir holds the centre (Rockstar host rule), -1 for hosts; within Rvir as Rockstar but all "
                  "particles (no unbinding): vrms about the mean velocity, Xoff (kpc/h) / Voff = offset of the mean position / velocity from "
                  "the centre / core velocity (vx, vy, vz: within 0.1 Rvir), J = m a sum dx x (v - v_core) in Msun/h Mpc/h km/s (physical), "
                  "Halfmass_Radius (kpc/h) holding half the particles\n#",
                  dLL, in.nMin, SHRINK_NMIN, in.a, 1 / in.a - 1, mp);
    std::string header = head;
    for (const auto& c : cols) header += std::string(" ") + c.name;
    header += "\n";
    write_table(dir + "/out_" + std::to_string(snap) + ".fofso", header, cols, rows, G.nH);
}

void write_links(const ServiceHaloOTF::input& in, const std::string& dir, const std::vector<LinkRow>& L) {
    const std::vector<Col> cols = {{"prog_haloID", 'q'}, {"desc_haloID", 'q'}, {"nshared", 'q'}, {"is_main_desc", 'q'}};
    std::vector<char> rows(32 * L.size());
    for (size_t a = 0; a < L.size(); ++a) {
        char* b = rows.data() + 32 * a;
        b = put_q(b, L[a].prev);
        b = put_q(b, L[a].desc);
        b = put_q(b, L[a].n);
        b = put_q(b, L[a].main);
    }
    char head[512];
    std::snprintf(head, sizeof head,
                  "# pkdgrav3 on-the-fly merger links: particles of halo prog_haloID (previous output) in halo desc_haloID (output %d); "
                  "is_main_desc = 1 for the descendant receiving most of them\n# prog_haloID desc_haloID nshared is_main_desc\n",
                  in.iSnap);
    write_table(dir + "/out_" + std::to_string(in.iSnap) + ".links", head, cols, rows, int64_t(L.size()));
}

/* ------------------------------------------------------------------ phases on each thread */

void phase_index(PKD pkd, const ServiceHaloOTF::input& in, ThreadState& ts, HaloOTFStats& st) {
    ts.pkd = pkd;
    const int self = pkd->Self();
    const int nL = pkd->Local();
    if (in.bFirst)
        for (int i = 0; i < nL; ++i) pkd->particles[i].halo_key() = 0;
    if (!pkd->ga || pkd->nGroups < 1) fail("no FOF groups (NewFof must run first)");
    const uint32_t nGa = uint32_t(pkd->nGroups);
    ts.gstart.assign(nGa + 1, 0);
    for (int i = 0; i < nL; ++i) {
        const uint32_t g = uint32_t(pkd->particles[i].group());
        if (g >= nGa) fail("a particle's group is outside the group table");
        if (g) ++ts.gstart[g + 1];
    }
    for (uint32_t g = 0; g < nGa; ++g) ts.gstart[g + 1] += ts.gstart[g];
    ts.mem.resize(ts.gstart[nGa]);
    {
        std::vector<uint32_t> fill(ts.gstart.begin(), ts.gstart.end() - 1);
        for (int i = 0; i < nL; ++i) {
            const uint32_t g = uint32_t(pkd->particles[i].group());
            if (g) ts.mem[fill[g]++] = uint32_t(i);
        }
    }
    ts.homeN.clear();
    ts.pieces.clear();
    ts.hosts.clear();
    ts.pairs.clear();
    for (int gid = 1; gid <= pkd->nLocalGroups; ++gid) {
        const auto& e = pkd->ga[gid];
        if (e.id.iPid != self || e.id.iIndex != gid) fail("a home group is not at its own index");
        ts.homeN.push_back(e.nTotal);
    }
    for (int gid = pkd->nLocalGroups + 1; gid < pkd->nGroups; ++gid) {
        const auto& e = pkd->ga[gid];
        if (e.id.iPid == self) fail("a remote group entry points to this thread");
        ts.pieces.push_back({e.id.iPid, e.id.iIndex, gid});
    }
    st.n[0] = ts.mem.size();
    st.n[1] = ts.homeN.size();
}

void phase_keys(PKD pkd, const ServiceHaloOTF::input& in, HaloOTFStats& st) {
    const uint32_t cur = uint32_t(in.iSlot);
    const int ngap = ngap_of(in);
    for (int i = 0; i < pkd->Local(); ++i) {
        auto p = pkd->particles[i];
        auto& k = p.halo_key();
        const uint32_t g = uint32_t(p.group());
        if (g) {
            if ((k >> 30) == cur && ((k >> 29) & 1)) {
                const int64_t ord = ord_of(pkd, g);
                k = make_key(in.iSlot, 1, G.nG + G.splitoff[ord] + int64_t(k & 0x0fffffffu) - 1);
                ++st.n[6];
            }
        }
        else if (k != 0) { // FastPM: a key that would be older than ngap outputs at the next one is cleared
            const int sl = int(k >> 30), age = in.iSnap - G.snapof[sl];
            if (!G.valid[sl] || age >= ngap || age < 1) {
                k = 0;
                ++st.n[7];
            }
        }
    }
}

} // namespace

int ServiceHaloOTF::Service(PST pst, void* vin, int nIn, void* vout, int nOut) {
    const auto& in = *static_cast<input*>(vin);
    auto& out = *static_cast<output*>(vout);
    std::memset(&out, 0, sizeof(out));
    auto pkd = pst->plcl->pkd;
    const int self = pkd->Self();
    if (self < 0 || self >= G.nThreads) fail("thread index outside the registry (one process only)");
    ThreadState& ts = G.T[self];
    const double t0 = now();
    switch (in.iPhase) {
    case PHASE_INDEX:
        phase_index(pkd, in, ts, out);
        break;
    case PHASE_GROUPS:
        for (size_t q; (q = G.next.fetch_add(1)) < G.queue.size();) process_group(G.queue[q], in, ts, out);
        out.n[4] = ts.pairs.size();
        break;
    case PHASE_KEYS:
        phase_keys(pkd, in, out);
        break;
    case PHASE_SO:
        for (size_t q; (q = G.next.fetch_add(1)) < G.queue.size();) so_host(*G.H[G.queue[q]], in, ts.sc, out);
        break;
    case PHASE_CLEAR:
        for (int i = 0; i < pkd->Local(); ++i) pkd->particles[i].set_group(0);
        pkd->ga = nullptr; // gravity writes into pkd->ga[group] while it is set
        pkd->nGroups = pkd->nLocalGroups = 0;
        break;
    default:
        fail("unknown phase");
    }
    out.tmax[in.iPhase] = out.tsum[in.iPhase] = now() - t0;
    return sizeof(output);
}

namespace haloOTF {

void begin(int nThreads) {
    G.nThreads = nThreads;
    G.T.resize(nThreads);
}

void after_index(uint64_t* nGroups, uint64_t* nPieces) {
    const int nT = G.nThreads;
    G.goff.assign(nT + 1, 0);
    for (int t = 0; t < nT; ++t) G.goff[t + 1] = G.goff[t] + int64_t(G.T[t].homeN.size());
    G.nG = G.goff[nT];
    G.gn.resize(G.nG);
    for (int t = 0; t < nT; ++t)
        for (size_t k = 0; k < G.T[t].homeN.size(); ++k) G.gn[G.goff[t] + k] = G.T[t].homeN[k];
    G.pstart.assign(G.nG + 1, 0);
    for (int t = 0; t < nT; ++t)
        for (const auto& pc : G.T[t].pieces) {
            if (pc.home < 0 || pc.home >= nT || pc.homeIdx < 1 || pc.homeIdx > int64_t(G.T[pc.home].homeN.size())) fail("a piece points to no home group");
            ++G.pstart[G.goff[pc.home] + pc.homeIdx];
        }
    for (int64_t o = 0; o < G.nG; ++o) G.pstart[o + 1] += G.pstart[o];
    G.plist.resize(G.pstart[G.nG]);
    {
        std::vector<int64_t> fill(G.pstart.begin(), G.pstart.end() - 1);
        for (int t = 0; t < nT; ++t)
            for (const auto& pc : G.T[t].pieces) G.plist[fill[G.goff[pc.home] + pc.homeIdx - 1]++] = {t, pc.gid};
    }
    for (int64_t o = 0; o < G.nG; ++o) { // every member is found once: home part + pieces = the FOF total
        int thr, idx;
        home_of(o, thr, idx);
        int64_t n = G.T[thr].gstart[idx + 1] - G.T[thr].gstart[idx];
        for (int64_t q = G.pstart[o]; q < G.pstart[o + 1]; ++q) {
            const auto& T = G.T[G.plist[q].first];
            n += T.gstart[G.plist[q].second + 1] - T.gstart[G.plist[q].second];
        }
        if (n != int64_t(G.gn[o])) fail("the pieces of a group do not add up to its size");
    }
    G.queue.resize(G.nG);
    std::iota(G.queue.begin(), G.queue.end(), 0);
    std::sort(G.queue.begin(), G.queue.end(), [](int64_t a, int64_t b) { return G.gn[a] > G.gn[b] || (G.gn[a] == G.gn[b] && a < b); });
    G.next = 0;
    *nGroups = G.nG;
    *nPieces = G.plist.size();
}

uint64_t after_groups() {
    std::vector<int64_t> nsplit(G.nG, 0);
    for (auto& T : G.T)
        for (const auto& h : T.hosts)
            if (h.j > 0) ++nsplit[h.ord];
    G.splitoff.assign(G.nG, 0);
    int64_t tot = 0;
    for (int64_t o = 0; o < G.nG; ++o) {
        G.splitoff[o] = tot;
        tot += nsplit[o];
    }
    G.nH = G.nG + tot;
    if (G.nH >= (int64_t(1) << 28) - 1) throw std::runtime_error("HaloOTF: the halos do not fit the 28-bit index of the keys");
    G.H.assign(G.nH, nullptr);
    for (auto& T : G.T)
        for (auto& h : T.hosts) {
            h.g = h.j == 0 ? h.ord : G.nG + G.splitoff[h.ord] + h.j - 1;
            if (G.H[h.g]) fail("two hosts with one index");
            G.H[h.g] = &h;
        }
    for (int64_t g = 0; g < G.nH; ++g)
        if (!G.H[g]) fail("a halo index without a host");
    G.queue.resize(G.nH);
    std::iota(G.queue.begin(), G.queue.end(), 0);
    std::sort(G.queue.begin(), G.queue.end(),
              [](int64_t a, int64_t b) { return G.H[a]->length > G.H[b]->length || (G.H[a]->length == G.H[b]->length && a < b); });
    G.next = 0;
    return G.nH;
}

Summary finish(const ServiceHaloOTF::input& in, const std::string& dir, double dLL) {
    Summary s{};
    double t0 = now();
    host_rule(in.L, s.nSub, s.nSubSplit);
    s.tHostRule = now() - t0;
    t0 = now();
    std::vector<LinkRow> rows;
    links(in, rows);
    s.tLinks = now() - t0;
    t0 = now();
    write_fofso(in, dir, dLL);
    if (!rows.empty() || G.have_prev) write_links(in, dir, rows);
    s.tWrite = now() - t0;
    s.nHosts = G.nH;
    s.nSplit = G.nH - G.nG;
    s.nLinks = rows.size();
    for (int64_t g = 0; g < G.nH; ++g) s.nWithProg += G.H[g]->prog >= 0;
    // link state of this output (FastPM: after the links, which use the state of the earlier ones)
    const int sl = in.iSlot;
    G.valid[sl] = 1;
    G.snapof[sl] = in.iSnap;
    G.nown[sl] = G.nH;
    G.hasdesc[sl].assign(G.nH, 0);
    G.have_prev = true;
    return s;
}

void end() {
    for (auto& T : G.T) {
        std::vector<uint32_t>().swap(T.gstart);
        std::vector<uint32_t>().swap(T.mem);
        std::vector<uint32_t>().swap(T.homeN);
        std::vector<ThreadState::Piece>().swap(T.pieces);
        std::vector<Host>().swap(T.hosts);
        std::vector<Pair>().swap(T.pairs);
        T.sc = Scratch();
    }
    std::vector<int64_t>().swap(G.goff);
    std::vector<uint32_t>().swap(G.gn);
    std::vector<int64_t>().swap(G.pstart);
    std::vector<std::pair<int32_t, int32_t>>().swap(G.plist);
    std::vector<int64_t>().swap(G.queue);
    std::vector<int64_t>().swap(G.splitoff);
    std::vector<Host*>().swap(G.H);
}

} // namespace haloOTF
