// prover.cpp - exhaustive exact integer search for the local maximum of a two-party score table.
//
// INPUT   <test>.tab : name m K click bound, then the N x N integer table W (N = m*K, point = setting*K+outcome)
//         <test>.sym : candidate symmetries (permutations of the N points)
//
// SCORE   strategy f: every setting -> one of K outcomes or no-click.  S = settings answered by f, T = those answered by g.
//         I(f,g) = sum_{A in S, B in T} W[A,f(A)][B,g(B)] + click*(|S|+|T|)
//
// WHY THE SEARCH IS EXHAUSTIVE
//  (1) W is checked to be symmetric, so I(f,g) = I(g,f).
//  (2) For fixed f the best g splits setting by setting:
//         max_g I(f,g) = click*|S| + sum_B max(0, max_b r_B(b)),   r_B(b) = click + sum_{A in S} W[A,f(A)][B,b].
//  (3) Let I* be the global maximum and take an optimal pair (f,g) with |S|+|T| minimal.  If r_B(g(B)) <= 0 for some
//      B in T, dropping B from T would not lower I and would give a smaller pair - contradiction.  So r_B(g(B)) > 0
//      for all B in T.  The same holds with the parties exchanged, so by (1) we may take |S| <= |T|.
//      Hence some optimal f has   #{B : max_b r_B(b) > 0} >= |S|.   Only such f are searched ("pos >= s").
//      (switch  --nowlog  turns this restriction off.)
//  (4) Every candidate symmetry is re-verified here entry by entry (block preserving, W preserving).  Such a
//      permutation applied to f and g together preserves I, so S only has to run over one representative per orbit
//      of the induced permutation group on the subsets of settings.  The orbits are produced by marking all 2^m
//      subsets in a bitmap; the orbit sizes are summed and must give 2^m.
//  (5) For a fixed S the outcomes are searched by branch and bound.  A node holds for every A in S a set dom(A) of
//      outcomes still possible.  With maxw[A][B] = max entry of the (A,B) block and the penalty
//      P[A,a][B,b] = maxw[A][B] - W[A,a][B,b] >= 0,
//          L[B][b] = click + sum_{A in S} ( maxw[A][B] - min_{a in dom(A)} P[A,a][B,b] )
//      is an upper bound for r_B(b) for every f with f(A) in dom(A), so
//          U = click*|S| + sum_B max(0, max_b L[B][b])   and   pos = #{B : max_b L[B][b] > 0}
//      are upper bounds of the value of f and of its number of positive settings.  A node with U <= beta or pos < |S|
//      contains no solution.  An outcome a is removed from dom(A) if the node with f(A)=a has U <= beta or pos < |S|;
//      this is repeated until nothing changes.  When all domains are single outcomes L is exact, so U is the exact value.
//  (6) Outcome relabellings that fix every setting (the "kernel") are used inside a node: if H is the subgroup of the
//      kernel that fixes all outcomes chosen by branching so far, then only one outcome per H-orbit has to be tried for
//      the next setting, because h in H maps solutions of the node to solutions of the node with the same value.
//
// All quantities are integers; 16-bit lanes are used only after checking that the largest possible magnitude fits.
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <climits>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <mutex>
#include <numeric>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <thread>
#include <vector>
#if defined(__ARM_NEON) && !defined(NO_SIMD)
#include <arm_neon.h>
#define SIMD 1
#endif

using std::string;
using std::vector;
typedef std::chrono::steady_clock Clock;

[[noreturn]] static void die(const string& s) {
    fprintf(stderr, "FATAL: %s\n", s.c_str());
    exit(2);
}

struct Table {
    string name;
    int m = 0, K = 0, click = 0, bound = 0, N = 0;
    vector<int> W;
    int w(int p, int q) const { return W[(size_t)p * N + q]; }
};

static Table readTab(const string& fn) {
    std::ifstream in(fn);
    if (!in) die("cannot open " + fn);
    Table t;
    in >> t.name >> t.m >> t.K >> t.click >> t.bound;
    t.N = t.m * t.K;
    t.W.resize((size_t)t.N * t.N);
    for (auto& x : t.W)
        if (!(in >> x)) die("short table");
    return t;
}

typedef vector<int> Perm;

static bool verifyPerm(const Table& t, const Perm& p, bool fixSettings) {
    vector<char> seen(t.N, 0);
    for (int i = 0; i < t.N; i++) {
        if (p[i] < 0 || p[i] >= t.N || seen[p[i]]) return false;
        seen[p[i]] = 1;
        if (p[i] / t.K != p[(i / t.K) * t.K] / t.K) return false;      // blocks go to blocks
        if (fixSettings && p[i] / t.K != i / t.K) return false;
    }
    for (int i = 0; i < t.N; i++)
        for (int j = 0; j < t.N; j++)
            if (t.w(p[i], p[j]) != t.w(i, j)) return false;
    return true;
}

static void readSym(const string& fn, const Table& t, vector<Perm>& gens, vector<Perm>& ker) {
    std::ifstream in(fn);
    if (!in) die("cannot open " + fn);
    string line;
    std::getline(in, line);
    while (std::getline(in, line)) {
        std::istringstream is(line);
        string kind;
        is >> kind;
        Perm p(t.N);
        for (auto& x : p)
            if (!(is >> x)) die("short permutation");
        if (kind == "gen") {
            if (!verifyPerm(t, p, false)) die("a generator does not preserve the table");
            gens.push_back(p);
        } else if (kind == "ker" || kind == "pauli") {
            if (!verifyPerm(t, p, true)) die("a kernel element does not preserve the table");
            ker.push_back(p);
        }
    }
}

// closure of a set of permutations (as vectors) under composition
static vector<vector<int>> closure(const vector<vector<int>>& gens, int n, size_t limit) {
    vector<int> id(n);
    std::iota(id.begin(), id.end(), 0);
    std::set<vector<int>> seen{id};
    vector<vector<int>> all{id};
    for (size_t i = 0; i < all.size(); i++)
        for (auto& g : gens) {
            vector<int> v(n);
            for (int k = 0; k < n; k++) v[k] = g[all[i][k]];
            if (seen.insert(v).second) all.push_back(v);
            if (all.size() > limit) die("group too large");
        }
    return all;
}

struct OrbitRep {
    uint32_t S;
    uint64_t size;
};

static vector<OrbitRep> subsetOrbits(int m, const vector<vector<int>>& G) {
    const size_t g = G.size();
    vector<vector<uint32_t>> col(m, vector<uint32_t>(g));
    for (int e = 0; e < m; e++)
        for (size_t i = 0; i < g; i++) col[e][i] = 1u << G[i][e];
    const uint64_t total = 1ull << m;
    vector<uint64_t> mark((total + 63) / 64, 0);
    if (total < 64) mark[0] = ~((1ull << total) - 1);
    vector<OrbitRep> reps;
    vector<uint32_t> img(g);
    uint64_t covered = 0;
    for (size_t wd = 0; wd < mark.size(); wd++) {
        while (~mark[wd]) {
            uint32_t S = (uint32_t)(wd * 64 + __builtin_ctzll(~mark[wd]));
            uint32_t* im = img.data();
            std::fill(im, im + g, 0u);
            for (int e = 0; e < m; e++)
                if (S >> e & 1) {
                    const uint32_t* c = col[e].data();
                    for (size_t i = 0; i < g; i++) im[i] |= c[i];
                }
            uint64_t cnt = 0;
            for (size_t i = 0; i < g; i++) {
                uint64_t& M = mark[img[i] >> 6];
                uint64_t b = 1ull << (img[i] & 63);
                if (!(M & b)) {
                    M |= b;
                    cnt++;
                }
            }
            if (!(mark[wd] >> (S & 63) & 1)) die("orbit marking failed");
            reps.push_back({S, cnt});
            covered += cnt;
        }
    }
    if (covered != total) die("orbits do not cover all subsets");
    return reps;
}

struct Problem {
    Table t;
    vector<vector<int>> maxw;       // [A][B]
    vector<vector<uint8_t>> ker;    // kernel elements: [h][point] -> outcome
    bool wlog = true;
};

struct Shared {
    std::atomic<int> beta;          // looking for values > beta
    std::atomic<bool> stop{false};
    bool maxMode = false;           // true: raise beta to every value found; false: stop at the first solution
    std::mutex mu;
    int best = INT32_MIN;
    vector<int> bestF;
};

template <int K, int R>
struct Solver {
    static constexpr int LEN = K * R;
    const Problem& pb;
    Shared& sh;
    int m, click;
    vector<int16_t> Pstore;        // aligned penalty table  [A][a][LEN]
    const int16_t* Pp;
    struct Frame {
        alignas(64) int16_t L[LEN];
        alignas(64) int16_t minP[32][LEN];
        uint16_t dom[32];
        int U[32][K];
        vector<uint16_t> H;
    };
    vector<Frame> fr;
    int s = 0;
    int set[32];
    uint64_t nodes = 0, evals = 0;

    const int16_t* P(int A, int a) const { return Pp + ((size_t)A * K + a) * LEN; }

    Solver(const Problem& p, Shared& s_) : pb(p), sh(s_), m(p.t.m), click(p.t.click), fr(34) {
        Pstore.assign((size_t)m * K * LEN + 64, 0);
        int16_t* q = Pstore.data();
        while ((uintptr_t)q & 63) q++;
        Pp = q;
        for (int A = 0; A < m; A++)
            for (int a = 0; a < K; a++)
                for (int B = 0; B < m; B++)
                    for (int b = 0; b < K; b++) {
                        int v = pb.maxw[A][B] - pb.t.w(A * K + a, B * K + b);
                        if (v < 0 || v > 30000) die("penalty out of range");
                        q[((size_t)A * K + a) * LEN + B * K + b] = (int16_t)v;
                    }
    }

    // U = sum_B max(0, max_b (M-P)) , pos = #{B : max_b (M-P) > 0}
    static inline void evalScalar(const int16_t* M, const int16_t* Q, int& sum, int& pos) {
        int s_ = 0, c = 0;
        for (int r = 0; r < R; r++) {
            int h = 0;
            for (int b = 0; b < K; b++) h = std::max(h, (int)M[r * K + b] - (int)Q[r * K + b]);
            s_ += h;
            c += h > 0;
        }
        sum = s_;
        pos = c;
    }
#ifdef SIMD
    static inline int16x8_t row(const int16_t* M, const int16_t* Q) {
        int16x8_t v = vsubq_s16(vld1q_s16(M), vld1q_s16(Q));
        if (K == 16) v = vmaxq_s16(v, vsubq_s16(vld1q_s16(M + 8), vld1q_s16(Q + 8)));
        return v;
    }
    static inline void eval(const int16_t* M, const int16_t* Q, int& sum, int& pos) {
        int32x4_t acc = vdupq_n_s32(0);
        int16x8_t cnt = vdupq_n_s16(0);
        const int16x8_t z = vdupq_n_s16(0);
        for (int r = 0; r < R; r += 8) {
            const int16_t *a = M + r * K, *b = Q + r * K;
            int16x8_t p0 = vpmaxq_s16(row(a, b), row(a + K, b + K));
            int16x8_t p1 = vpmaxq_s16(row(a + 2 * K, b + 2 * K), row(a + 3 * K, b + 3 * K));
            int16x8_t p2 = vpmaxq_s16(row(a + 4 * K, b + 4 * K), row(a + 5 * K, b + 5 * K));
            int16x8_t p3 = vpmaxq_s16(row(a + 6 * K, b + 6 * K), row(a + 7 * K, b + 7 * K));
            int16x8_t h = vpmaxq_s16(vpmaxq_s16(p0, p1), vpmaxq_s16(p2, p3));
            h = vmaxq_s16(h, z);
            acc = vpadalq_s16(acc, h);
            cnt = vsubq_s16(cnt, vreinterpretq_s16_u16(vcgtq_s16(h, z)));
        }
        sum = vaddvq_s32(acc);
        pos = vaddvq_s16(cnt);
    }
#else
    static inline void eval(const int16_t* M, const int16_t* Q, int& sum, int& pos) { evalScalar(M, Q, sum, pos); }
#endif

    static void selfTest() {
        std::mt19937 rng(1);
        alignas(64) int16_t M[LEN], Q[LEN];
        for (int it = 0; it < 20000; it++) {
            int range = it % 2 ? 12000 : 40;
            for (int i = 0; i < LEN; i++) {
                M[i] = (int16_t)((int)(rng() % (2 * range + 1)) - range);
                Q[i] = (int16_t)(rng() % (range + 1));
            }
            int a, b, c, d;
            eval(M, Q, a, b);
            evalScalar(M, Q, c, d);
            if (a != c || b != d) die("SIMD self test failed");
        }
    }

    void solution(const Frame& F, int value) {
        std::lock_guard<std::mutex> g(sh.mu);
        if (value > sh.best) {
            sh.best = value;
            sh.bestF.assign(m, -1);
            for (int i = 0; i < s; i++) sh.bestF[set[i]] = __builtin_ctz(F.dom[i]);
        }
        if (sh.maxMode) {
            int cur = sh.beta.load();
            while (value > cur && !sh.beta.compare_exchange_weak(cur, value)) {}
        } else
            sh.stop = true;
    }

    void rec(int depth) {
        nodes++;
        if (sh.stop.load(std::memory_order_relaxed)) return;
        Frame& F = fr[depth];
        alignas(64) int16_t M[LEN];
        static const int16_t zeros[LEN] = {0};
        const int need = pb.wlog ? s : 0;
        const int base = click * s;
        for (;;) {
            int sum, pos;
            const int beta = sh.beta.load(std::memory_order_relaxed);
            eval(F.L, zeros, sum, pos);
            evals++;
            if (base + sum <= beta || pos < need) return;
            bool changed = false, open = false;
            for (int i = 0; i < s; i++) {
                unsigned d = F.dom[i];
                if (!(d & (d - 1))) continue;
                open = true;
                const int16_t* mp = F.minP[i];
                for (int k = 0; k < LEN; k++) M[k] = (int16_t)(F.L[k] + mp[k]);
                unsigned nd = 0;
                for (unsigned e = d; e; e &= e - 1) {
                    int a = __builtin_ctz(e);
                    eval(M, P(set[i], a), sum, pos);
                    evals++;
                    F.U[i][a] = base + sum;
                    if (base + sum > beta && pos >= need) nd |= 1u << a;
                }
                if (!nd) return;
                if (nd != d) {
                    changed = true;
                    F.dom[i] = (uint16_t)nd;
                    int16_t* q = F.minP[i];
                    int a = __builtin_ctz(nd);
                    memcpy(q, P(set[i], a), sizeof(int16_t) * LEN);
                    for (unsigned e = nd & (nd - 1); e; e &= e - 1) {
                        const int16_t* r = P(set[i], __builtin_ctz(e));
                        for (int k = 0; k < LEN; k++) q[k] = std::min(q[k], r[k]);
                    }
                    for (int k = 0; k < LEN; k++) F.L[k] = (int16_t)(M[k] - q[k]);
                }
            }
            if (!open) {            // every outcome fixed: L is exact
                solution(F, base + sum);
                return;
            }
            if (!changed) break;
        }
        // choose the setting with the fewest inequivalent live outcomes
        int bi = -1, bcnt = 1 << 30;
        long bkey = 0;
        unsigned breps = 0;
        const bool sym = F.H.size() > 1;
        for (int i = 0; i < s; i++) {
            unsigned d = F.dom[i];
            if (!(d & (d - 1))) continue;
            unsigned reps = d;
            if (sym) {
                reps = 0;
                unsigned left = d;
                const int off = set[i] * K;
                while (left) {
                    int a = __builtin_ctz(left);
                    reps |= 1u << a;
                    unsigned orb = 0;
                    for (uint16_t h : F.H) orb |= 1u << pb.ker[h][off + a];
                    left &= ~orb;
                }
            }
            int c = __builtin_popcount(reps);
            long key = 0;
            for (unsigned e = reps; e; e &= e - 1) key += F.U[i][__builtin_ctz(e)];
            key = key * 64 / c;
            if (c < bcnt || (c == bcnt && key < bkey)) {
                bcnt = c;
                bkey = key;
                bi = i;
                breps = reps;
            }
        }
        // children, most promising first
        int order[K], n = 0;
        for (unsigned e = breps; e; e &= e - 1) order[n++] = __builtin_ctz(e);
        std::sort(order, order + n, [&](int x, int y) { return F.U[bi][x] > F.U[bi][y]; });
        for (int k = 0; k < LEN; k++) M[k] = (int16_t)(F.L[k] + F.minP[bi][k]);
        for (int j = 0; j < n; j++) {
            const int a = order[j];
            if (F.U[bi][a] <= sh.beta.load(std::memory_order_relaxed)) continue;
            Frame& C = fr[depth + 1];
            const int16_t* q = P(set[bi], a);
            for (int k = 0; k < LEN; k++) C.L[k] = (int16_t)(M[k] - q[k]);
            memcpy(C.dom, F.dom, sizeof(C.dom));
            for (int i = 0; i < s; i++)
                if (i != bi && (F.dom[i] & (F.dom[i] - 1))) memcpy(C.minP[i], F.minP[i], sizeof(int16_t) * LEN);
            C.dom[bi] = (uint16_t)(1u << a);
            C.H.clear();
            const int pt = set[bi] * K + a;
            for (uint16_t h : F.H)
                if (pb.ker[h][pt] == a) C.H.push_back(h);
            rec(depth + 1);
            if (sh.stop.load(std::memory_order_relaxed)) return;
        }
    }

    void run(uint32_t S) {
        s = 0;
        for (int A = 0; A < m; A++)
            if (S >> A & 1) set[s++] = A;
        Frame& F = fr[0];
        for (int r = 0; r < R; r++)
            for (int b = 0; b < K; b++) {
                int v = -20000;                                   // padding rows never contribute
                if (r < m) {
                    v = click;
                    for (int i = 0; i < s; i++) v += pb.maxw[set[i]][r];
                }
                F.L[r * K + b] = (int16_t)v;
            }
        for (int i = 0; i < s; i++) {
            F.dom[i] = (uint16_t)((1u << K) - 1);
            for (int k = 0; k < LEN; k++) {
                int v = 32767;
                for (int a = 0; a < K; a++) v = std::min<int>(v, P(set[i], a)[k]);
                F.minP[i][k] = (int16_t)v;
                F.L[k] = (int16_t)(F.L[k] - v);
            }
        }
        F.H.resize(pb.ker.size());
        std::iota(F.H.begin(), F.H.end(), (uint16_t)0);
        rec(0);
    }
};

struct JobResult {
    uint32_t S;
    uint64_t orbit, nodes, evals;
    double sec;
};

template <int K, int R>
static vector<JobResult> runAll(const Problem& pb, Shared& sh, const vector<OrbitRep>& jobs, int threads, bool progress) {
    Solver<K, R>::selfTest();
    vector<JobResult> res(jobs.size());
    std::atomic<size_t> next{0}, done{0};
    std::atomic<uint64_t> totalNodes{0};
    auto t0 = Clock::now();
    vector<std::thread> th;
    for (int k = 0; k < threads; k++)
        th.emplace_back([&]() {
            Solver<K, R> sv(pb, sh);
            for (;;) {
                size_t j = next++;
                if (j >= jobs.size() || sh.stop) break;
                auto a = Clock::now();
                sv.nodes = sv.evals = 0;
                sv.run(jobs[j].S);
                res[j] = {jobs[j].S, jobs[j].size, sv.nodes, sv.evals, std::chrono::duration<double>(Clock::now() - a).count()};
                totalNodes += sv.nodes;
                size_t d = ++done;
                if (progress && d % std::max<size_t>(1, jobs.size() / 100) == 0) {
                    printf("  progress %zu/%zu subsets, %llu nodes, %.1f s\n", d, jobs.size(), (unsigned long long)totalNodes.load(),
                           std::chrono::duration<double>(Clock::now() - t0).count());
                    fflush(stdout);
                }
            }
        });
    for (auto& x : th) x.join();
    if (!sh.stop && done != jobs.size()) die("not all jobs finished");
    return res;
}

// Planted-strategy test: every line "mask flag value" is a strategy found by a separate heuristic (brute climb): it
// answers exactly the settings in mask and its exact best-reply value is value.  Asked for something better than value-1
// on that pattern, the prover must find at least value - always without the |S|<=|T| restriction, and with it whenever
// flag=1 (the planted strategy itself then satisfies the restriction).  A miss would mean the search prunes too much.
template <int K, int R>
static int runPlant(const Problem& pb0, const vector<std::array<long, 3>>& L, int threads) {
    std::atomic<size_t> nx{0};
    std::atomic<int> bad{0};
    std::atomic<uint64_t> nodes{0}, runs{0};
    vector<std::thread> th;
    for (int k = 0; k < threads; k++)
        th.emplace_back([&]() {
            Problem pa = pb0, pn = pb0;
            pa.wlog = true;
            pn.wlog = false;
            Shared sa, sn;
            Solver<K, R> va(pa, sa), vn(pn, sn);
            for (size_t j; (j = nx++) < L.size();)
                for (int side = 0; side < 2; side++) {
                    if (side == 0 && !L[j][1]) continue;
                    runs++;
                    Shared& s = side ? sn : sa;
                    Solver<K, R>& v = side ? vn : va;
                    s.beta = (int)L[j][2] - 1;
                    s.stop = false;
                    s.best = INT32_MIN;
                    v.nodes = 0;
                    v.run((uint32_t)L[j][0]);
                    nodes += v.nodes;
                    if (!s.stop || s.best < L[j][2]) {
                        bad++;
                        printf("  MISS mask %ld value %ld wlog=%d\n", L[j][0], L[j][2], side == 0);
                    }
                }
        });
    for (auto& x : th) x.join();
    long lo = LONG_MAX, hi = LONG_MIN;
    for (auto& l : L) lo = std::min(lo, l[2]), hi = std::max(hi, l[2]);
    printf("PLANTED %s: %zu strategy patterns with values %ld..%ld (claimed bound %d), %llu searches, missed: %d, nodes %llu\n",
           pb0.t.name.c_str(), L.size(), L.empty() ? 0 : lo, L.empty() ? 0 : hi, pb0.t.bound, (unsigned long long)runs.load(), bad.load(), (unsigned long long)nodes.load());
    return bad ? 1 : 0;
}

// independent evaluation of a pair of strategies directly from the table
static int scoreOf(const Table& t, const vector<int>& f, const vector<int>& g) {
    int v = 0;
    for (int A = 0; A < t.m; A++) v += t.click * ((f[A] >= 0) + (g[A] >= 0));
    for (int A = 0; A < t.m; A++)
        for (int B = 0; B < t.m; B++)
            if (f[A] >= 0 && g[B] >= 0) v += t.w(A * t.K + f[A], B * t.K + g[B]);
    return v;
}

int main(int argc, char** argv) {
    string tab, symf, mode = "prove", csv, plant;
    int threads = 4, beta = INT32_MIN, smin = 0, smax = 99;
    bool haveBeta = false, wlog = true, useSym = true, progress = false, useKer = true, ascending = false;
    long sample = 0;
    for (int i = 1; i < argc; i++) {
        string a = argv[i];
        auto nx = [&]() { if (i + 1 >= argc) die("missing argument"); return string(argv[++i]); };
        if (a == "--tab") tab = nx();
        else if (a == "--sym") symf = nx();
        else if (a == "--mode") mode = nx();             // prove | max
        else if (a == "--beta") { beta = atoi(nx().c_str()); haveBeta = true; }
        else if (a == "--threads") threads = atoi(nx().c_str());
        else if (a == "--csv") csv = nx();
        else if (a == "--plant") plant = nx();
        else if (a == "--nowlog") wlog = false;
        else if (a == "--nosym") useSym = false;
        else if (a == "--noker") useKer = false;
        else if (a == "--ascending") ascending = true;      // small subsets first (order only, used for positive controls)
        else if (a == "--progress") progress = true;
        else if (a == "--smin") smin = atoi(nx().c_str());
        else if (a == "--smax") smax = atoi(nx().c_str());
        else if (a == "--sample") sample = atol(nx().c_str());
        else die("unknown option " + a);
    }
    auto t0 = Clock::now();
    Problem pb;
    pb.t = readTab(tab);
    pb.wlog = wlog;
    const Table& t = pb.t;
    if (t.K != 8 && t.K != 16) die("K must be 8 or 16");
    if (t.m > 30) die("m too large");
    for (int i = 0; i < t.N; i++)
        for (int j = 0; j < i; j++)
            if (t.w(i, j) != t.w(j, i)) die("table not symmetric");
    vector<Perm> gens, ker;
    if (!symf.empty()) readSym(symf, t, gens, ker);
    vector<vector<int>> sgens;
    if (useSym)
        for (auto& g : gens) {
            vector<int> v(t.m);
            for (int A = 0; A < t.m; A++) v[A] = g[A * t.K] / t.K;
            sgens.push_back(v);
        }
    auto G = closure(sgens, t.m, 5000000);
    if (!useKer) ker.clear();
    auto KG = closure(ker, t.N, 60000);
    for (auto& k : KG) {
        if (!verifyPerm(t, k, true)) die("kernel closure element fails");
        vector<uint8_t> v(t.N);
        for (int i = 0; i < t.N; i++) v[i] = (uint8_t)(k[i] % t.K);
        pb.ker.push_back(v);
    }
    // block maxima and 16-bit range check
    pb.maxw.assign(t.m, vector<int>(t.m));
    for (int A = 0; A < t.m; A++)
        for (int B = 0; B < t.m; B++) {
            int v = INT32_MIN;
            for (int a = 0; a < t.K; a++)
                for (int b = 0; b < t.K; b++) v = std::max(v, t.w(A * t.K + a, B * t.K + b));
            pb.maxw[A][B] = v;
        }
    long worst = 0;
    for (int B = 0; B < t.m; B++) {
        long mag = labs(t.click);
        for (int A = 0; A < t.m; A++) {
            long mx = 0;
            for (int a = 0; a < t.K; a++)
                for (int b = 0; b < t.K; b++) mx = std::max(mx, (long)pb.maxw[A][B] - t.w(A * t.K + a, B * t.K + b));
            mag += labs((long)pb.maxw[A][B]) + 2 * mx;
        }
        worst = std::max(worst, mag);
    }
    if (worst > 30000) die("16-bit range not sufficient");
    if (!plant.empty()) {
        std::ifstream in(plant);
        vector<std::array<long, 3>> L;
        std::array<long, 3> x;
        while (in >> x[0] >> x[1] >> x[2]) L.push_back(x);
        const int r = (t.m + 7) / 8 * 8;
        if (t.K == 8) return r == 8 ? runPlant<8, 8>(pb, L, threads) : r == 16 ? runPlant<8, 16>(pb, L, threads) : r == 24 ? runPlant<8, 24>(pb, L, threads) : runPlant<8, 32>(pb, L, threads);
        return r == 8 ? runPlant<16, 8>(pb, L, threads) : r == 16 ? runPlant<16, 16>(pb, L, threads) : r == 24 ? runPlant<16, 24>(pb, L, threads) : runPlant<16, 32>(pb, L, threads);
    }
    auto reps = subsetOrbits(t.m, G);
    uint64_t cover = 0;
    for (auto& r : reps) cover += r.size;
    if (!haveBeta) beta = mode == "max" ? -1 : t.bound;
    printf("%s: m=%d K=%d click=%d claimed=%d | verified generators=%zu, setting group order=%zu, kernel order=%zu | "
           "subset orbits=%zu covering %llu = 2^%d subsets | 16-bit magnitude <= %ld | wlog=%d mode=%s beta=%d threads=%d\n",
           t.name.c_str(), t.m, t.K, t.click, t.bound, gens.size(), G.size(), pb.ker.size(), reps.size(),
           (unsigned long long)cover, t.m, worst, wlog, mode.c_str(), beta, threads);
    vector<OrbitRep> jobs;
    for (auto& r : reps) {
        int s = __builtin_popcount(r.S);
        if (s >= smin && s <= smax) jobs.push_back(r);
    }
    if (sample > 0 && (size_t)sample < jobs.size()) {
        std::mt19937 rng(12345);
        std::shuffle(jobs.begin(), jobs.end(), rng);
        jobs.resize(sample);
    }
    std::stable_sort(jobs.begin(), jobs.end(), [&](const OrbitRep& a, const OrbitRep& b) {
        const int x = __builtin_popcount(a.S), y = __builtin_popcount(b.S);
        return ascending ? x < y : x > y;
    });
    Shared sh;
    sh.beta = beta;
    sh.maxMode = mode == "max";
    vector<JobResult> res;
    const int R = (t.m + 7) / 8 * 8;
    if (t.K == 8) {
        if (R == 8) res = runAll<8, 8>(pb, sh, jobs, threads, progress);
        else if (R == 16) res = runAll<8, 16>(pb, sh, jobs, threads, progress);
        else if (R == 24) res = runAll<8, 24>(pb, sh, jobs, threads, progress);
        else res = runAll<8, 32>(pb, sh, jobs, threads, progress);
    } else {
        if (R == 8) res = runAll<16, 8>(pb, sh, jobs, threads, progress);
        else if (R == 16) res = runAll<16, 16>(pb, sh, jobs, threads, progress);
        else if (R == 24) res = runAll<16, 24>(pb, sh, jobs, threads, progress);
        else res = runAll<16, 32>(pb, sh, jobs, threads, progress);
    }
    double wall = std::chrono::duration<double>(Clock::now() - t0).count(), cpu = 0;
    uint64_t nodes = 0, evals = 0, covered = 0;
    struct Row { uint64_t c = 0, orb = 0, n = 0, mx = 0; double sec = 0; } per[33];
    for (auto& r : res) {
        nodes += r.nodes;
        evals += r.evals;
        cpu += r.sec;
        covered += r.orbit;
        Row& q = per[__builtin_popcount(r.S)];
        q.c++;
        q.orb += r.orbit;
        q.n += r.nodes;
        q.sec += r.sec;
        q.mx = std::max(q.mx, r.nodes);
    }
    printf("  size  orbits      subsets          nodes      max/orbit    cpu s\n");
    for (int s = 0; s <= t.m; s++)
        if (per[s].c)
            printf("  %4d %7llu %12llu %14llu %14llu %8.2f\n", s, (unsigned long long)per[s].c, (unsigned long long)per[s].orb,
                   (unsigned long long)per[s].n, (unsigned long long)per[s].mx, per[s].sec);
    if (!csv.empty()) {
        std::ofstream o(csv);
        o << "subset_mask,size,orbit_size,nodes,evals,seconds\n";
        for (auto& r : res) o << r.S << "," << __builtin_popcount(r.S) << "," << r.orbit << "," << r.nodes << "," << r.evals << "," << r.sec << "\n";
    }
    printf("  total nodes=%llu bound evaluations=%llu cpu=%.2f s wall=%.2f s; subsets covered by finished jobs=%llu\n",
           (unsigned long long)nodes, (unsigned long long)evals, cpu, wall, (unsigned long long)covered);
    if (sh.best != INT32_MIN) {
        // best reply and re-evaluation from the table
        vector<int> f = sh.bestF, g(t.m, -1);
        for (int B = 0; B < t.m; B++) {
            int bv = 0;
            for (int b = 0; b < t.K; b++) {
                int v = t.click;
                for (int A = 0; A < t.m; A++)
                    if (f[A] >= 0) v += t.w(A * t.K + f[A], B * t.K + b);
                if (v > bv) bv = v, g[B] = b;
            }
        }
        int v = scoreOf(t, f, g);
        printf("  STRATEGY value %d (re-evaluated %d)\n  F", sh.best, v);
        for (int x : f) printf(" %d", x);
        printf("\n  G");
        for (int x : g) printf(" %d", x);
        printf("\n");
        if (v != sh.best) die("re-evaluation differs");
    }
    const bool complete = !sh.stop && smin == 0 && smax >= t.m && sample == 0;
    if (complete && covered != (1ull << t.m)) die("coverage incomplete");
    if (mode == "max") {
        if (complete)
            printf("RESULT %s MAX %d%s\n", t.name.c_str(), std::max(sh.best, beta), sh.best == INT32_MIN ? " (nothing above the starting value)" : "");
        else
            printf("RESULT %s PARTIAL\n", t.name.c_str());
    } else {
        if (sh.stop)
            printf("RESULT %s EXCEEDS beta=%d: value %d\n", t.name.c_str(), beta, sh.best);
        else if (complete)
            printf("RESULT %s PROVED: no pair of deterministic strategies scores more than %d\n", t.name.c_str(), beta);
        else
            printf("RESULT %s PARTIAL: nothing above %d in the part searched\n", t.name.c_str(), beta);
    }
    return 0;
}
