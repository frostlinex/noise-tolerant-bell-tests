// brute.cpp - reference code without any bounding, written separately from prover.cpp (no shared code, no intrinsics).
//   brute pairs  <tab>             every pair (f,g) of strategies, score summed from the definition
//   brute alice  <tab> [threads]   every strategy f of one party, exact best reply per setting; no symmetry, no pruning
//   brute aliceK <tab> <sym> [thr] same, but the outcome relabellings of <sym> (re-verified) remove equivalent f's
//   brute climb  <tab> <starts> <seed> [out minvalue keep]   heuristic see-saw search, only a sanity check from
//                                  below; with 'out' it writes "mask flag value" lines (planted strategies) for prover --plant
#include <algorithm>
#include <array>
#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <mutex>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <thread>
#include <vector>
using namespace std;

struct T {
    string name; int m, K, c, bound; vector<vector<int>> W;
    explicit T(const char* fn) {
        ifstream f(fn);
        if (!f) { fprintf(stderr, "no table\n"); exit(2); }
        f >> name >> m >> K >> c >> bound;
        W.assign(m * K, vector<int>(m * K));
        for (auto& r : W) for (int& x : r) if (!(f >> x)) { fprintf(stderr, "short\n"); exit(2); }
    }
};

static int score(const T& t, const vector<int>& f, const vector<int>& g) {   // -1 = no-click
    int v = 0;
    for (int A = 0; A < t.m; A++) if (f[A] != -1) v += t.c;
    for (int B = 0; B < t.m; B++) if (g[B] != -1) v += t.c;
    for (int A = 0; A < t.m; A++) for (int B = 0; B < t.m; B++)
        if (f[A] != -1 && g[B] != -1) v += t.W[A * t.K + f[A]][B * t.K + g[B]];
    return v;
}

static bool step(vector<int>& f, int K) {                                    // odometer over {-1,0..K-1}^m
    for (auto& x : f) { if (++x < K) return true; x = -1; }
    return false;
}

static void pairsMode(const T& t) {
    vector<int> f(t.m, -1), bf, bg;
    long long n = 0; int best = INT32_MIN;
    do {
        vector<int> g(t.m, -1);
        do { int v = score(t, f, g); n++; if (v > best) best = v, bf = f, bg = g; } while (step(g, t.K));
    } while (step(f, t.K));
    printf("BRUTE_PAIRS %s MAX %d pairs=%lld\n", t.name.c_str(), best, n);
}

// accumulator layout acc[b][B] so that the maximum over outcomes b is a plain loop the compiler can vectorise
struct Enum {
    const T& t; int m, K, M; vector<int16_t> row;                             // row[(A*K+a)][b][B]
    int best = INT32_MIN; long long leaves = 0; vector<int> f, bf;
    vector<vector<vector<int>>> ker;                                          // optional relabellings [h][A][a]
    explicit Enum(const T& t_) : t(t_), m(t_.m), K(t_.K), M((t_.m + 7) / 8 * 8), f(t_.m, -1) {
        row.assign((size_t)m * K * K * M, 0);
        for (int p = 0; p < m * K; p++) for (int b = 0; b < K; b++) for (int B = 0; B < m; B++)
            row[((size_t)p * K + b) * M + B] = (int16_t)t.W[p][B * K + b];
    }
    void leaf(const int16_t* acc, int s) {
        int16_t h[32] = {0};
        for (int b = 0; b < K; b++) { const int16_t* a = acc + b * M; for (int B = 0; B < M; B++) h[B] = max(h[B], a[B]); }
        int v = t.c * s;
        for (int B = 0; B < M; B++) v += h[B];
        leaves++;
        if (v > best) best = v, bf = f;
    }
    void go(int A, const int16_t* acc, int s, const vector<int>& H) {
        if (A == m) { leaf(acc, s); return; }
        f[A] = -1;
        go(A + 1, acc, s, H);
        int16_t nxt[16 * 32];
        unsigned done = 0;
        for (int a = 0; a < K; a++) {
            if (done >> a & 1) continue;
            vector<int> H2;
            for (int h : H) { done |= 1u << ker[h][A][a]; if (ker[h][A][a] == a) H2.push_back(h); }
            if (H2.size() == 1) H2.clear();                                    // only the identity left: nothing to remove any more
            const int16_t* r = &row[((size_t)(A * K + a) * K) * M];
            for (int i = 0; i < K * M; i++) nxt[i] = (int16_t)(acc[i] + r[i]);
            f[A] = a;
            go(A + 1, nxt, s + 1, H2);
        }
        f[A] = -1;
    }
};

static void aliceMode(const T& t, const char* sym, int threads) {
    vector<vector<vector<int>>> ker;
    if (sym) {
        ifstream in(sym); string line; getline(in, line);
        set<vector<vector<int>>> all;
        while (getline(in, line)) {
            istringstream is(line); string k; is >> k;
            if (k != "pauli") continue;                                       // only the explicit Pauli conjugations
            vector<vector<int>> v(t.m, vector<int>(t.K)); vector<int> p(t.m * t.K);
            for (int& x : p) is >> x;
            for (int i = 0; i < t.m * t.K; i++) {
                if (p[i] / t.K != i / t.K) { puts("bad relabelling"); exit(2); }
                v[i / t.K][i % t.K] = p[i] % t.K;
                for (int j = 0; j < t.m * t.K; j++) if (t.W[p[i]][p[j]] != t.W[i][j]) { puts("bad relabelling"); exit(2); }
            }
            all.insert(v);
        }
        ker.assign(all.begin(), all.end());                                    // the 4^n conjugations are closed as a set
    }
    // split on the first three settings; each prefix is a job
    struct Job { int o[3]; };
    vector<Job> jobs;
    int d = min(3, t.m);
    for (int x = -1; x < t.K; x++) for (int y = -1; y < (d > 1 ? t.K : 0); y++) for (int z = -1; z < (d > 2 ? t.K : 0); z++) jobs.push_back({{x, y, z}});
    atomic<size_t> nx{0}; mutex mu; int best = INT32_MIN; long long leaves = 0; vector<int> bf;
    vector<thread> th;
    for (int k = 0; k < threads; k++) th.emplace_back([&] {
        Enum e(t); e.ker = ker;
        for (size_t j; (j = nx++) < jobs.size();) {
            vector<int> H; for (size_t h = 0; h < ker.size(); h++) H.push_back((int)h);
            vector<int16_t> acc((size_t)t.K * e.M, 0); int s = 0; bool ok = true;
            for (int b = 0; b < t.K; b++) for (int B = 0; B < e.M; B++) acc[b * e.M + B] = (int16_t)(B < t.m ? t.c : -20000);
            fill(e.f.begin(), e.f.end(), -1);
            for (int A = 0; A < d && ok; A++) {
                int a = jobs[j].o[A];
                if (a < 0) continue;
                vector<int> H2;
                for (int h : H) { if (ker[h][A][a] < a) ok = false; if (ker[h][A][a] == a) H2.push_back(h); }   // keep orbit minimum
                H = H2; if (H.size() == 1) H.clear();
                s++; e.f[A] = a;
                for (int b = 0; b < t.K; b++) for (int B = 0; B < e.M; B++) acc[b * e.M + B] += e.row[((size_t)(A * t.K + a) * t.K + b) * e.M + B];
            }
            if (ok) e.go(d, acc.data(), s, H);
        }
        lock_guard<mutex> g(mu);
        leaves += e.leaves;
        if (e.best > best) best = e.best, bf = e.bf;
    });
    for (auto& x : th) x.join();
    vector<int> g(t.m, -1);
    for (int B = 0; B < t.m; B++) { int bv = 0; for (int b = 0; b < t.K; b++) { int v = t.c; for (int A = 0; A < t.m; A++) if (bf[A] >= 0) v += t.W[A * t.K + bf[A]][B * t.K + b]; if (v > bv) bv = v, g[B] = b; } }
    if (score(t, bf, g) != best) { puts("re-evaluation differs"); exit(2); }
    printf("BRUTE_ALICE %s MAX %d strategies_enumerated=%lld relabellings=%zu\n", t.name.c_str(), best, leaves, ker.size());
}

static void climbMode(const T& t, long starts, unsigned seed, const char* out, int minv, long keep) {
    map<pair<unsigned, unsigned>, int> found;
    mt19937 rng(seed); int best = INT32_MIN; long hits = 0; vector<int> bf, bg;
    auto reply = [&](const vector<int>& f) {
        vector<int> g(t.m, -1);
        for (int B = 0; B < t.m; B++) { int bv = 0, n = 0; for (int b = 0; b < t.K; b++) { int v = t.c; for (int A = 0; A < t.m; A++) if (f[A] >= 0) v += t.W[A * t.K + f[A]][B * t.K + b];
            if (v > bv) bv = v, g[B] = b, n = 1; else if (v == bv && v > 0 && (int)(rng() % ++n) == 0) g[B] = b; } }
        return g;
    };
    vector<int> cur(t.m, -1); int curv = INT32_MIN;
    for (long i = 0; i < starts; i++) {
        vector<int> f(t.m);
        if (i % 40 == 0 || curv == INT32_MIN) { unsigned p = 1 + rng() % 9; for (int& x : f) x = rng() % 10 < p ? (int)(rng() % t.K) : -1; curv = INT32_MIN; }
        else { f = cur; int ch = 1 + rng() % 4; while (ch--) f[rng() % t.m] = (int)(rng() % (t.K + 1)) - 1; }
        int last = INT32_MIN; vector<int> g;
        for (;;) { g = reply(f); vector<int> f2 = reply(g); int v = score(t, f2, g); if (v <= last) break; last = v; f = f2; }
        if (out && last >= minv) {
            // record both strategies of the pair with their own exact best-reply value; flag = "at least as many
            // settings with positive reply as answered settings", i.e. the |S|<=|T| form of the search must see it
            for (const vector<int>& h : {f, reply(f)}) {
                vector<int> r = reply(h);
                unsigned mk = 0; int sh = 0, sr = 0, val = score(t, h, r);
                for (int i = 0; i < t.m; i++) { if (h[i] >= 0) mk |= 1u << i, sh++; sr += r[i] >= 0; }
                auto it = found.emplace(make_pair(mk, (unsigned)(sr >= sh)), val).first;      // emplace: values may be negative
                it->second = max(it->second, val);
            }
        }
        if (last >= curv) curv = last, cur = f;
        if (last > best) best = last, hits = 0, bf = f, bg = g;
        if (last == best) hits++;
    }
    if (out) {
        vector<array<long, 3>> L; for (auto& e : found) L.push_back({(long)e.first.first, (long)e.first.second, (long)e.second});
        shuffle(L.begin(), L.end(), rng); if ((long)L.size() > keep) L.resize(keep);
        ofstream o(out); for (auto& e : L) o << e[0] << " " << e[1] << " " << e[2] << "\n";
    }
    printf("CLIMB %s best=%d (claimed bound %d) hits=%ld of %ld\n", t.name.c_str(), best, t.bound, hits, starts);
}

int main(int c, char** v) {
    if (c < 3) return 2;
    string md = v[1]; T t(v[2]);
    if (md == "pairs") pairsMode(t);
    else if (md == "alice") aliceMode(t, nullptr, c > 3 ? atoi(v[3]) : 1);
    else if (md == "aliceK") aliceMode(t, v[3], c > 4 ? atoi(v[4]) : 1);
    else if (md == "climb") climbMode(t, atol(v[3]), (unsigned)atoi(v[4]), c > 6 ? v[5] : nullptr, c > 6 ? atoi(v[6]) : 0, c > 7 ? atol(v[7]) : 1000000);
    else return 2;
}
