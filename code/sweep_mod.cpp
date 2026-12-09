// Independent check of the saved coefficient tables (written for the paper,
// not derived from frontier.cpp, components.cpp or reflected.cpp).
//
// For a w x h rectangle of Z^2 with all nearest-neighbour edges, and up to
// four marked vertices m0..m3, it computes
//     S(t) = sum over edge subsets F of score(F) * t^{|F|}   (mod P = 2^61-1)
// by a row-by-row transfer-matrix sweep.  The score depends only on the
// partition of the marks induced by F inside the box and on which of these
// blocks contain a perimeter vertex:
//   free2  : [m0 ~ m1]                                   (free boundary)
//   wired2 : [m0 ~ m1] or (m0 and m1 both reach perimeter) (wired boundary)
//   four   : min of V over all coarsenings merging only perimeter blocks,
//            V = [m0~m1] + [m3~m2] - [m0~m2] - [m3~m1]
//   face   : the same minimum, excluding the crossing pairing
//            {m0,m2},{m1,m3} with m0 !~ m1   (planarity)
// Usage: sweep_mod w h mode t x0 y0 x1 y1 [x2 y2 x3 y3]
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>

typedef unsigned long long u64;
typedef unsigned __int128 u128;
static const u64 P = (1ULL << 61) - 1;
static u64 mulmod(u64 a, u64 b) {
    u128 z = (u128)a * b;
    u64 lo = (u64)(z & P), hi = (u64)(z >> 61);
    u64 r = lo + hi;
    if (r >= P) r -= P;
    return r;
}
static u64 addmod(u64 a, u64 b) { u64 r = a + b; if (r >= P) r -= P; return r; }

static const int UNSEEN = 31;
struct State {
    std::array<uint8_t, 20> lab;  // slots 0..w-1 frontier, w..w+3 marks
    uint32_t flags;               // bit L: block with label L touches perimeter
};
struct Key {
    u64 a, b, c;
    bool operator==(const Key& o) const { return a == o.a && b == o.b && c == o.c; }
};
struct KeyHash {
    size_t operator()(const Key& k) const {
        u64 h = k.a * 0x9E3779B97F4A7C15ULL ^ (k.b + 0x632BE59BD9B4E019ULL) * 0xC2B2AE3D27D4EB4FULL ^ k.c * 0x165667B19E3779F9ULL;
        return (size_t)(h ^ (h >> 29));
    }
};

int W, H, NM;
std::string mode;
std::vector<int> mark;  // vertex index of each mark

static Key encode(State& s) {
    // canonical relabelling by first appearance
    int name[32];
    for (int i = 0; i < 32; i++) name[i] = -1;
    int next = 0;
    uint32_t nf = 0;
    for (int i = 0; i < W + NM; i++) {
        int l = s.lab[i];
        if (l == UNSEEN) continue;
        if (name[l] < 0) { name[l] = next++; if (s.flags >> l & 1) nf |= 1u << name[l]; }
        s.lab[i] = name[l];
    }
    s.flags = nf;
    Key k{0, 0, nf};
    for (int i = 0; i < W + NM; i++) {
        u64 v = s.lab[i];
        if (i < 12) k.a |= v << (5 * i); else k.b |= v << (5 * (i - 12));
    }
    return k;
}
static State decode(const Key& k) {
    State s;
    for (int i = 0; i < W + NM; i++) s.lab[i] = (i < 12) ? (k.a >> (5 * i)) & 31 : (k.b >> (5 * (i - 12))) & 31;
    s.flags = (uint32_t)k.c;
    return s;
}
static void merge(State& s, int x, int y) {
    if (x == y) return;
    for (int i = 0; i < W + NM; i++) if (s.lab[i] == y) s.lab[i] = x;
    if (s.flags >> y & 1) s.flags |= 1u << x;
    s.flags &= ~(1u << y);
}

// minimum of V over admissible coarsenings; blocks = labels of the 4 marks
static int fourscore(const int* bl, const bool* fl, bool planar) {
    int best = 100;
    // enumerate set partitions of {0,1,2,3} as restricted growth strings
    for (int a = 0; a <= 1; a++) for (int b = 0; b <= a + 1; b++)
        for (int c = 0; c <= std::max(a, b) + 1; c++) {
            int z[4] = {0, a, b, c};
            bool ok = true;
            for (int i = 0; i < 4 && ok; i++) for (int j = i + 1; j < 4 && ok; j++) {
                if (bl[i] == bl[j]) { if (z[i] != z[j]) ok = false; }
                else if (z[i] == z[j] && !(fl[i] && fl[j])) ok = false;
            }
            if (!ok) continue;
            if (planar && z[0] == z[2] && z[1] == z[3] && z[0] != z[1]) continue;
            int v = (z[0] == z[1]) + (z[3] == z[2]) - (z[0] == z[2]) - (z[3] == z[1]);
            if (v < best) best = v;
        }
    return best;
}
static long long finalscore(const State& s) {
    int bl[4]; bool fl[4];
    for (int i = 0; i < NM; i++) { bl[i] = s.lab[W + i]; fl[i] = s.flags >> bl[i] & 1; }
    if (mode == "free2") return bl[0] == bl[1];
    if (mode == "wired2") return bl[0] == bl[1] || (fl[0] && fl[1]);
    return fourscore(bl, fl, mode == "face");
}

int main(int argc, char** argv) {
    if (argc < 9) { std::cerr << "usage\n"; return 1; }
    W = atoi(argv[1]); H = atoi(argv[2]); mode = argv[3];
    u64 t = strtoull(argv[4], 0, 10) % P;
    NM = (mode == "free2" || mode == "wired2") ? 2 : 4;
    if (argc != 5 + 2 * NM || W > 12) { std::cerr << "bad args\n"; return 1; }
    for (int i = 0; i < NM; i++) mark.push_back(atoi(argv[6 + 2 * i]) * W + atoi(argv[5 + 2 * i]));
    bool useflags = mode != "free2";
    bool twoterm = NM == 2;
    int E = W * (H - 1) + H * (W - 1);
    // (1+t)^r table for early success
    std::vector<u64> pw(E + 1);
    pw[0] = 1;
    for (int i = 1; i <= E; i++) pw[i] = mulmod(pw[i - 1], addmod(1, t));
    int processed = 0;
    u64 done = 0;
    std::unordered_map<Key, u64, KeyHash> cur, nxt;
    State s0;
    for (int i = 0; i < 20; i++) s0.lab[i] = UNSEEN;
    s0.flags = 0;
    cur[encode(s0)] = 1;
    size_t peak = 0;
    for (int y = 0; y < H; y++) for (int x = 0; x < W; x++) {
        int v = y * W + x;
        bool per = (x == 0 || y == 0 || x == W - 1 || y == H - 1);
        int ne = (x > 0) + (y > 0);
        processed += ne;
        nxt.clear();
        for (auto& kv : cur) {
            State base = decode(kv.first);
            for (int vo = 0; vo <= (y > 0); vo++) for (int ho = 0; ho <= (x > 0); ho++) {
                State s = base;
                int L = 30;  // fresh label, renamed by encode
                int old = s.lab[x];
                s.lab[x] = L;
                if (per && useflags) s.flags |= 1u << L; else s.flags &= ~(1u << L);
                for (int i = 0; i < NM; i++) if (mark[i] == v) s.lab[W + i] = L;
                if (vo) merge(s, L, old);
                if (ho) merge(s, s.lab[x], s.lab[x - 1]);
                // 'old' may now be absent from the frontier: harmless.
                u64 wt = kv.second;
                if (vo) wt = mulmod(wt, t);
                if (ho) wt = mulmod(wt, t);
                if (twoterm) {
                    int a = s.lab[W], b = s.lab[W + 1];
                    bool succ = (a != UNSEEN && a == b) ||
                                (useflags && a != UNSEEN && b != UNSEEN && (s.flags >> a & 1) && (s.flags >> b & 1));
                    if (succ) { done = addmod(done, mulmod(wt, pw[E - processed])); continue; }
                    bool dead = false;
                    for (int i = 0; i < 2; i++) {
                        int l = s.lab[W + i];
                        if (l == UNSEEN) continue;
                        bool inf = false;
                        for (int j = 0; j < W; j++) if (s.lab[j] == l) inf = true;
                        if (!inf && !(useflags && (s.flags >> l & 1))) dead = true;
                    }
                    if (dead) continue;
                }
                Key k = encode(s);
                u64& slot = nxt[k];
                slot = addmod(slot, wt);
            }
        }
        std::swap(cur, nxt);
        if (cur.size() > peak) peak = cur.size();
    }
    for (auto& kv : cur) {
        State s = decode(kv.first);
        long long sc = finalscore(s);
        u64 scm = (sc >= 0) ? (u64)sc : P - (u64)(-sc);
        done = addmod(done, mulmod(scm, kv.second));
    }
    std::cerr << "peak states " << peak << "\n";
    std::cout << done << "\n";
    return 0;
}
