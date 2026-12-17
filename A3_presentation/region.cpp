// (C10) Propositions 17.2 and 17.3. Appendix A of the dissertation; see README.md.
// region: the finite complex Y and the level-one part of W in the proof of Proposition 17.2 (n = 5, p = 2).  Vertices
// of X_1 are stored as group elements g (g [I] for group points, g L_1 for level-one vertices), 4x4 matrices over
// F_2[t] with entries as bitmasks (bit e = t^e), normalized modulo t and made canonical modulo stab_H([I]) = <C>,
// respectively stab_H(L_1) = <kappa>.  Generator data are read from region_input.txt:
//   C, KAPPA        the generators of the two stabilizers;
//   STEP            the 40 elements g with g [I] adjacent to [I];
//   LEVEL1_NBR      transporters L_1 -> its 40 level-one neighbors;
//   PARTNER         8 elements p: the translate g R_LOOP_i meets the down-links of g L_1 and of g p_i L_1;
//   DOWNLINK        the 20 group points of the down-link of L_1;
//   BALL2           the 680 group points within distance two of L_1;
//   R_LOOP          8 translates of the Cayley loop of R (30 edges) meeting the down-link of L_1;
//   GAMMA           the down-link loop gamma of L_1 (8 edges; checked by downlink_loop).
// The 157 level-one vertices are L_1, its 40 level-one neighbors and their partners g p_i L_1.  The group points of Y
// are those of BALL2, those on the 157 * 8 = 1256 translates of R_LOOP and their neighbors, and those on the 157
// translates of gamma; the edges of Y join adjacent group points.  W contributes L_1 and its 40 level-one neighbors
// with their edges. Writes into DIR (a count, then the entries):
//   verts.bin          the group points of Y;
//   edges.bin          the edges of Y (pairs i < j);
//   r_cells.bin        the 1256 loops of R (30 vertex ids each);
//   gamma_cells.bin    the 157 loops gamma (9 vertex ids each, closed);
//   w_down.bin         edges (group point of Y, level-one vertex a) of W, a = 0..40;
//   w_level1.bin       edges (a, b), a < b, between level-one vertices of W.
// region_pi1 and star_W read these files.      usage: region DIR   (DIR relative to data/)
#include "../lib/common.hpp"
#include <immintrin.h>
using namespace std;
typedef unsigned long long u64;
struct Mat {
    u64 e[16];
    bool operator==(const Mat& o) const { return memcmp(e, o.e, sizeof e) == 0; }
};
struct MH {
    size_t operator()(const Mat& a) const {
        u64 h = 1469598103934665603ULL;
        for (int i = 0; i < 16; i++) h ^= a.e[i] + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        return h;
    }
};
static inline u64 clmul(u64 a, u64 b) {
    __m128i r = _mm_clmulepi64_si128(_mm_set_epi64x(0, (long long)a), _mm_set_epi64x(0, (long long)b), 0);
    u64 hi = (u64)_mm_extract_epi64(r, 1);
    if (hi) {
        fprintf(stderr, "degree overflow\n");
        exit(2);
    }
    return (u64)_mm_cvtsi128_si64(r);
}
static inline Mat mmul(const Mat& A, const Mat& B) {
    Mat C;
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) {
            u64 s = 0;
            for (int k = 0; k < 4; k++) {
                u64 a = A.e[4 * i + k], b = B.e[4 * k + j];
                if (a && b) s ^= clmul(a, b);
            }
            C.e[4 * i + j] = s;
        }
    return C;
}
static inline Mat mnorm(Mat A) {
    int sh = 64;
    for (int i = 0; i < 16; i++)
        if (A.e[i]) sh = min(sh, __builtin_ctzll(A.e[i]));
    if (sh == 64) return A;
    for (int i = 0; i < 16; i++) A.e[i] >>= sh;
    return A;
}
static inline bool mless(const Mat& a, const Mat& b) {
    for (int i = 0; i < 16; i++)
        if (a.e[i] != b.e[i]) return a.e[i] < b.e[i];
    return false;
}
static Mat ident() {
    Mat I;
    memset(I.e, 0, sizeof I.e);
    for (int i = 0; i < 4; i++) I.e[5 * i] = 1;
    return I;
}

Mat Cpow[5], Kpow[4];
vector<Mat> STEP, PARTNER, DOWNLINK, LEVEL1_NBR, BALL2, GAMMA;
vector<vector<Mat>> R_LOOP;
// canonical representatives of g [I] (modulo <C>) and of g L_1 (modulo <kappa>)
static inline Mat key_point(const Mat& A) {
    Mat best = mnorm(mmul(A, Cpow[0]));
    for (int j = 1; j < 5; j++) {
        Mat x = mnorm(mmul(A, Cpow[j]));
        if (mless(x, best)) best = x;
    }
    return best;
}
static inline Mat key_level1(const Mat& A) {
    Mat best = mnorm(mmul(A, Kpow[0]));
    for (int j = 1; j < 4; j++) {
        Mat x = mnorm(mmul(A, Kpow[j]));
        if (mless(x, best)) best = x;
    }
    return best;
}
static vector<Mat> parse_list(istringstream& ss) {  // matrices of 16 entries, optionally separated by '|'
    string rest;
    getline(ss, rest);
    for (char& ch : rest)
        if (ch == '|') ch = ' ';
    istringstream s2(rest);
    vector<Mat> out;
    Mat M;
    while (true) {
        for (int i = 0; i < 16; i++)
            if (!(s2 >> M.e[i])) return out;
        out.push_back(M);
    }
}
static void load(const string& fn) {
    ifstream in(fn);
    if (!in) {
        fprintf(stderr, "missing %s\n", fn.c_str());
        exit(3);
    }
    string line;
    Mat C{}, K{};
    while (getline(in, line)) {
        istringstream ss(line);
        string tag;
        ss >> tag;
        if (tag.empty() || tag[0] == '#') continue;
        auto v = parse_list(ss);
        if (tag == "C")
            C = v.at(0);
        else if (tag == "KAPPA")
            K = v.at(0);
        else if (tag == "STEP")
            STEP.push_back(v.at(0));
        else if (tag == "PARTNER")
            PARTNER.push_back(v.at(0));
        else if (tag == "DOWNLINK")
            DOWNLINK.push_back(v.at(0));
        else if (tag == "LEVEL1_NBR")
            LEVEL1_NBR.push_back(v.at(0));
        else if (tag == "BALL2")
            BALL2.push_back(v.at(0));
        else if (tag == "R_LOOP")
            R_LOOP.push_back(v);
        else if (tag == "GAMMA")
            GAMMA = v;
        else {
            fprintf(stderr, "unknown tag %s\n", tag.c_str());
            exit(3);
        }
    }
    Cpow[0] = ident();
    for (int j = 1; j < 5; j++) Cpow[j] = mnorm(mmul(Cpow[j - 1], C));
    Kpow[0] = ident();
    for (int j = 1; j < 4; j++) Kpow[j] = mnorm(mmul(Kpow[j - 1], K));
    printf(
        "region_input.txt: %zu steps, %zu level-one neighbors, %zu partners, %zu down-link points, %zu points within distance two, %zu loops of R, gamma of %zu edges\n",
        STEP.size(), LEVEL1_NBR.size(), PARTNER.size(), DOWNLINK.size(), BALL2.size(), R_LOOP.size(),
        GAMMA.empty() ? (size_t)0 : GAMMA.size() - 1);
}
template <class T> static void wvec(const string& fn, const vector<T>& v) {
    FILE* f = fopen(fn.c_str(), "wb");
    size_t n = v.size();
    fwrite(&n, sizeof n, 1, f);
    if (n) fwrite(v.data(), sizeof(T), n, f);
    fclose(f);
}
// level-one vertices g L_1: L_1 and its level-one neighbors, then `steps` rounds of partners g p_i L_1
static vector<Mat> level_one_vertices(int steps) {
    unordered_map<Mat, int, MH> seen;
    vector<Mat> T;
    auto add = [&](const Mat& g) {
        Mat k = key_level1(g);
        if (!seen.count(k)) {
            seen[k] = T.size();
            T.push_back(mnorm(g));
        }
    };
    add(ident());
    for (auto& u : LEVEL1_NBR) add(u);
    size_t lo = 0;
    for (int s = 0; s < steps; s++) {
        size_t hi = T.size();
        for (size_t i = lo; i < hi; i++)
            for (auto& p : PARTNER) add(mmul(T[i], p));
        lo = hi;
    }
    return T;
}
int main(int argc, char** argv) {
    if (argc < 2) {
        fprintf(stderr, "usage: region DIR\n");
        return 1;
    }
    cm::chdir_data(argv[0]);
    string dir = argv[1];
    filesystem::create_directories(dir);
    load("region_input.txt");
    // the 157 level-one vertices
    vector<Mat> T = level_one_vertices(0);
    printf("level-one vertices: %zu (L_1 and its level-one neighbors), ", T.size());
    T = level_one_vertices(1);
    printf("%zu with their partners\n", T.size());
    fflush(stdout);
    // the group points of Y
    unordered_map<Mat, int, MH> idx;
    vector<Mat> V;
    auto addv = [&](const Mat& g) -> int {
        Mat k = key_point(g);
        auto it = idx.find(k);
        if (it != idx.end()) return it->second;
        int id = V.size();
        idx[k] = id;
        V.push_back(k);
        return id;
    };
    for (auto& g : BALL2) addv(g);
    vector<int> rcells;
    size_t nloops = 0;
    for (auto& g : T)
        for (auto& lp : R_LOOP) {
            vector<Mat> layer;
            for (size_t j = 0; j + 1 < lp.size(); j++) {
                Mat x = mnorm(mmul(g, lp[j]));
                rcells.push_back(addv(x));
                layer.push_back(x);
            }
            nloops++;
            for (auto& x : layer)
                for (auto& s : STEP) {
                    Mat y = mnorm(mmul(x, s));
                    Mat k = key_point(y);
                    if (!idx.count(k)) {
                        idx[k] = V.size();
                        V.push_back(k);
                    }
                }  // neighbors
        }
    vector<int> gcells;
    for (auto& g : T)
        for (auto& x : GAMMA) gcells.push_back(addv(mnorm(mmul(g, x))));
    size_t rlen = R_LOOP.empty() ? 0 : R_LOOP[0].size() - 1;
    for (auto& lp : R_LOOP)
        if (lp.size() - 1 != rlen) rlen = 0;
    printf(
        "Y: %zu group points; %zu translates of the loop of R (%zu edges each), %zu translates of gamma (%zu edges)\n",
        V.size(), nloops, rlen, T.size(), GAMMA.size() - 1);
    fflush(stdout);
    // the edges of Y
    vector<pair<int, int>> E;
    for (size_t i = 0; i < V.size(); i++)
        for (auto& s : STEP) {
            Mat k = key_point(mmul(V[i], s));
            auto it = idx.find(k);
            if (it != idx.end() && (size_t)it->second > i) E.push_back({(int)i, it->second});
        }
    printf("Y: %zu edges\n", E.size());
    fflush(stdout);
    // the level-one vertices of W: L_1 and its 40 level-one neighbors
    vector<Mat> T1 = level_one_vertices(0);
    unordered_map<Mat, int, MH> tk;
    for (size_t a = 0; a < T1.size(); a++) tk[key_level1(T1[a])] = a;
    vector<pair<int, int>> Ed, El;
    for (size_t a = 0; a < T1.size(); a++) {
        for (auto& y : DOWNLINK) {
            Mat k = key_point(mmul(T1[a], y));
            auto it = idx.find(k);
            if (it != idx.end()) Ed.push_back({it->second, (int)a});
        }
        for (auto& u : LEVEL1_NBR) {
            Mat k = key_level1(mmul(T1[a], u));
            auto it = tk.find(k);
            if (it != tk.end() && (size_t)it->second > a) El.push_back({(int)a, it->second});
        }
    }
    printf("W: %zu level-one vertices; %zu edges to group points of Y, %zu edges among themselves\n", T1.size(),
           Ed.size(), El.size());
    wvec(dir + "/verts.bin", V);
    wvec(dir + "/edges.bin", E);
    wvec(dir + "/r_cells.bin", rcells);
    wvec(dir + "/gamma_cells.bin", gcells);
    wvec(dir + "/w_down.bin", Ed);
    wvec(dir + "/w_level1.bin", El);
    return 0;
}
