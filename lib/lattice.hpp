// Shared header for the programs of Appendix A of the dissertation; see README.md.
// (C2) Vertex keys and neighbors.  A vertex of the building of GL_m(F_2((u))), u = t^-1, is the class of the lattice
// spanned by the columns of a Laurent matrix.  Its key is the Howell normal form of a basis of the lattice over
// F_2[u]/(u^64), after scaling the lattice to minimal u-valuation 0; equal keys mean equal vertices as long as the
// elementary divisors span fewer than 64 powers of u (the programs check this for every key they compute).
// Subspaces of F_2^m (m <= 6) are bit masks over the 2^m vectors: bit v is set iff the vector v lies in the subspace.
#pragma once
#include "f2.hpp"

namespace lat {
using namespace f2;
const int NB = 64;

inline u64 pmulu(u64 a, u64 b) {  // product in F_2[u]/(u^64)
    u64 r = 0;
    if (__builtin_popcountll(a) < __builtin_popcountll(b)) std::swap(a, b);
    while (b) {
        int k = __builtin_ctzll(b);
        r ^= a << k;
        b &= b - 1;
    }
    return r;
}
inline int valu(u64 a) { return a ? __builtin_ctzll(a) : NB; }
inline u64 unit_inv(u64 a) {
    u64 x = 1;
    for (int k = 0; k < 6; k++) x = pmulu(pmulu(x, x), a);
    cm::check(pmulu(a, x) == 1, "unit inverse");
    return x;
}

typedef std::vector<u64> Key;
struct KeyHash {
    size_t operator()(const Key& k) const {
        size_t h = 0xcbf29ce484222325ULL;
        for (u64 x : k) h = (h ^ (x * 0x9E3779B97F4A7C15ULL)) * 0x100000001B3ULL;
        return h;
    }
};
template <class V> using KeyMap = std::unordered_map<Key, V, KeyHash>;
typedef std::unordered_set<Key, KeyHash> KeySet;

// the lattice A O^m as columns over F_2[u], scaled so that the least u-valuation is 0
inline std::vector<std::vector<u64>> to_u(const LMat& A) {
    int m = A.r, hi = maxexp(A);
    std::vector<std::vector<u64>> cols(A.c, std::vector<u64>(m, 0));
    for (int i = 0; i < m; i++)
        for (int j = 0; j < A.c; j++)
            for (int e : A(i, j).exps()) {
                int d = hi - e;
                cm::check(d < NB - 4, "lattice spread too large for the vertex key");
                cols[j][i] |= (u64)1 << d;
            }
    return cols;
}
// Howell normal form of the column span over F_2[u]/(u^64): one (possibly zero) column per pivot row
inline std::vector<std::vector<u64>> howell(std::vector<std::vector<u64>> pool, int m) {
    std::vector<std::vector<u64>> piv(m);
    for (int r = 0; r < m; r++) {
        int bi = -1;
        for (int i = 0; i < (int)pool.size(); i++)
            if (pool[i][r] && (bi < 0 || valu(pool[i][r]) < valu(pool[bi][r]))) bi = i;
        if (bi < 0) continue;
        std::vector<u64> best = pool[bi];
        pool.erase(pool.begin() + bi);
        int v = valu(best[r]);
        u64 inv = unit_inv(best[r] >> v);
        for (auto& x : best) x = pmulu(x, inv);
        for (auto& c : pool)
            if (c[r]) {
                u64 q = c[r] >> v;
                for (int i = 0; i < m; i++) c[i] ^= pmulu(q, best[i]);
            }
        piv[r] = best;
        std::vector<u64> extra(m);
        bool any = false;
        for (int i = 0; i < m; i++) {
            extra[i] = v ? best[i] << (NB - v) : 0;
            if (extra[i]) any = true;
        }
        if (any) pool.push_back(extra);
    }
    for (int r = 0; r < m; r++) {
        if (piv[r].empty()) continue;
        for (int r2 = r + 1; r2 < m; r2++) {
            if (piv[r2].empty()) continue;
            u64 q = piv[r][r2] >> valu(piv[r2][r2]);
            if (q)
                for (int i = 0; i < m; i++) piv[r][i] ^= pmulu(q, piv[r2][i]);
        }
    }
    for (auto& c : piv)
        if (c.empty()) c.assign(m, 0);
    return piv;
}
inline Key key(const LMat& A) {
    auto H = howell(to_u(A), A.r);
    Key k;
    k.reserve(A.r * A.r);
    for (auto& c : H)
        for (u64 x : c) k.push_back(x);
    return k;
}
// graph distance from [I] to [A]: least k with u^k O^m in the lattice (computed from its Howell form)
inline int spread(const LMat& A) {
    int m = A.r;
    auto H = howell(to_u(A), m);
    auto member = [&](std::vector<u64> w) {
        for (int r = 0; r < m; r++) {
            const auto& c = H[r];
            bool zc = true;
            for (u64 x : c)
                if (x) zc = false;
            if (zc) {
                if (w[r]) return false;
                continue;
            }
            if (w[r]) {
                int v = valu(c[r]);
                if (valu(w[r]) < v) return false;
                u64 q = w[r] >> v;
                for (int i = 0; i < m; i++) w[i] ^= pmulu(q, c[i]);
            }
        }
        for (u64 x : w)
            if (x) return false;
        return true;
    };
    for (int k = 0;; k++) {
        bool all = true;
        for (int j = 0; j < m && all; j++) {
            std::vector<u64> w(m, 0);
            w[j] = (u64)1 << k;
            if (!member(w)) all = false;
        }
        if (all) return k;
        if (k > NB - 5) return k;
    }
}

// ------------------------------------------------------------------------------------------------ subspaces of F_2^m
typedef u64 Sub;  // m <= 6
inline int popc(Sub s) { return __builtin_popcountll(s); }
inline int dim(Sub s) { return 63 - __builtin_clzll((u64)popc(s)); }
inline bool contains(Sub W, int v) { return (W >> v) & 1; }
inline bool subset(Sub a, Sub b) { return (a & ~b) == 0; }
inline bool psubset(Sub a, Sub b) { return a != b && subset(a, b); }
inline bool nested(Sub a, Sub b) { return subset(a, b) || subset(b, a); }
inline std::vector<int> elems(Sub s) {
    std::vector<int> v;
    for (int x = 0; x < 64; x++)
        if ((s >> x) & 1) v.push_back(x);
    return v;
}
inline Sub span(const std::vector<int>& gens) {
    Sub S = 1;
    for (int g : gens) {
        Sub T = S;
        for (int x = 0; x < 64; x++)
            if ((S >> x) & 1) T |= (Sub)1 << (x ^ g);
        S = T;
    }
    return S;
}
inline std::string substr_(Sub s) { return cm::vecstr(elems(s)); }
// a subspace as a span <v_1, ..., v_k> of vectors written in the basis eps_1, eps_2, ... (bit i of a vector <-> eps_{i+1});
// the v_i are the elements taken greedily in increasing order
inline std::string spanstr(Sub s, const char* e = "e") {
    std::vector<int> basis;
    Sub S = 1;
    for (int x : elems(s))
        if (!((S >> x) & 1)) {
            basis.push_back(x);
            S = span(basis);
        }
    std::string out = "<";
    for (size_t k = 0; k < basis.size(); k++) {
        if (k) out += ", ";
        bool first = true;
        for (int i = 0; i < 6; i++)
            if ((basis[k] >> i) & 1) {
                out += (first ? "" : "+") + std::string(e) + std::to_string(i + 1);
                first = false;
            }
    }
    return out + ">";
}
// all proper nonzero subspaces; order 0: by (dimension, sorted elements) [stab_mod2]; order 1: by sorted elements [n = 5 tables]
inline std::vector<Sub> subspaces(int m, int order = 0) {
    std::set<Sub> out;
    int N = 1 << m;
    std::function<void(int, int, std::vector<int>&)> rec = [&](int start, int k, std::vector<int>& g) {
        if (k > 0 && k < m) {
            Sub s = span(g);
            if (popc(s) == (1 << k)) out.insert(s);
        }
        if (k + 1 >= m) return;
        for (int v = start; v < N; v++) {
            g.push_back(v);
            Sub s = span(g);
            if (popc(s) == (2 << k)) rec(v + 1, k + 1, g);
            g.pop_back();
        }
    };
    std::vector<int> g;
    rec(1, 0, g);
    std::vector<Sub> v(out.begin(), out.end());
    std::sort(v.begin(), v.end(), [&](Sub a, Sub b) {
        auto ea = elems(a), eb = elems(b);
        if (order == 0 && ea.size() != eb.size()) return ea.size() < eb.size();
        return ea < eb;
    });
    return v;
}
// greedy basis of W and complement (as in the text: reduce each vector by min(r, r ^ b))
inline void basis_comp(const std::vector<int>& vs, int m, std::vector<int>& basis, std::vector<int>& comp) {
    basis.clear();
    comp.clear();
    for (int v : vs) {
        int r = v;
        for (int b : basis) r = std::min(r, r ^ b);
        if (r) basis.push_back(r);
    }
    for (int v = 1; v < (1 << m); v++) {
        int r = v;
        for (int b : basis) r = std::min(r, r ^ b);
        for (int b : comp) r = std::min(r, r ^ b);
        if (r) comp.push_back(r);
    }
}
// the lattice spanned by the vectors vs (exponent 0) and u^k times a complement: columns t^0 b, t^-k c
inline LMat lattice_of(const std::vector<int>& vs, int m, int k) {
    std::vector<int> basis, comp;
    basis_comp(vs, m, basis, comp);
    LMat A(m, m);
    int j = 0;
    for (int b : basis) {
        for (int i = 0; i < m; i++)
            if ((b >> i) & 1) A(i, j) = ONE;
        j++;
    }
    for (int c : comp) {
        for (int i = 0; i < m; i++)
            if ((c >> i) & 1) A(i, j) = L2::mono(-k);
        j++;
    }
    return A;
}
// the neighbor lattice Lambda_W of [I] attached to the subspace W
inline LMat BW(Sub W, int m) {
    auto e = elems(W);
    return lattice_of(e, m, 1);
}
inline LMat BWc(Sub W, int m, int c) {
    auto e = elems(W);
    return lattice_of(e, m, c);
}
// action of a constant matrix over F_2 on vectors and subspaces
typedef std::vector<std::vector<int>> CMat;
inline int actv(const CMat& M, int v) {
    int m = M.size(), r = 0;
    for (int i = 0; i < m; i++) {
        int s = 0;
        for (int j = 0; j < m; j++) s ^= M[i][j] & ((v >> j) & 1);
        r |= s << i;
    }
    return r;
}
inline Sub acts(const CMat& M, Sub W) {
    Sub r = 0;
    for (int v : elems(W)) r |= (Sub)1 << actv(M, v);
    return r;
}
inline CMat cmul(const CMat& A, const CMat& B) {
    int m = A.size();
    CMat C(m, std::vector<int>(m, 0));
    for (int i = 0; i < m; i++)
        for (int k = 0; k < m; k++)
            if (A[i][k])
                for (int j = 0; j < m; j++) C[i][j] ^= B[k][j];
    return C;
}
inline CMat cid(int m) {
    CMat I(m, std::vector<int>(m, 0));
    for (int i = 0; i < m; i++) I[i][i] = 1;
    return I;
}
inline int cdet(CMat A) {
    int m = A.size();
    for (int c = 0; c < m; c++) {
        int p = -1;
        for (int r = c; r < m; r++)
            if (A[r][c]) {
                p = r;
                break;
            }
        if (p < 0) return 0;
        std::swap(A[c], A[p]);
        for (int r = 0; r < m; r++)
            if (r != c && A[r][c])
                for (int j = 0; j < m; j++) A[r][j] ^= A[c][j];
    }
    return 1;
}
// the group generated by constant matrices
inline std::set<CMat> gl_closure(const std::vector<CMat>& gens, int m) {
    std::set<CMat> S{cid(m)};
    std::vector<CMat> fr{cid(m)};
    while (!fr.empty()) {
        std::vector<CMat> nf;
        for (auto& a : fr)
            for (auto& g : gens) {
                CMat c = cmul(a, g);
                if (S.insert(c).second) nf.push_back(c);
            }
        fr = nf;
    }
    return S;
}
inline std::string cmatstr(const CMat& M) {
    std::string s = "(";
    for (size_t i = 0; i < M.size(); i++) {
        s += i ? ", (" : "(";
        for (size_t j = 0; j < M[i].size(); j++) s += (j ? ", " : "") + std::to_string(M[i][j]);
        s += M[i].size() == 1 ? ",)" : ")";
    }
    return s + ")";
}

// elementary divisors of the lattice A O^m relative to O^m (u-adic, from the minors) and the link vertex of [I] that the
// class [A] is, if it is a neighbor of [I]: the subspace A O^m / u O^m after scaling (bldg)
inline std::vector<int> elem_divisors(const LMat& A) {
    int m = A.r;
    std::vector<int> e{0};
    for (int k = 1; k <= m; k++) {
        int best = INT_MAX;
        std::vector<int> rows(k), cols(k);
        std::function<void(int, int, std::vector<int>&, std::vector<std::vector<int>>&)> comb =
            [&](int s, int d, std::vector<int>& cur, std::vector<std::vector<int>>& out) {
                if (d == k) {
                    out.push_back(cur);
                    return;
                }
                for (int i = s; i < m; i++) {
                    cur.push_back(i);
                    comb(i + 1, d + 1, cur, out);
                    cur.pop_back();
                }
            };
        std::vector<std::vector<int>> subs;
        std::vector<int> cur;
        comb(0, 0, cur, subs);
        for (auto& R : subs)
            for (auto& C : subs) {
                LMat B(k, k);
                for (int a = 0; a < k; a++)
                    for (int b = 0; b < k; b++) B(a, b) = A(R[a], C[b]);
                L2 d = det(B);
                if (d.b) best = std::min(best, -d.deg());
            }
        e.push_back(best);
    }
    std::vector<int> out;
    for (int k = 1; k <= m; k++) out.push_back(e[k] - e[k - 1]);
    return out;
}
inline bool link_vertex(const LMat& A, Sub& W) {
    int m = A.r;
    auto a = elem_divisors(A);
    int mx = *std::max_element(a.begin(), a.end()), mn = *std::min_element(a.begin(), a.end());
    if (mx - mn != 1) return false;
    LMat B = scale(A, a[0]);
    std::vector<int> cols(m, 0);
    for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++)
            if (B(i, j).coeff(0)) cols[j] |= 1 << i;
    std::vector<int> basis, comp;
    basis_comp(cols, m, basis, comp);
    W = span(basis);
    return true;
}
}  // namespace lat
