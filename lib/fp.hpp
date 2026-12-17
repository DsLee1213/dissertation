// Shared header for the programs of Appendix A of the dissertation; see README.md.
// Laurent polynomials over F_p (any prime p, including 2) as sparse maps exponent -> coefficient, with matrices over
// them, in the conventions of Cooper and Long: the variable s with t = s^2, the involution s -> s^-1, Squier's form
// J_ii = -(s + s^-1), J_{i,i+1} = s^-1, J_{i+1,i} = s, and the reduced Burau matrices (row i: t, -t, 1).  Matrices are
// normalized modulo homotheties c s^k (least exponent 0, first nonzero leading coefficient 1).  Used for odd p in
// (C1), (C12), (C13) and (C15).
#pragma once
#include "stabenum.hpp"

namespace fp {
typedef std::map<int, int> P;
typedef std::vector<std::vector<P>> M;
inline int p = 3;
inline int md(long long x) {
    x %= p;
    return (int)(x < 0 ? x + p : x);
}
inline int inv(int a) {
    a = md(a);
    for (int x = 1; x < p; x++)
        if (a * x % p == 1) return x;
    cm::fail("no inverse mod p");
}
inline P add(const P& a, const P& b) {
    P r = a;
    for (auto& kv : b) {
        int v = md(r[kv.first] + kv.second);
        if (v)
            r[kv.first] = v;
        else
            r.erase(kv.first);
    }
    return r;
}
inline P neg(const P& a) {
    P r;
    for (auto& kv : a) r[kv.first] = md(-kv.second);
    return r;
}
inline P sub(const P& a, const P& b) { return add(a, neg(b)); }
inline P mul(const P& a, const P& b) {
    P r;
    for (auto& x : a)
        for (auto& y : b) {
            int e = x.first + y.first;
            int v = md(r[e] + (long long)x.second * y.second);
            if (v)
                r[e] = v;
            else
                r.erase(e);
        }
    return r;
}
inline P conj(const P& a) {
    P r;
    for (auto& kv : a) r[-kv.first] = kv.second;
    return r;
}
inline P scal(int c, const P& a) {
    P r;
    c = md(c);
    if (!c) return r;
    for (auto& kv : a) r[kv.first] = md((long long)c * kv.second);
    return r;
}
inline P shift(const P& a, int k) {
    P r;
    for (auto& kv : a) r[kv.first + k] = kv.second;
    return r;
}
inline P one() { return P{{0, 1}}; }
inline P mono(int e, int c = 1) {
    P r;
    if (md(c)) r[e] = md(c);
    return r;
}
inline int at(const P& a, int e) {
    auto it = a.find(e);
    return it == a.end() ? 0 : it->second;
}
inline int sumc(const P& a) {
    long long s = 0;
    for (auto& kv : a) s += kv.second;
    return md(s);
}  // value at s = 1 (t = 1)

inline M zeros(int r, int c) { return M(r, std::vector<P>(c)); }
inline M eye(int m) {
    M A = zeros(m, m);
    for (int i = 0; i < m; i++) A[i][i] = one();
    return A;
}
inline M mat_mul(const M& A, const M& B) {
    int r = A.size(), k = B.size(), c = B[0].size();
    M C = zeros(r, c);
    for (int i = 0; i < r; i++)
        for (int l = 0; l < k; l++) {
            if (A[i][l].empty()) continue;
            for (int j = 0; j < c; j++)
                if (!B[l][j].empty()) C[i][j] = add(C[i][j], mul(A[i][l], B[l][j]));
        }
    return C;
}
inline M T(const M& A) {
    M B = zeros(A[0].size(), A.size());
    for (size_t i = 0; i < A.size(); i++)
        for (size_t j = 0; j < A[0].size(); j++) B[j][i] = A[i][j];
    return B;
}
inline M conjm(const M& A) {
    M B = A;
    for (auto& r : B)
        for (auto& e : r) e = conj(e);
    return B;
}
inline M conjT(const M& A) { return T(conjm(A)); }
inline bool eq(const M& A, const M& B) { return A == B; }
inline P minor(const M& A, const std::vector<int>& rows, const std::vector<int>& cols) {
    int k = rows.size();
    P tot;
    std::vector<int> perm(k);
    std::iota(perm.begin(), perm.end(), 0);
    do {
        int sgn = 1;
        for (int a = 0; a < k; a++)
            for (int b = a + 1; b < k; b++)
                if (perm[a] > perm[b]) sgn = -sgn;
        P term = one();
        for (int a = 0; a < k && !term.empty(); a++) term = mul(term, A[rows[a]][cols[perm[a]]]);
        tot = add(tot, scal(sgn, term));
    } while (std::next_permutation(perm.begin(), perm.end()));
    return tot;
}
inline std::vector<int> range_skip(int m, int skip) {
    std::vector<int> v;
    for (int i = 0; i < m; i++)
        if (i != skip) v.push_back(i);
    return v;
}
inline std::vector<int> range_(int m) {
    std::vector<int> v(m);
    std::iota(v.begin(), v.end(), 0);
    return v;
}
inline M adjugate(const M& A) {
    int m = A.size();
    M B = zeros(m, m);
    for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++)
            B[i][j] = scal(((i + j) % 2) ? -1 : 1, m == 1 ? one() : minor(A, range_skip(m, j), range_skip(m, i)));
    return B;
}
inline M inverse(const M& A) {  // A with monomial determinant
    int m = A.size();
    P d = minor(A, range_(m), range_(m));
    cm::check(d.size() == 1, "determinant not a monomial");
    int k = d.begin()->first, ic = inv(d.begin()->second);
    M B = adjugate(A);
    for (auto& r : B)
        for (auto& e : r) e = scal(ic, shift(e, -k));
    return B;
}
inline M norm(const M& A) {
    int lo = INT_MAX;
    for (auto& r : A)
        for (auto& e : r)
            if (!e.empty()) lo = std::min(lo, e.begin()->first);
    if (lo == INT_MAX) return A;
    M B = A;
    for (auto& r : B)
        for (auto& e : r) e = shift(e, -lo);
    for (auto& r : B)
        for (auto& e : r)
            if (!e.empty()) {
                int ic = inv(e.begin()->second);
                for (auto& rr : B)
                    for (auto& x : rr) x = scal(ic, x);
                return B;
            }
    return B;
}
inline std::string key(const M& A) {
    std::string s;
    for (auto& r : A) {
        for (auto& e : r) {
            for (auto& kv : e) s += std::to_string(kv.first) + ":" + std::to_string(kv.second) + ",";
            s += "|";
        }
        s += ";";
    }
    return s;
}
// reduced Burau matrix in s (t = s^2): row i is (.., s^2, -s^2, 1, ..)
inline M burau_s(int n, int i) {
    int m = n - 1;
    M A = eye(m);
    int r = i - 1;
    A[r][r] = mono(2, -1);
    if (i > 1) A[r][r - 1] = mono(2);
    if (i < m) A[r][r + 1] = one();
    return A;
}
inline M Jsq(int m) {
    M J = zeros(m, m);
    for (int i = 0; i < m; i++) {
        J[i][i] = add(mono(1, -1), mono(-1, -1));
        if (i + 1 < m) {
            J[i][i + 1] = mono(-1);
            J[i + 1][i] = mono(1);
        }
    }
    return J;
}
inline M t_to_s(const M& A) {
    M B = A;
    for (auto& r : B)
        for (auto& e : r) {
            P x;
            for (auto& kv : e) x[2 * kv.first] = kv.second;
            e = x;
        }
    return B;
}
// value at t = 1 (s = 1)
typedef std::vector<std::vector<int>> CM;
inline CM at1(const M& A) {
    CM R(A.size(), std::vector<int>(A[0].size()));
    for (size_t i = 0; i < A.size(); i++)
        for (size_t j = 0; j < A[0].size(); j++) R[i][j] = sumc(A[i][j]);
    return R;
}
inline CM cmul(const CM& A, const CM& B) {
    int r = A.size(), k = B.size(), c = B[0].size();
    CM C(r, std::vector<int>(c, 0));
    for (int i = 0; i < r; i++)
        for (int l = 0; l < k; l++)
            if (A[i][l])
                for (int j = 0; j < c; j++) C[i][j] = md(C[i][j] + A[i][l] * B[l][j]);
    return C;
}
inline CM cscal(int c, const CM& A) {
    CM B = A;
    for (auto& r : B)
        for (auto& x : r) x = md((long long)c * x);
    return B;
}
// the image of S_n at t = 1 (reduced permutation representation, generated by the Burau matrices at t = 1)
inline std::set<CM> sn_image(int n) {
    int m = n - 1;
    std::vector<CM> G;
    for (int i = 1; i < n; i++) G.push_back(at1(burau_s(n, i)));
    CM I(m, std::vector<int>(m, 0));
    for (int i = 0; i < m; i++) I[i][i] = 1;
    std::set<CM> S{I};
    std::vector<CM> fr{I};
    while (!fr.empty()) {
        std::vector<CM> nf;
        for (auto& a : fr)
            for (auto& g : G) {
                CM c = cmul(a, g);
                if (S.insert(c).second) nf.push_back(c);
            }
        fr = nf;
    }
    return S;
}
inline std::string cmstr(const CM& A) {
    std::string s = "[";
    for (size_t i = 0; i < A.size(); i++) s += (i ? ", " : "") + cm::vecstr(A[i]);
    return s + "]";
}

// subspaces of F_p^m as reduced row echelon bases, in the order (dimension, basis)
typedef std::vector<int> V;
inline std::pair<std::vector<V>, std::vector<int>> rref(std::vector<V> rows, int m) {
    std::vector<int> piv;
    int r = 0;
    for (int c = 0; c < m; c++) {
        int pr = -1;
        for (int i = r; i < (int)rows.size(); i++)
            if (md(rows[i][c])) {
                pr = i;
                break;
            }
        if (pr < 0) continue;
        std::swap(rows[r], rows[pr]);
        int iv = inv(rows[r][c]);
        for (auto& x : rows[r]) x = md((long long)x * iv);
        for (int i = 0; i < (int)rows.size(); i++)
            if (i != r && md(rows[i][c])) {
                int f = rows[i][c];
                for (int j = 0; j < m; j++) rows[i][j] = md(rows[i][j] - (long long)f * rows[r][j]);
            }
        piv.push_back(c);
        r++;
    }
    rows.resize(r);
    return {rows, piv};
}
inline std::vector<std::vector<V>> subspaces(int m) {
    std::vector<V> vecs;
    {
        V v(m, 0);
        std::function<void(int)> rec = [&](int i) {
            if (i == m) {
                bool nz = false;
                for (int x : v)
                    if (x) nz = true;
                if (nz) vecs.push_back(v);
                return;
            }
            for (int c = 0; c < p; c++) {
                v[i] = c;
                rec(i + 1);
            }
        };
        rec(0);
    }
    std::set<V> lines;
    for (auto& v : vecs) lines.insert(rref({v}, m).first[0]);
    std::set<std::vector<V>> out, layer;
    for (auto& l : lines) layer.insert({l});
    for (int k = 1; k < m; k++) {
        for (auto& b : layer) out.insert(b);
        std::set<std::vector<V>> nxt;
        if (k + 1 < m)
            for (auto& b : layer)
                for (auto& l : lines) {
                    auto bb = b;
                    bb.push_back(l);
                    auto r = rref(bb, m).first;
                    if ((int)r.size() == k + 1) nxt.insert(r);
                }
        layer = nxt;
    }
    std::vector<std::vector<V>> v(out.begin(), out.end());
    std::sort(v.begin(), v.end(), [](const std::vector<V>& a, const std::vector<V>& b) {
        if (a.size() != b.size()) return a.size() < b.size();
        return a < b;
    });
    return v;
}
inline std::vector<V> complement(const std::vector<V>& basis, int m) {
    std::vector<V> comp;
    V v(m, 0);
    std::function<bool(int)> rec = [&](int i) -> bool {
        if (i == m) {
            bool nz = false;
            for (int x : v)
                if (x) nz = true;
            if (!nz) return false;
            std::vector<V> all = basis;
            all.insert(all.end(), comp.begin(), comp.end());
            all.push_back(v);
            if (rref(all, m).first.size() == basis.size() + comp.size() + 1) comp.push_back(v);
            return basis.size() + comp.size() == (size_t)m;
        }
        for (int c = 0; c < p; c++) {
            v[i] = c;
            if (rec(i + 1)) return true;
        }
        return false;
    };
    rec(0);
    return comp;
}
// the neighbor lattice of the standard lattice attached to W: columns the basis of W (s^0) and a complement (s^-2)
inline M BW(const std::vector<V>& basis, int m) {
    auto comp = complement(basis, m);
    std::vector<std::pair<V, int>> cols;
    for (auto& b : basis) cols.push_back({b, 0});
    for (auto& c : comp) cols.push_back({c, -2});
    M A = zeros(m, m);
    for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++)
            if (md(cols[j].first[i])) A[i][j] = mono(cols[j].second, cols[j].first[i]);
    return A;
}
// stabilizers and transporters (Lemma 10.7) in this format: h = Lam2 U Lam1^-1, normalized, distinct
inline std::vector<M> transporter(const M& Lam1, const M& Lam2, int cap = 0) {
    int m = Lam1.size();
    se::Enum E{p, m};
    auto sols = E.run(Lam1, Lam2, cap == 1);
    M L1i = inverse(Lam1);
    std::set<std::string> seen;
    std::vector<M> out;
    for (auto& U : sols) {
        M h = norm(mat_mul(mat_mul(Lam2, U), L1i));
        if (seen.insert(key(h)).second) out.push_back(h);
        if (cap && (int)out.size() >= cap) break;
    }
    return out;
}
inline std::vector<M> stab_H(const M& Lam) { return transporter(Lam, Lam); }
}  // namespace fp
