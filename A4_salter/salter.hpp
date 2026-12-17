// (C15) The extension criterion. Appendix A of the dissertation; see README.md.
// Salter's criterion (Lemma 12.2) for small (n,p): for h in U_n(p) (matrices in t), extend h^T to the unreduced lattice
// through the vector lambda solved over F_p(t) (Cramer's rule with the Gram matrix J_L of Squier's matrix J_n on the
// sum-zero lattice, basis f_k = e_k - e_{k+1}); (E) is the integrality of lambda, and (P) asks that the extension A_h be a
// permutation matrix at t = 1.  extends(h) returns "lambda not integral" if (E) fails, "A(1) not a permutation" if (P)
// fails, and "IN" if h lies in Salter's target Gamma'_{n,p} (also "not J_L-unitary" or "norm fails" for inputs that
// are not isometries).
#pragma once
#include "../lib/fp.hpp"

namespace salter {
using namespace fp;
// exact division of Laurent polynomials f / d over F_p; false if not exact
inline bool ldiv(const P& f0, const P& d, P& q) {
    q.clear();
    if (f0.empty()) return true;
    P f = f0;
    int dmax = d.rbegin()->first, dmin = d.begin()->first, ic = inv(d.rbegin()->second);
    while (!f.empty()) {
        int top = f.rbegin()->first;
        if (top - dmax < f.begin()->first - dmin) return false;
        int k = top - dmax, c = md((long long)f.rbegin()->second * ic);
        q = add(q, mono(k, c));
        f = sub(f, shift(scal(c, d), k));
    }
    return true;
}
struct Criterion {
    int n, m;
    M J, Pm, Pinv, JL, bcol, adjJ;
    P dJL;
    explicit Criterion(int n_) : n(n_), m(n_ - 1) {
        J = zeros(n, n);
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) J[i][j] = i == j ? one() : i < j ? mono(-1, -1) : mono(1, -1);
        Pm = zeros(n, n);
        for (int k = 0; k < m; k++) {
            Pm[k][k] = one();
            Pm[k][k + 1] = mono(0, -1);
        }
        Pm[m][m] = one();
        Pinv = inverse(Pm);
        M Jp = mat_mul(mat_mul(Pm, J), T(Pm));
        JL = zeros(m, m);
        bcol = zeros(m, 1);
        for (int i = 0; i < m; i++) {
            for (int j = 0; j < m; j++) JL[i][j] = Jp[i][j];
            bcol[i][0] = Jp[i][m];
        }
        dJL = minor(JL, range_(m), range_(m));
        adjJ = adjugate(JL);
    }
    std::string extends(const M& ht) const {
        M R = T(ht);
        if (!eq(mat_mul(mat_mul(conjm(R), JL), T(R)), JL)) return "not J_L-unitary";
        M Rbi = inverse(conjm(R)), y = mat_mul(Rbi, bcol), rhs = zeros(m, 1);
        for (int i = 0; i < m; i++) rhs[i][0] = sub(y[i][0], bcol[i][0]);
        M num = mat_mul(adjJ, rhs);
        std::vector<P> lam(m);
        for (int i = 0; i < m; i++)
            if (!ldiv(num[i][0], dJL, lam[i])) return "lambda not integral";
        M Mx = zeros(n, n);
        for (int i = 0; i < m; i++)
            for (int j = 0; j < m; j++) Mx[i][j] = R[i][j];
        for (int j = 0; j < m; j++) Mx[m][j] = lam[j];
        Mx[m][m] = one();
        M A = mat_mul(mat_mul(Pinv, Mx), Pm);
        if (!eq(mat_mul(mat_mul(conjm(A), J), T(A)), J)) return "norm fails";
        CM A1 = at1(A);
        for (int i = 0; i < n; i++) {
            int ones = 0, nz = 0;
            for (int j = 0; j < n; j++) {
                if (A1[i][j]) nz++;
                if (A1[i][j] == 1) ones++;
            }
            if (!(nz == 1 && ones == 1)) return "A(1) not a permutation";
        }
        for (int j = 0; j < n; j++) {
            int ones = 0, nz = 0;
            for (int i = 0; i < n; i++) {
                if (A1[i][j]) nz++;
                if (A1[i][j] == 1) ones++;
            }
            if (!(nz == 1 && ones == 1)) return "A(1) not a permutation";
        }
        return "IN";
    }
};
// the stabilizer elements come in the variable s; to_t halves the exponents after a shift making them even
inline M to_t(const M& h) {
    bool even = true;
    for (auto& r : h)
        for (auto& e : r)
            for (auto& kv : e)
                if (kv.first % 2) even = false;
    int sh = even ? 0 : 1;
    M B = h;
    for (auto& r : B)
        for (auto& e : r) {
            P x;
            for (auto& kv : e) x[(kv.first + sh) / 2] = kv.second;
            e = x;
        }
    return B;
}
// classification of an element (in t): 'a' no scalar multiple has h(1) in S_n; 'b' in A+ but no homothety multiple
// extends; 'c' some multiple lies in Salter's target
inline char classify(const M& ht, const Criterion& C, const std::set<CM>& S) {
    int n = C.n;
    M hs;
    bool found = false;
    for (int sg = 1; sg < p && !found; sg++) {
        hs = ht;
        for (auto& r : hs)
            for (auto& e : r) e = scal(sg, e);
        if (S.count(at1(hs))) found = true;
    }
    if (!found) return 'a';
    for (int k = 0; k < 2 * n; k++) {
        M hk = hs;
        for (auto& r : hk)
            for (auto& e : r) e = shift(e, k);
        if (C.extends(hk) == "IN") return 'c';
    }
    return 'b';
}
}  // namespace salter
