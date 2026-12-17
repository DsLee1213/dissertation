// Shared header for the programs of Appendix A of the dissertation; see README.md.
// (C1) The certified enumeration of Lemma 10.7 for every prime p.  It lists all U in GL_m(O), O = F_p[[u]], u = s^-2, with
// U^* Jp2 U = Jp1, where Jpk = Lam_k^* J Lam_k and J is Squier's form J^S in the variable s (t = s^2, bar: s -> 1/s).
// Then h = Lam2 U Lam1^-1 runs over the transporters from [Lam1] to [Lam2] in H_n(p) modulo homotheties, and for
// Lam1 = Lam2 over the stabilizer.  The entries of U are polynomials in u of bounded degree (Lemma 10.7: the window is
// determined by the degrees of the Gram form and of its adjugate); the columns are found one at a time, the conditions
// against earlier columns are linear in the new coefficients and are solved by Gaussian elimination over F_p, and the
// quadratic diagonal condition is tested on each solution.  Solutions of non-unit determinant, which embed a lattice
// isometrically onto a proper sublattice, are discarded.
#pragma once
#include "lattice.hpp"

namespace se {
typedef std::map<int, int> Poly;  // Laurent polynomial in s: exponent -> coefficient mod p
typedef std::vector<std::vector<Poly>> PMat;

struct Enum {
    int p, m;
    Poly padd(const Poly& a, const Poly& b) const {
        Poly r = a;
        for (auto& kv : b) {
            int c = (r[kv.first] + kv.second) % p;
            if (c)
                r[kv.first] = c;
            else
                r.erase(kv.first);
        }
        return r;
    }
    Poly pmul(const Poly& a, const Poly& b) const {
        Poly r;
        for (auto& x : a)
            for (auto& y : b) {
                int e = x.first + y.first;
                int c = (r[e] + x.second * y.second) % p;
                if (c)
                    r[e] = c;
                else
                    r.erase(e);
            }
        return r;
    }
    Poly pscal(int s, const Poly& a) const {
        Poly r;
        for (auto& x : a) {
            int c = (x.second * s) % p;
            if (c) r[x.first] = c;
        }
        return r;
    }
    static Poly pconj(const Poly& a) {
        Poly r;
        for (auto& x : a) r[-x.first] = x.second;
        return r;
    }
    PMat mmul(const PMat& A, const PMat& B) const {
        PMat C(m, std::vector<Poly>(m));
        for (int i = 0; i < m; i++)
            for (int j = 0; j < m; j++) {
                Poly s;
                for (int k = 0; k < m; k++) s = padd(s, pmul(A[i][k], B[k][j]));
                C[i][j] = s;
            }
        return C;
    }
    PMat conjT(const PMat& A) const {
        PMat C(m, std::vector<Poly>(m));
        for (int i = 0; i < m; i++)
            for (int j = 0; j < m; j++) C[i][j] = pconj(A[j][i]);
        return C;
    }
    Poly minorP(const PMat& A, std::vector<int> rows, std::vector<int> cols) const {
        int k = rows.size();
        Poly tot;
        std::vector<int> perm(k);
        std::iota(perm.begin(), perm.end(), 0);
        do {
            int sgn = 1;
            for (int a = 0; a < k; a++)
                for (int b = a + 1; b < k; b++)
                    if (perm[a] > perm[b]) sgn = -sgn;
            Poly term;
            term[0] = 1;
            for (int a = 0; a < k; a++) term = pmul(term, A[rows[a]][cols[perm[a]]]);
            tot = padd(tot, pscal(((sgn % p) + p) % p, term));
        } while (std::next_permutation(perm.begin(), perm.end()));
        return tot;
    }
    static int maxdeg(const Poly& a) { return a.empty() ? -1000000 : a.rbegin()->first; }

    // all solutions U (entries polynomials in s^-2); first: stop at the first solution
    std::vector<PMat> run(const PMat& Lam1, const PMat& Lam2, bool first) const {
        PMat J(m, std::vector<Poly>(m));
        for (int i = 0; i < m; i++) {
            J[i][i][1] = p - 1;
            J[i][i][-1] = p - 1;
            if (i + 1 < m) {
                J[i][i + 1][-1] = 1;
                J[i + 1][i][1] = 1;
            }
        }
        PMat Jp1 = mmul(mmul(conjT(Lam1), J), Lam1), Jp2 = mmul(mmul(conjT(Lam2), J), Lam2);
        std::vector<int> all(m);
        std::iota(all.begin(), all.end(), 0);
        Poly det2 = minorP(Jp2, all, all);
        int dd = maxdeg(det2);
        std::vector<std::vector<int>> dJ1(m, std::vector<int>(m)), dA2(m, std::vector<int>(m));
        for (int i = 0; i < m; i++)
            for (int j = 0; j < m; j++) {
                dJ1[i][j] = maxdeg(Jp1[i][j]);
                std::vector<int> rr, cc;
                for (int r = 0; r < m; r++)
                    if (r != j) rr.push_back(r);
                for (int c = 0; c < m; c++)
                    if (c != i) cc.push_back(c);
                Poly mn = minorP(Jp2, rr, cc);
                dA2[i][j] = mn.empty() ? -1000000 : maxdeg(mn) - dd;
            }
        std::vector<std::vector<int>> B(m, std::vector<int>(m)), Du(m, std::vector<int>(m));
        int Dmax = 0, Bmax = -1000000;
        for (int i = 0; i < m; i++)
            for (int j = 0; j < m; j++) {
                int b = -2000000;
                for (int k = 0; k < m; k++)
                    for (int l = 0; l < m; l++) b = std::max(b, dJ1[i][k] + dA2[l][j]);
                B[i][j] = b;
                Bmax = std::max(Bmax, b);
            }
        if (Bmax < -100000) return {};
        for (int i = 0; i < m; i++)
            for (int j = 0; j < m; j++) {
                Du[i][j] = std::max(0, B[j][i] / 2);
                if (B[j][i] < 0) Du[i][j] = 0;
                Dmax = std::max(Dmax, Du[i][j]);
            }
        int lo = 1000000, hi = -1000000;
        for (auto* Jx : {&Jp2, &Jp1})
            for (auto& r : *Jx)
                for (auto& e : r)
                    if (!e.empty()) {
                        lo = std::min(lo, e.begin()->first);
                        hi = std::max(hi, e.rbegin()->first);
                    }
        int LO = lo - 2 * Dmax - 2, HI = hi + 2 * Dmax + 2, NBp = HI - LO + 1;
        std::vector<std::vector<std::pair<int, int>>> vars(m);
        for (int j = 0; j < m; j++)
            for (int i = 0; i < m; i++)
                for (int e = 0; e <= Du[i][j]; e++) vars[j].push_back({i, e});
        // P[a][b][al][be] = coefficient vector of s^{2e-2f} Jp2[i][k]
        std::vector<std::vector<std::vector<std::vector<std::vector<int>>>>> P(
            m, std::vector<std::vector<std::vector<std::vector<int>>>>(m));
        for (int a = 0; a < m; a++)
            for (int b = 0; b < m; b++) {
                int na = vars[a].size(), nb = vars[b].size();
                P[a][b].assign(na, std::vector<std::vector<int>>(nb, std::vector<int>(NBp, 0)));
                for (int al = 0; al < na; al++)
                    for (int be = 0; be < nb; be++) {
                        int i = vars[a][al].first, e = vars[a][al].second, k = vars[b][be].first,
                            f = vars[b][be].second;
                        for (auto& kv : Jp2[i][k]) {
                            int pos = 2 * e - 2 * f + kv.first - LO;
                            cm::check(pos >= 0 && pos < NBp, "position out of range");
                            P[a][b][al][be][pos] = (P[a][b][al][be][pos] + kv.second) % p;
                        }
                    }
            }
        auto Jvec = [&](int i, int j) {
            std::vector<int> v(NBp, 0);
            for (auto& kv : Jp1[i][j]) v[kv.first - LO] = kv.second % p;
            return v;
        };
        std::vector<std::vector<int>> cols;
        std::vector<PMat> sols;
        std::function<void()> rec = [&]() {
            if (first && !sols.empty()) return;
            int k = cols.size();
            if (k == m) {
                PMat U(m, std::vector<Poly>(m));
                for (int j = 0; j < m; j++)
                    for (size_t v = 0; v < vars[j].size(); v++) {
                        int c = cols[j][v];
                        if (c) {
                            int i = vars[j][v].first, e = vars[j][v].second;
                            U[i][j][-2 * e] = c;
                        }
                    }
                Poly d = minorP(U, all, all);
                if (d.size() != 1 || d.begin()->first != 0) return;
                sols.push_back(U);
                return;
            }
            int N = vars[k].size();
            std::vector<std::vector<int>> eqs;
            std::vector<int> rhs;
            for (int i = 0; i < k; i++) {
                const std::vector<int>& ci = cols[i];
                int ni = vars[i].size();
                std::vector<int> Jik = Jvec(i, k), Jki = Jvec(k, i);
                for (int pos = 0; pos < NBp; pos++) {
                    std::vector<int> row(N, 0), row2(N, 0);
                    bool nz = false, nz2 = false;
                    for (int al = 0; al < ni; al++) {
                        if (!ci[al]) continue;
                        for (int be = 0; be < N; be++) {
                            int v = P[i][k][al][be][pos];
                            if (v) {
                                row[be] = (row[be] + ci[al] * v) % p;
                                nz = true;
                            }
                        }
                    }
                    for (int be = 0; be < ni; be++) {
                        if (!ci[be]) continue;
                        for (int al = 0; al < N; al++) {
                            int v = P[k][i][al][be][pos];
                            if (v) {
                                row2[al] = (row2[al] + ci[be] * v) % p;
                                nz2 = true;
                            }
                        }
                    }
                    if (nz || Jik[pos]) {
                        eqs.push_back(row);
                        rhs.push_back(Jik[pos]);
                    }
                    if (nz2 || Jki[pos]) {
                        eqs.push_back(row2);
                        rhs.push_back(Jki[pos]);
                    }
                }
            }
            std::vector<int> part(N, 0);
            std::vector<std::vector<int>> ker;
            {
                int R = eqs.size();
                std::vector<std::vector<int>> A(R, std::vector<int>(N + 1));
                for (int r = 0; r < R; r++) {
                    for (int c = 0; c < N; c++) A[r][c] = eqs[r][c] % p;
                    A[r][N] = rhs[r] % p;
                }
                std::vector<int> piv;
                int r = 0;
                for (int c = 0; c < N && r < R; c++) {
                    int pr = -1;
                    for (int i = r; i < R; i++)
                        if (A[i][c]) {
                            pr = i;
                            break;
                        }
                    if (pr < 0) continue;
                    std::swap(A[r], A[pr]);
                    int inv = 1;
                    for (int x = 1; x < p; x++)
                        if ((A[r][c] * x) % p == 1) inv = x;
                    for (int c2 = 0; c2 <= N; c2++) A[r][c2] = (A[r][c2] * inv) % p;
                    for (int i = 0; i < R; i++)
                        if (i != r && A[i][c]) {
                            int f = A[i][c];
                            for (int c2 = 0; c2 <= N; c2++) A[i][c2] = ((A[i][c2] - f * A[r][c2]) % p + p) % p;
                        }
                    piv.push_back(c);
                    r++;
                }
                for (int i = r; i < R; i++)
                    if (A[i][N]) return;
                for (size_t i = 0; i < piv.size(); i++) part[piv[i]] = A[i][N];
                std::vector<char> isp(N, 0);
                for (int c : piv) isp[c] = 1;
                for (int fc = 0; fc < N; fc++)
                    if (!isp[fc]) {
                        std::vector<int> v(N, 0);
                        v[fc] = 1;
                        for (size_t i = 0; i < piv.size(); i++) v[piv[i]] = (p - A[i][fc]) % p;
                        ker.push_back(v);
                    }
            }
            std::vector<int> tgt = Jvec(k, k);
            int kd = ker.size();
            std::vector<int> coef(kd, 0), x(N);
            while (true) {
                for (int i = 0; i < N; i++) {
                    int s = part[i];
                    for (int q = 0; q < kd; q++) s += coef[q] * ker[q][i];
                    x[i] = s % p;
                }
                bool ok = true;
                {
                    std::vector<int> v(NBp, 0);
                    for (int al = 0; al < N && ok; al++) {
                        if (!x[al]) continue;
                        for (int be = 0; be < N; be++) {
                            if (!x[be]) continue;
                            int c = (x[al] * x[be]) % p;
                            const std::vector<int>& row = P[k][k][al][be];
                            for (int pos = 0; pos < NBp; pos++)
                                if (row[pos]) v[pos] = (v[pos] + c * row[pos]) % p;
                        }
                    }
                    for (int pos = 0; pos < NBp; pos++)
                        if (v[pos] != tgt[pos]) {
                            ok = false;
                            break;
                        }
                }
                if (ok) {
                    cols.push_back(x);
                    rec();
                    cols.pop_back();
                    if (first && !sols.empty()) return;
                }
                int q = 0;
                while (q < kd) {
                    coef[q]++;
                    if (coef[q] < p) break;
                    coef[q] = 0;
                    q++;
                }
                if (q == kd) break;
            }
        };
        rec();
        return sols;
    }
};

// ---------------------------------------------------------------------------------------- the case p = 2, in t
// conversion between Laurent matrices over F_2 in t and the s-exponent format of the enumeration
inline PMat to_s(const f2::LMat& A) {
    PMat P(A.r, std::vector<Poly>(A.c));
    for (int i = 0; i < A.r; i++)
        for (int j = 0; j < A.c; j++)
            for (int e : A(i, j).exps()) P[i][j][2 * e] = 1;
    return P;
}
inline f2::LMat from_s(const PMat& P) {
    int m = P.size();
    f2::LMat A(m, m);
    for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++)
            for (auto& kv : P[i][j]) {
                cm::check(kv.first % 2 == 0, "odd s-exponent");
                A(i, j) += f2::L2::mono(kv.first / 2);
            }
    return A;
}
// all h in H_n(2) with h[Lam1] = [Lam2], modulo homotheties, normalized (Lemma 10.7; transporters, stabilizer if Lam1 = Lam2)
inline std::vector<f2::LMat> transporters(const f2::LMat& Lam1, const f2::LMat& Lam2, bool first = false) {
    int m = Lam1.r;
    Enum E{2, m};
    auto sols = E.run(to_s(Lam1), to_s(Lam2), first);
    f2::LMat L1i = f2::inverse(Lam1);
    lat::Key k2 = lat::key(Lam2);
    f2::MatSet seen;
    std::vector<f2::LMat> out;
    for (auto& U : sols) {
        f2::LMat h = f2::norm(Lam2 * from_s(U) * L1i);
        cm::check(lat::key(h * Lam1) == k2, "transporter does not map the lattice class");
        if (seen.insert(h).second) out.push_back(h);
    }
    return out;
}
inline std::vector<f2::LMat> stab(const f2::LMat& Lam) { return transporters(Lam, Lam); }
}  // namespace se
