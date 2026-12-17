// (C13) Constant isometries (Proposition 12.4). Appendix A of the dissertation; see README.md.
// const_enum: the constant isometries of the reduced Squier form modulo an odd prime p (the elements of stab_H([I]),
// Lemma 10.8) by direct enumeration, and how many of them lie in F_p^x . S_n.  To avoid sign conventions the invariant
// form is computed from the representation: the space of sesquilinear forms N over F_p[t,t^-1] with exponents in [-1,1]
// and sigma_i^* N sigma_i = N for all i; a constant X is an isometry iff X^T N_k X = N_k for every coefficient matrix
// N_k. The candidates are the elements of the centralizer of N_1^-1 N_1^T.   usage: const_enum n p  (Proposition 12.4:
// (6,3) gives 36)
#include "../lib/fp.hpp"
using namespace std;
typedef vector<vector<int>> IM;
int p;
static int md(long long x) {
    x %= p;
    return (int)(x < 0 ? x + p : x);
}
static int inv(int a) {
    for (int x = 1; x < p; x++)
        if (md((long long)a * x) == 1) return x;
    return 0;
}
static vector<vector<int>> nullspace(vector<vector<int>> Mx, int nv) {
    vector<int> piv;
    int r = 0;
    for (int c = 0; c < nv; c++) {
        int pr = -1;
        for (int i = r; i < (int)Mx.size(); i++)
            if (md(Mx[i][c])) {
                pr = i;
                break;
            }
        if (pr < 0) continue;
        swap(Mx[r], Mx[pr]);
        int iv = inv(Mx[r][c]);
        for (auto& x : Mx[r]) x = md((long long)x * iv);
        for (int i = 0; i < (int)Mx.size(); i++)
            if (i != r && md(Mx[i][c])) {
                int f = Mx[i][c];
                for (int j = 0; j < nv; j++) Mx[i][j] = md(Mx[i][j] - (long long)f * Mx[r][j]);
            }
        piv.push_back(c);
        r++;
    }
    vector<vector<int>> basis;
    vector<char> isp(nv, 0);
    for (int c : piv) isp[c] = 1;
    for (int fc = 0; fc < nv; fc++)
        if (!isp[fc]) {
            vector<int> v(nv, 0);
            v[fc] = 1;
            for (size_t i = 0; i < piv.size(); i++) v[piv[i]] = md(-Mx[i][fc]);
            basis.push_back(v);
        }
    return basis;
}
static IM mm(const IM& A, const IM& B) {
    int m = A.size();
    IM C(m, vector<int>(m, 0));
    for (int i = 0; i < m; i++)
        for (int k = 0; k < m; k++)
            if (A[i][k])
                for (int j = 0; j < m; j++) C[i][j] = md(C[i][j] + (long long)A[i][k] * B[k][j]);
    return C;
}
static bool invp(const IM& A, IM& R) {
    int m = A.size();
    IM Mx(m, vector<int>(2 * m, 0));
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < m; j++) Mx[i][j] = A[i][j];
        Mx[i][m + i] = 1;
    }
    for (int c = 0; c < m; c++) {
        int pr = -1;
        for (int r = c; r < m; r++)
            if (md(Mx[r][c])) {
                pr = r;
                break;
            }
        if (pr < 0) return false;
        swap(Mx[c], Mx[pr]);
        int iv = inv(Mx[c][c]);
        for (auto& x : Mx[c]) x = md((long long)x * iv);
        for (int r = 0; r < m; r++)
            if (r != c && md(Mx[r][c])) {
                int f = Mx[r][c];
                for (int j = 0; j < 2 * m; j++) Mx[r][j] = md(Mx[r][j] - (long long)f * Mx[c][j]);
            }
    }
    R.assign(m, vector<int>(m));
    for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++) R[i][j] = Mx[i][m + j];
    return true;
}
int main(int argc, char** argv) {
    cm::check(argc == 3, "usage: const_enum n p");
    cm::chdir_data(argv[0]);
    int n = atoi(argv[1]);
    p = atoi(argv[2]);
    fp::p = p;
    int m = n - 1;
    // reduced Burau over F_p in t (row i: t, -t, 1)
    auto burau = [&](int i) {
        fp::M A = fp::eye(m);
        int r = i - 1;
        A[r][r] = fp::mono(1, -1);
        if (i > 1) A[r][r - 1] = fp::mono(1);
        if (i < m) A[r][r + 1] = fp::one();
        return A;
    };
    vector<fp::M> gens;
    for (int i = 1; i < n; i++) gens.push_back(burau(i));
    int E[3] = {-1, 0, 1};
    auto idx = [&](int i, int j, int e) { return (i * m + j) * 3 + (e + 1); };
    int nv = 3 * m * m;
    vector<vector<int>> rows;
    for (auto& g : gens)
        for (int a = 0; a < m; a++)
            for (int b = 0; b < m; b++) {
                map<int, vector<int>> forms;
                for (int i = 0; i < m; i++)
                    for (int j = 0; j < m; j++) {
                        fp::P pre = fp::mul(fp::conj(g[i][a]), g[j][b]);
                        for (int e : E)
                            for (auto& [f0, c0] : pre) {
                                int f = f0 + e;
                                auto& v = forms[f];
                                if (v.empty()) v.assign(nv, 0);
                                v[idx(i, j, e)] = md(v[idx(i, j, e)] + c0);
                            }
                    }
                for (int e : E) {
                    auto& v = forms[e];
                    if (v.empty()) v.assign(nv, 0);
                    v[idx(a, b, e)] = md(v[idx(a, b, e)] - 1);
                }
                for (auto& [f, v] : forms) {
                    bool nz = false;
                    for (int x : v)
                        if (x) nz = true;
                    if (nz) rows.push_back(v);
                }
            }
    auto NS = nullspace(rows, nv);
    printf("n=%d p=%d: space of invariant sesquilinear forms with exponents in [-1,1]: dim %zu\n", n, p, NS.size());
    auto& v = NS[0];
    map<int, IM> Nk;
    for (int e : E) {
        IM A(m, vector<int>(m));
        for (int i = 0; i < m; i++)
            for (int j = 0; j < m; j++) A[i][j] = v[idx(i, j, e)];
        Nk[e] = A;
    }
    auto tr = [&](const IM& A) {
        IM B(m, vector<int>(m));
        for (int i = 0; i < m; i++)
            for (int j = 0; j < m; j++) B[i][j] = A[j][i];
        return B;
    };
    IM N1 = Nk[1], N1i;
    if (!invp(N1, N1i)) {
        N1 = Nk[-1];
        cm::check(invp(N1, N1i), "N_1 and N_-1 singular");
    }
    IM Mas = mm(N1i, tr(N1));
    vector<vector<int>> crow;
    for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++) {
            vector<int> vv(m * m, 0);
            for (int k = 0; k < m; k++) {
                vv[i * m + k] = md(vv[i * m + k] + Mas[k][j]);
                vv[k * m + j] = md(vv[k * m + j] - Mas[i][k]);
            }
            bool nz = false;
            for (int x : vv)
                if (x) nz = true;
            if (nz) crow.push_back(vv);
        }
    auto CB = nullspace(crow, m * m);
    long long ncand = 1;
    for (size_t i = 0; i < CB.size(); i++) ncand *= p;
    printf("   centralizer of the asymmetry: dim %zu -> %lld candidates\n", CB.size(), ncand);
    vector<IM> iso;
    vector<int> coef(CB.size(), 0);
    for (long long it = 0; it < ncand; it++) {
        {
            long long x = it;
            for (size_t q = 0; q < CB.size(); q++) {
                coef[q] = x % p;
                x /= p;
            }
        }
        IM X(m, vector<int>(m, 0));
        for (int i = 0; i < m; i++)
            for (int j = 0; j < m; j++) {
                long long s = 0;
                for (size_t q = 0; q < CB.size(); q++) s += (long long)coef[q] * CB[q][i * m + j];
                X[i][j] = md(s);
            }
        bool ok = true;
        for (int e : E)
            if (mm(mm(tr(X), Nk[e]), X) != Nk[e]) {
                ok = false;
                break;
            }
        IM R;
        if (ok && invp(X, R)) iso.push_back(X);
    }
    // F_p^x . S_n at t = 1
    auto S = fp::sn_image(n);  // generated by the Burau matrices in s at s = 1, the same as in t at t = 1
    set<IM> scal;
    for (int lam = 1; lam < p; lam++)
        for (auto& s : S) {
            IM B = s;
            for (auto& r : B)
                for (auto& x : r) x = md((long long)lam * x);
            scal.insert(B);
        }
    int inside = 0;
    for (auto& X : iso)
        if (scal.count(X)) inside++;
    printf("   constant isometries: %zu ; in F_p^x.S_n: %d ; outside: %zu  => %s\n", iso.size(), inside,
           iso.size() - inside, (int)iso.size() > inside ? "NOT FULL" : "no obstruction from constants");
}
