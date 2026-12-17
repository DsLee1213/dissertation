// (C16) The index table (Section 12.6). Appendix A of the dissertation; see README.md.
// index2_dets: the extension defect of Salter's target for p=2: for each n, the Gram matrix of the unreduced Squier form
// (1 on the diagonal, t^{-1} above, t below, times t) in the basis f_k=e_k-e_{k+1}, e_n; det J_L and its irreducible
// factors over F_2; for each factor P (other than t, 1+t), whether the class of w=J_L^{-1}q is nonzero at P
// (q mod P not in the image of J_L mod P), the order d of t mod P, whether P is self-reciprocal (inert in K/K^+);
// and, for odd n with squarefree P-parts, f_n = prod |U_P| / lcm(d) over the places where w is nonzero (Theorem 12.11), where
// U_P is the norm-one group (order 2^{deg/2}+1) for inert P and F_{2^deg}^x (order 2^deg-1) for a split pair.
//   usage: index2_dets N0 N1   for N0 <= n <= N1; Table 12.3 uses 3 <= n <= 14.
#include <bits/stdc++.h>
using namespace std;
typedef unsigned long long u64;
typedef __uint128_t u128;
int deg(u64 a) { return a ? 63 - __builtin_clzll(a) : -1; }
u64 pmulraw(u64 a, u64 b, int& ov) {
    u128 r = 0;
    for (int i = 0; i < 64; i++)
        if (b >> i & 1) r ^= ((u128)a) << i;
    ov = (r >> 64) != 0;
    return (u64)r;
}
u64 pmul(u64 a, u64 b) {
    int ov;
    u64 r = pmulraw(a, b, ov);
    if (ov) {
        fprintf(stderr, "overflow\n");
        exit(1);
    }
    return r;
}
u64 pmod(u64 a, u64 m) {
    int dm = deg(m);
    while (deg(a) >= dm) a ^= m << (deg(a) - dm);
    return a;
}
u64 pdiv(u64 a, u64 m, u64& r) {
    int dm = deg(m);
    u64 q = 0;
    while (deg(a) >= dm) {
        int s = deg(a) - dm;
        q |= 1ULL << s;
        a ^= m << s;
    }
    r = a;
    return q;
}
u64 mulmod(u64 a, u64 b, u64 m) {
    u64 r = 0;
    a = pmod(a, m);
    while (b) {
        if (b & 1) r ^= a;
        b >>= 1;
        a <<= 1;
        if (deg(a) >= deg(m)) a ^= m;
    }
    return r;
}
u64 powmod(u64 a, u64 e, u64 m) {
    u64 r = 1;
    a = pmod(a, m);
    while (e) {
        if (e & 1) r = mulmod(r, a, m);
        a = mulmod(a, a, m);
        e >>= 1;
    }
    return r;
}
u64 inv(u64 a, u64 m) {
    int d = deg(m);
    return powmod(a, (1ULL << d) - 2, m);
}
int main(int argc, char** argv) {
    if (argc != 3) {
        fprintf(stderr, "usage: index2_dets N0 N1\n");
        return 1;
    }
    int n0 = atoi(argv[1]), n1 = atoi(argv[2]);
    // irreducibles up to degree 20
    vector<u64> irr;
    for (u64 f = 2; f < (1ULL << 21); f++) {
        if (!(f & 1) && f != 2) continue;
        bool ok = true;
        for (u64 g : irr) {
            if (deg(g) * 2 > deg(f)) break;
            u64 r;
            pdiv(f, g, r);
            if (!r) {
                ok = false;
                break;
            }
        }
        if (ok) irr.push_back(f);
    }
    for (int n = n0; n <= n1; n++) {
        int m = n - 1;
        // J' = t*J: diag t, above 1, below t^2 ; P rows f_k=e_k-e_{k+1} (k<m), e_n
        vector<vector<u64>> J(n, vector<u64>(n));
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) J[i][j] = (i == j) ? 2 : (i < j ? 1 : 4);
        vector<vector<int>> P(n, vector<int>(n, 0));
        for (int k = 0; k < m; k++) {
            P[k][k] = 1;
            P[k][k + 1] = 1;
        }
        P[m][m] = 1;
        vector<vector<u64>> Jp(n, vector<u64>(n, 0));
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) {
                u64 s = 0;
                for (int a = 0; a < n; a++)
                    if (P[i][a])
                        for (int b = 0; b < n; b++)
                            if (P[j][b]) s ^= J[a][b];
                Jp[i][j] = s;
            }
        // det of J_L by Bareiss over F_2[t]
        vector<vector<u64>> A(m, vector<u64>(m));
        for (int i = 0; i < m; i++)
            for (int j = 0; j < m; j++) A[i][j] = Jp[i][j];
        u64 prev = 1;
        u64 det = 0;
        bool sing = false;
        for (int k = 0; k < m; k++) {
            int piv = -1;
            for (int r = k; r < m; r++)
                if (A[r][k]) {
                    piv = r;
                    break;
                }
            if (piv < 0) {
                sing = true;
                break;
            }
            swap(A[k], A[piv]);
            for (int i = k + 1; i < m; i++) {
                for (int j = k + 1; j < m; j++) {
                    u64 v = pmul(A[k][k], A[i][j]) ^ pmul(A[i][k], A[k][j]);
                    u64 r;
                    u64 q = pdiv(v, prev, r);
                    if (r) {
                        fprintf(stderr, "bareiss\n");
                        return 1;
                    }
                    A[i][j] = q;
                }
                A[i][k] = 0;
            }
            prev = A[k][k];
        }
        det = sing ? 0 : A[m - 1][m - 1];
        auto bareiss = [&](vector<vector<u64>> B) -> u64 {
            int k = B.size();
            u64 pv = 1;
            for (int c = 0; c < k; c++) {
                int piv = -1;
                for (int r = c; r < k; r++)
                    if (B[r][c]) {
                        piv = r;
                        break;
                    }
                if (piv < 0) return 0;
                swap(B[c], B[piv]);
                for (int i = c + 1; i < k; i++) {
                    for (int j = c + 1; j < k; j++) {
                        u64 v = pmul(B[c][c], B[i][j]) ^ pmul(B[i][c], B[c][j]);
                        u64 r;
                        u64 q = pdiv(v, pv, r);
                        if (r) {
                            fprintf(stderr, "bareiss2\n");
                            exit(1);
                        }
                        B[i][j] = q;
                    }
                    B[i][c] = 0;
                }
                pv = B[c][c];
            }
            return B[k - 1][k - 1];
        };
        u64 detU = bareiss(Jp);
        vector<u64> num(m);
        for (int c = 0; c < m; c++) {
            vector<vector<u64>> B(m, vector<u64>(m));
            for (int i = 0; i < m; i++)
                for (int j = 0; j < m; j++) B[i][j] = (j == c) ? Jp[i][m] : Jp[i][j];
            num[c] = bareiss(B);
        }
        printf("n=%d: deg det(tJ_L)=%d, det(t J^u) = t^a(1+t)^b? deg %d ; factors of det(tJ_L):", n, deg(det),
               deg(detU));
        // factor
        u64 rem = det;
        vector<pair<u64, int>> fac;
        for (u64 g : irr) {
            if (deg(g) > deg(rem)) break;
            int e = 0;
            while (true) {
                u64 r;
                u64 q = pdiv(rem, g, r);
                if (r) break;
                rem = q;
                e++;
            }
            if (e) fac.push_back({g, e});
            if (rem == 1) break;
        }
        for (auto& [g, e] : fac) { printf(" [deg %d]^%d", deg(g), e); }
        printf("\n");
        {
            u64 rm = detU;
            printf("   factors of det(tJ^u):");
            for (u64 g : irr) {
                if (deg(g) > deg(rm)) break;
                int e = 0;
                while (true) {
                    u64 r;
                    u64 q = pdiv(rm, g, r);
                    if (r) break;
                    rm = q;
                    e++;
                }
                if (e) printf(" [%llx]^%d", g, e);
                if (rm == 1) break;
            }
            printf("\n");
        }
        {
            u64 g = 3;
            int e = 0;
            for (auto& [gg, ee] : fac)
                if (gg == 3) e = ee;
            int vmin = 99;
            for (int c = 0; c < m; c++) {
                if (!num[c]) continue;
                int v = 0;
                u64 x2 = num[c];
                while (true) {
                    u64 r;
                    u64 q = pdiv(x2, g, r);
                    if (r) break;
                    x2 = q;
                    v++;
                }
                vmin = min(vmin, v);
            }
            printf(
                "   (1+t): exponent in det J_L = %d, min valuation of Cramer numerators = %d, denominator exponent of w = %d\n",
                e, vmin, max(0, e - vmin));
        }
        long double prodU = 1;
        long long L = 1;
        bool squarefree = true;
        set<u64> seen;
        for (auto& ge : fac) {
            const u64 g = ge.first;
            const int e = ge.second;
            if (g == 2 || g == 3) continue;
            int d = deg(g);
            // reciprocal
            u64 rec = 0;
            for (int i = 0; i <= d; i++)
                if (g >> i & 1) rec |= 1ULL << (d - i);
            bool selfrec = (rec == g);
            // order of t mod g
            long long ord = 1;
            u64 x = 2 % g;
            x = pmod(2, g);
            u64 y = x;
            while (y != 1) {
                y = mulmod(y, x, g);
                ord++;
            }
            // rank of J_L mod g and of [J_L|q] mod g
            auto rankmod = [&](bool aug) {
                int cols = m + (aug ? 1 : 0);
                vector<vector<u64>> B(m, vector<u64>(cols));
                for (int i = 0; i < m; i++) {
                    for (int j = 0; j < m; j++) B[i][j] = pmod(Jp[i][j], g);
                    if (aug) B[i][m] = pmod(Jp[i][m], g);
                }
                int r = 0;
                for (int c = 0; c < cols && r < m; c++) {
                    int piv = -1;
                    for (int i = r; i < m; i++)
                        if (B[i][c]) {
                            piv = i;
                            break;
                        }
                    if (piv < 0) continue;
                    swap(B[r], B[piv]);
                    u64 iv = inv(B[r][c], g);
                    for (int j = 0; j < cols; j++) B[r][j] = mulmod(B[r][j], iv, g);
                    for (int i = 0; i < m; i++)
                        if (i != r && B[i][c]) {
                            u64 f = B[i][c];
                            for (int j = 0; j < cols; j++) B[i][j] ^= mulmod(f, B[r][j], g);
                        }
                    r++;
                }
                return r;
            };
            int r0 = rankmod(false), r1 = rankmod(true);
            bool wnz = (r1 > r0);
            int vmin = 99;
            for (int c = 0; c < m; c++) {
                if (!num[c]) continue;
                int v = 0;
                u64 x2 = num[c];
                while (true) {
                    u64 r;
                    u64 q = pdiv(x2, g, r);
                    if (r) break;
                    x2 = q;
                    v++;
                }
                vmin = min(vmin, v);
            }
            int fexp = max(0, e - vmin);
            // order of t mod g^fexp
            long long ordf = 0;
            if (fexp > 0) {
                u64 G = 1;
                for (int i = 0; i < fexp; i++) G = pmul(G, g);
                u64 y2 = pmod(2, G);
                ordf = 1;
                while (y2 != 1) {
                    y2 = mulmod(y2, 2, G);
                    ordf++;
                    if (ordf > 10000000) break;
                }
            }
            printf(
                "   factor deg %d mult %d %s ord(t)=%lld rank J mod P=%d, w-bar %s, denominator exponent %d, ord(t mod P^f)=%lld\n",
                d, e, selfrec ? "self-reciprocal(inert)" : "split", ord, r0, wnz ? "NONZERO" : "zero", fexp, ordf);
            if (e > 1) squarefree = false;
            if (fexp > 0) {
                if (selfrec) {
                    prodU *= (long double)((1ULL << (d / 2)) + 1) * powl(2.0L, (long double)(d / 2) * (fexp - 1));
                    L = std::lcm(L, ordf);
                } else if (!seen.count(rec)) {
                    prodU *= (long double)((1ULL << d) - 1) * powl(2.0L, (long double)d * (fexp - 1));
                    L = std::lcm(L, ordf);
                    seen.insert(g);
                }
            }
        }
        printf(
            "   defect at the places dividing (t^n-1)/(t-1) other than 1+t: prod|U(O/P^f)| / lcm ord = %.0Lf / %lld = %.4Lf %s\n",
            prodU, L, prodU / L, squarefree ? "" : "(P-parts not squarefree)");
    }
    return 0;
}
