// (C21) Direct computations (Appendix A.6, Explicit identities). Appendix A of the dissertation; see README.md.
// direct_checks: the explicit identities that the text states as direct computations, in exact arithmetic over F_p
// (p = 2, 3) with Laurent polynomials in t (and in t, q).  Identities between rational functions are checked after
// multiplying both sides by a common denominator.
//   Chapter 13  P^-1 x P = t U_x, P^-1 Y P = t^3 U_Y, t^-1 P^-1 a_{c-1} P = Omega(t^c) for c = 0..4, and
//               U_Y Omega(q) U_Y^-1 = Omega(tq) over F_2(t, q);
//   Chapter 14  tau b = t b, kappa b = b, and g_5, g_7, g_21 are isometries of Squier's form fixing b;
//   Chapter 17  R and R' have lengths 76 and 57 and evaluate to I and t^10 I for a = beta_5(s1 s2 s3 s4), b = beta_5(s1)^-1;
//   Chapter 12  h lies in U_5(3) with h(1) as displayed; h_0 lies in U_6(2), h_0^2 = t^2 I, h_0(1) as stated, and
//               lambda_{t^m h_0} as stated for m = 0..5;
//   Chapter 16  b = e_2 + e_4 is isotropic for n = 7, g_1 is unitary and fixes b, and Theta_{g_1} is as stated.
// Prints one OK line per chapter; a failed identity stops the program.
#include "../lib/fp.hpp"
using namespace std;
using fp::P;
using fp::M;
static P T(int e, int c = 1) { return fp::mono(e, c); }
static P pl(initializer_list<pair<int, int>> terms) {
    P r;
    for (auto [e, c] : terms) r = fp::add(r, fp::mono(e, c));
    return r;
}
static M mat(initializer_list<initializer_list<P>> rows) {
    M A;
    for (auto& r : rows) A.push_back(vector<P>(r));
    return A;
}
static M scal(const P& c, const M& A) {
    M B = A;
    for (auto& r : B)
        for (auto& x : r) x = fp::mul(c, x);
    return B;
}
static M addm(const M& A, const M& B) {
    M C = A;
    for (size_t i = 0; i < A.size(); i++)
        for (size_t j = 0; j < A[0].size(); j++) C[i][j] = fp::add(A[i][j], B[i][j]);
    return C;
}
static M subm(const M& A, const M& B) { return addm(A, scal(fp::mono(0, -1), B)); }
// reduced Burau matrix beta_n(s_i) = I + e_i r_i, r_i = t e_{i-1}^* - (1+t) e_i^* + e_{i+1}^*, and Squier's form
// N = -(1 + t^-1) J', J' tridiagonal with diagonal 1 + t, superdiagonal -1, subdiagonal -t
static M burau(int n, int i) {
    M B = fp::eye(n - 1);
    int r = i - 1;
    if (i >= 2) B[r][r - 1] = fp::add(B[r][r - 1], T(1));
    B[r][r] = fp::add(B[r][r], pl({{0, -1}, {1, -1}}));
    if (i <= n - 2) B[r][r + 1] = fp::add(B[r][r + 1], T(0));
    return B;
}
static M word(int n, vector<int> w) {
    M A = fp::eye(n - 1);
    for (int g : w) A = fp::mat_mul(A, g > 0 ? burau(n, g) : fp::inverse(burau(n, -g)));
    return A;
}
static M squier(int n) {
    int m = n - 1;
    M J = fp::zeros(m, m);
    for (int i = 0; i < m; i++) {
        J[i][i] = pl({{0, 1}, {1, 1}});
        if (i + 1 < m) {
            J[i][i + 1] = T(0, -1);
            J[i + 1][i] = T(1, -1);
        }
    }
    return scal(pl({{0, -1}, {-1, -1}}), J);
}
static bool unitary(const M& A, const M& N) { return fp::mat_mul(fp::mat_mul(fp::conjT(A), N), A) == N; }
static void ok(bool c, const string& what) { cm::check(c, what); }
static M colv(initializer_list<P> v) {
    M x;
    for (auto& e : v) x.push_back({e});
    return x;
}

// Laurent polynomials in t and q over F_2 (for one identity)
typedef set<pair<int, int>> P2;
static P2 a2(const P2& a, const P2& b) {
    P2 r = a;
    for (auto& x : b) {
        if (r.count(x))
            r.erase(x);
        else
            r.insert(x);
    }
    return r;
}
static P2 m2(const P2& a, const P2& b) {
    P2 r;
    for (auto& x : a)
        for (auto& y : b) r = a2(r, {{x.first + y.first, x.second + y.second}});
    return r;
}
typedef vector<vector<P2>> M2;
static M2 mm2(const M2& A, const M2& B) {
    M2 C(3, vector<P2>(3));
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
            for (int k = 0; k < 3; k++) C[i][j] = a2(C[i][j], m2(A[i][k], B[k][j]));
    return C;
}

int main(int, char** argv) {
    cm::chdir_data(argv[0]);
    // ------------------------------------------------------------ Chapter 13 (n = 4, p = 2)
    {
        fp::p = 2;
        int n = 4;
        M x = word(n, {1, 2, 3}), y = word(n, {1, 2, 3, 1}), Y = fp::mat_mul(fp::mat_mul(y, x), y);
        M Pm = mat({{T(0), T(0), {}}, {{}, T(0), {}}, {T(0), {}, T(0)}}),
          Pi = fp::inverse(Pm);  // columns b = e_1+e_3, b' = e_1+e_2, e_3
        M Ux = mat({{T(0), T(0), {}}, {{}, T(0), T(0)}, {{}, {}, T(0)}}),
          UY = mat({{T(1), pl({{0, 1}, {1, 1}}), T(1)}, {{}, T(0), T(1)}, {{}, {}, T(1)}});
        ok(fp::mat_mul(fp::mat_mul(Pi, x), Pm) == scal(T(1), Ux), "P^-1 x P = t U_x");
        ok(fp::mat_mul(fp::mat_mul(Pi, Y), Pm) == scal(T(3), UY), "P^-1 Y P = t^3 U_Y");
        P tp1 = pl({{0, 1}, {1, 1}});
        auto Om_scaled = [&](int c) {  // (t + 1) Omega(t^c)
            return mat({{tp1, fp::mul(tp1, T(c)), fp::add(fp::mul(tp1, T(-c)), pl({{c + 1, 1}, {0, 1}}))},
                        {{}, tp1, fp::mul(tp1, T(-c))},
                        {{}, {}, tp1}});
        };
        M Yi = fp::inverse(Y), Yc = fp::eye(3), Yci = fp::eye(3);
        for (int c = 0; c <= 4; c++) {
            M a = fp::mat_mul(fp::mat_mul(Yc, x), Yci);
            ok(scal(fp::mul(tp1, T(-1)), fp::mat_mul(fp::mat_mul(Pi, a), Pm)) == Om_scaled(c),
               cm::fmt("t^-1 P^-1 a_{c-1} P = Omega(t^c), c = %d", c));
            Yc = fp::mat_mul(Yc, Y);
            Yci = fp::mat_mul(Yi, Yci);
        }
        // U_Y Omega(q) = Omega(tq) U_Y, both sides multiplied by (t + 1) t q
        P2 one{{0, 0}}, t{{1, 0}}, q{{0, 1}}, tp{{0, 0}, {1, 0}};
        M2 U{{t, tp, t}, {{}, one, t}, {{}, {}, t}};
        auto tq = [&](const P2& s) { return m2(m2(tp, t), s); };  // (t+1) t q * s
        M2 Lq{{tq(one), m2(m2(tp, t), m2(q, q)), a2(m2(tp, t), m2(m2(t, q), a2(m2(t, q), one)))},
              {{}, tq(one), m2(tp, t)},
              {{}, {}, tq(one)}};
        M2 Ltq{{tq(one), m2(m2(tp, m2(t, t)), m2(q, q)), a2(tp, m2(m2(t, q), a2(m2(m2(t, t), q), one)))},
               {{}, tq(one), tp},
               {{}, {}, tq(one)}};
        ok(mm2(U, Lq) == mm2(Ltq, U), "U_Y Omega(q) U_Y^-1 = Omega(tq)");
        printf(
            "OK  Ch.13: P^-1 x P = t U_x, P^-1 Y P = t^3 U_Y, t^-1 P^-1 a_{c-1} P = Omega(t^c) (c<=4), U_Y Omega(q) U_Y^-1 = Omega(tq)\n");
    }
    // ------------------------------------------------------------ Chapter 14 (n = 5, p = 2)
    {
        fp::p = 2;
        int n = 5;
        M N = squier(n), b = colv({{}, T(0), {}, T(0)});
        ok(fp::mat_mul(word(n, {2, 4}), b) == scal(T(1), b), "tau b = t b");
        ok(fp::mat_mul(word(n, {2, 2, -3, 4, -2, -3}), b) == b, "kappa b = b");
        P tp1 = pl({{0, 1}, {1, 1}});
        M g5 = mat({{T(0), {}, {}, {}}, {{}, T(0), {}, {}}, {{}, T(1), {}, T(1)}, {{}, T(1), T(0), tp1}});
        M g7 = mat({{T(1), {}, {}, {}}, {T(1), T(0), T(0), {}}, {T(1), T(0), {}, T(0)}, {T(1), T(0), {}, {}}});
        M g21 = mat({{T(0), {}, tp1, {}}, {T(0), {}, tp1, T(0)}, {T(0), {}, T(0), {}}, {{}, T(0), T(0), {}}});
        for (auto* g : {&g5, &g7, &g21})
            ok(unitary(*g, N) && fp::mat_mul(*g, b) == b, "g_5, g_7, g_21 isometries fixing b");
        printf("OK  Ch.14: tau b = t b, kappa b = b, and g_5, g_7, g_21 are isometries fixing b\n");
    }
    // ------------------------------------------------------------ Chapter 17 (n = 5, p = 2)
    {
        fp::p = 2;
        int n = 5;
        const string R =
            "a^-7 b^-1 a b^-1 a^-1 b a^4 b^-1 a b a^-1 b a^-1 b^-1 a b^-1 a^-1 b a b^-1 a b a^-1 b a^-1 b^-1 a b^-1 a^-1 b a^-3 b^-1 a b a^-1 b a^6 b^-1 a b "
            "a^-1 b a b^-1 a b^-1 a^-1 b a^-1 b^-1 a b a^-1 b a b^-1 a b^-1 a^-1 b";
        const string Rp =
            "a b^-1 a b^-1 a^-1 b a^2 b a^-1 b^2 a^-1 b a b^-1 a b^-1 a^-1 b a^-1 b^-1 a^2 b^-1 a^3 b^-1 a b^-1 a^-1 b a b^-1 a "
            "b a^-1 b a^2 b^-1 a^2 b^-1 a b^-1 a^-1 b a^-1 b^-1 a^2 b^-1 a^-3";
        M a = word(n, {1, 2, 3, 4}), ai = fp::inverse(a), bb = fp::inverse(burau(n, 1)), bi = burau(n, 1);
        auto eval = [&](const string& w, string& letters) {
            M X = fp::eye(n - 1);
            stringstream ss(w);
            string tok;
            letters.clear();
            while (ss >> tok) {
                char c = tok[0];
                int e = 1;
                size_t k = tok.find('^');
                if (k != string::npos) e = stoi(tok.substr(k + 1));
                for (int i = 0; i < abs(e); i++) {
                    X = fp::mat_mul(X, c == 'a' ? (e > 0 ? a : ai) : (e > 0 ? bb : bi));
                    letters += e > 0 ? c : (char)toupper(c);
                }
            }
            return X;
        };
        string lr, lrp;
        M XR = eval(R, lr), XRp = eval(Rp, lrp);
        ok(lr.size() == 76 && XR == fp::eye(4), "R = I");
        ok(lrp.size() == 57 && XRp == scal(T(10), fp::eye(4)), "R' = t^10 I");
        vector<string> W;
        {
            ifstream in("relators_P0_R.txt");
            string w;
            while (in >> w) W.push_back(w);
        }
        ok(W.size() == 16 && W[14] == lr && W[15] == lrp, "R and R' agree with relators_P0_R.txt");
        printf(
            "OK  Ch.17: R (length 76) evaluates to I and R' (length 57) to t^10 I; both agree with relators_P0_R.txt\n");
    }
    // ------------------------------------------------------------ Chapter 12
    {
        fp::p = 3;
        M N = squier(5);
        M h = mat({{T(1), T(1), pl({{0, 2}, {1, 1}}), pl({{0, 2}, {1, 1}})},
                   {{}, T(1), {}, {}},
                   {pl({{1, 1}, {2, 1}}), {}, pl({{0, 2}, {1, 2}}), pl({{0, 2}, {1, 1}})},
                   {pl({{1, 2}, {2, 2}}), {}, pl({{0, 1}, {1, 2}}), T(0)}});
        ok(unitary(h, N), "h in U_5(3)");
        ok(fp::at1(h) == fp::CM{{1, 1, 0, 0}, {0, 1, 0, 0}, {2, 0, 1, 0}, {1, 0, 0, 1}}, "h(1)");
        printf("OK  Ch.12: h lies in U_5(3), and h(1) is as displayed\n");
        fp::p = 2;
        N = squier(6);
        P tp1 = pl({{0, 1}, {1, 1}});
        M h0 = mat({{{}, tp1, tp1, tp1, T(0)},
                    {{}, pl({{0, 1}, {2, 1}}), T(0), pl({{0, 1}, {1, 1}, {2, 1}}), pl({{0, 1}, {1, 1}, {2, 1}})},
                    {{}, {}, T(1), {}, {}},
                    {T(1), T(2), T(1), pl({{1, 1}, {2, 1}}), pl({{1, 1}, {2, 1}})},
                    {T(1), tp1, tp1, tp1, tp1}});
        ok(unitary(h0, N), "h_0 in U_6(2)");
        ok(fp::mat_mul(h0, h0) == scal(T(2), fp::eye(5)), "h_0^2 = t^2 I");
        auto h01 = fp::at1(h0);
        fp::CM want{{0, 0, 0, 1, 1}, {0, 0, 0, 1, 0}, {0, 1, 1, 1, 0}, {0, 1, 0, 0, 0}, {1, 1, 0, 0, 0}};
        for (int j = 0; j < 5; j++)
            for (int i = 0; i < 5; i++) ok(h01[i][j] == want[j][i], "h_0(1), column " + to_string(j));
        auto br = [&](int k) {
            P s;
            for (int i = 0; i < k; i++) s = fp::add(s, T(i));
            return s;
        };
        M e = colv({br(1), br(2), br(3), br(4), br(5)});
        for (int m = 0; m <= 5; m++) {
            M v = fp::mat_mul(subm(scal(T(m), h0), fp::eye(5)), e);  // [6]_t lambda
            if (m <= 4)
                ok(v[0][0] == pl({{m + 1, 1}, {0, 1}}), "first coordinate of lambda, m = " + to_string(m));
            else {
                vector<P> lam{tp1, pl({{0, 1}, {2, 1}, {6, 1}}), pl({{0, 1}, {3, 1}}), pl({{0, 1}, {4, 1}, {6, 1}}),
                              pl({{0, 1}, {5, 1}})};
                for (int i = 0; i < 5; i++) ok(v[i][0] == fp::mul(br(6), lam[i]), "lambda for t^5 h_0");
            }
        }
        printf("OK  Ch.12: h_0 lies in U_6(2), h_0^2 = t^2 I, h_0(1) as stated, lambda for t^m h_0 as stated\n");
    }
    // ------------------------------------------------------------ Chapter 16 (n = 7, p = 2)
    {
        fp::p = 2;
        int n = 7;
        M N = squier(n);
        auto hf = [&](const M& x, const M& y) { return fp::mat_mul(fp::mat_mul(fp::conjT(x), N), y)[0][0]; };
        M b = colv({{}, T(0), {}, T(0), {}, {}});
        ok(hf(b, b).empty(), "b isotropic");
        M g1 = word(n, {3, -5, 4, 6, -3, 5, 5, 6, -3, -4, -5, -6});
        ok(unitary(g1, N), "g_1 unitary");
        ok(fp::mat_mul(g1, b) == b, "g_1 b = b");
        P tp1 = pl({{0, 1}, {1, 1}});
        auto theta_scaled = [&](const P& x1,
                                const P& x3) {  // (1 + t) Theta_{g_1}(xi) for xi = (x1, xi_2, xi_3, 0, 0, 0) in b^perp
            M w = colv({fp::mul(tp1, x1), fp::add(x3, fp::mul(T(1), x1)), x3, {}, {}, {}});
            ok(hf(b, w).empty(), "xi in b^perp");
            M u = fp::mat_mul(g1, w);
            P c = u[3][0];
            u = subm(u, scal(c, b));
            ok(hf(b, u).empty(), "image in b^perp");
            return vector<P>{u[0][0], fp::mul(tp1, u[2][0]), u[4][0], u[5][0]};
        };
        for (auto [x1, x3] : vector<pair<P, P>>{{T(0), {}}, {{}, T(0)}, {T(1), tp1}}) {
            auto img = theta_scaled(x1, x3);
            vector<P> want{x1, fp::add(fp::mul(T(2), x1), fp::mul(pl({{1, 1}, {2, 1}}), x3)),
                           fp::add(fp::mul(T(1), x1), x3), fp::mul(T(2), x3)};
            for (int i = 0; i < 4; i++) ok(img[i] == fp::mul(tp1, want[i]), "Theta_{g_1}");
        }
        printf("OK  Ch.16: b = e_2+e_4 isotropic (n=7), g_1 unitary and fixes b, Theta_{g_1} as stated\n");
    }
}
