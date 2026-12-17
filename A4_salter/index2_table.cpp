// (C16) The index table (Section 12.6). Appendix A of the dissertation; see README.md.
// index2_table: Table 12.3, the index of Salter's target in H_n(2) up to homotheties for 3 <= n <= 14, from Theorems
// 12.11 and 12.14.  f_n from the formula of Theorem 12.11(iii) for odd n, and for even n the values computed by
// index2_dets.cpp; |O(Q_n)| is |O^eps_(n-1)(2)| for odd n (eps = + iff n = +-1 mod 8), |Sp_(n-2)(2)| for n = 2 mod 4, and
// 2^(n-2) |O^eps_(n-2)(2)| for n = 0 mod 4, where the type eps of the form induced on V/<1> is found by counting singular
// vectors.  The index is f_n [O(Q_n):S_n] for odd n, 2 f_n [O(Q_n):S_n] for n = 2 mod 4, and for n = k n' with k >= 4 a
// power of 2 and n' odd it is 2^(k/2) f_n [O(Q_n):S_n] if n' > 1 and 2^(k/2)/k [O(Q_n):S_n] if n' = 1 (Theorem 12.14).
// Exact 128-bit arithmetic with overflow checks.
#include "../lib/common.hpp"
using namespace std;
typedef unsigned __int128 U;
static U mulc(U a, U b) {
    U r;
    cm::check(!__builtin_mul_overflow(a, b, &r), "128-bit overflow");
    return r;
}
static U pw(U a, int e) {
    U r = 1;
    while (e-- > 0) r = mulc(r, a);
    return r;
}
static string str(U x) {
    if (!x) return "0";
    string s;
    while (x) {
        s += char('0' + (int)(x % 10));
        x /= 10;
    }
    reverse(s.begin(), s.end());
    return s;
}
static int phi(int d) {
    int r = 0;
    for (int k = 1; k <= d; k++)
        if (gcd(k, d) == 1) r++;
    return r;
}
static int order(int p, int d) {
    int k = 1, x = p % d;
    while (x != 1) {
        x = x * p % d;
        k++;
    }
    return k;
}
static U f_odd(int n) {
    U prod = 1;
    for (int d = 2; d <= n; d++) {
        if (n % d) continue;
        int o = order(2, d);
        bool self = false;
        for (int j = 1, x = 2 % d; j <= o; j++, x = x * 2 % d)
            if (x == d - 1) self = true;
        prod = mulc(prod, self ? pw(pw(2, o / 2) + 1, phi(d) / o) : pw(pw(2, o) - 1, phi(d) / (2 * o)));
    }
    cm::check(prod % n == 0, "f_n not integral");
    return prod / n;
}
static U Oeps(int k, int eps) {
    U r = mulc(2, pw(2, k * (k - 1)));
    r = mulc(r, eps > 0 ? pw(2, k) - 1 : pw(2, k) + 1);
    for (int i = 1; i < k; i++) r = mulc(r, pw(2, 2 * i) - 1);
    return r;
}
static U Sp(int k) {
    U r = pw(2, k * k);
    for (int i = 1; i <= k; i++) r = mulc(r, pw(2, 2 * i) - 1);
    return r;
}
static int quot_type(int n) {  // n = 0 mod 4: type of the nondegenerate form induced on V/<1>
    long long sing = 0;
    for (long long v = 0; v < (1LL << n); v++) {
        int w = __builtin_popcountll(v);
        if (w % 2 == 0 && (w / 2) % 2 == 0) sing++;
    }
    int k = (n - 2) / 2;
    long long nz = (sing - 2) / 2;
    for (int e : {1, -1})
        if (nz == ((1LL << k) - e) * ((1LL << (k - 1)) + e)) return e;
    cm::fail("type not determined");
}
int main(int, char** argv) {
    cm::chdir_data(argv[0]);
    map<int, int> F_EVEN{{4, 1},  {6, 1},  {8, 1},
                         {10, 2}, {12, 2}, {14, 4}};  // f_n for even n, computed by index2_dets.cpp
    for (int n = 3; n <= 14; n++) {
        U Oord, f, idx;
        string grp;
        U fact = 1;
        for (int i = 2; i <= n; i++) fact = mulc(fact, i);
        if (n % 2) {
            int k = (n - 1) / 2, e = (n % 8 == 1 || n % 8 == 7) ? 1 : -1;
            grp = cm::fmt("O^%s_{%d}(2)", e > 0 ? "+" : "-", 2 * k);
            Oord = Oeps(k, e);
            f = f_odd(n);
            cm::check(Oord % fact == 0, "index");
            idx = mulc(f, Oord / fact);
        } else if (n % 4 == 2) {
            int k = (n - 2) / 2;
            grp = cm::fmt("Sp_{%d}(2)", 2 * k);
            Oord = Sp(k);
            f = F_EVEN[n];
            cm::check(Oord % fact == 0, "index");
            idx = mulc(mulc(2, f), Oord / fact);
        } else {
            int k = (n - 2) / 2, e = quot_type(n);
            grp = cm::fmt("2^{%d}.O^%s_{%d}(2)", n - 2, e > 0 ? "+" : "-", 2 * k);
            Oord = mulc(pw(2, n - 2), Oeps(k, e));
            f = F_EVEN[n];
            int a = __builtin_ctz(n), mo = n >> a;
            int ex = mo == 1 ? (1 << (a - 1)) - a : 1 << (a - 1);
            cm::check(Oord % fact == 0, "index");
            idx = mulc(mulc(pw(2, ex), f), Oord / fact);
        }
        printf("n = %2d  O(Q_n) = %-18s [O(Q_n):S_n] = %-22s f_n = %-3s index %s\n", n, grp.c_str(),
               str(Oord / fact).c_str(), str(f).c_str(), str(idx).c_str());
    }
}
