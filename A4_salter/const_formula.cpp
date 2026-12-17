// (C13) Constant isometries (Proposition 12.4). Appendix A of the dissertation; see README.md.
// const_formula: the order |A_n^1| of the group of norm-one units of F_p[x]/([n]_x), [n]_x = (x^n-1)/(x-1), under x ->
// x^-1, for p not dividing n, by the formula of Lemma 10.9 (from the orders o_d of p modulo the divisors d > 1 of n,
// which give the degrees of the irreducible factors of Phi_d over F_p and whether they are self-reciprocal), compared
// with 2n. Products are computed with saturation at 2^62; only values below the saturation bound are printed.
#include "../lib/common.hpp"
using namespace std;
typedef unsigned long long u64;
const u64 CAP = 1ULL << 62;
static u64 smul(u64 a, u64 b) {
    u64 r;
    if (__builtin_mul_overflow(a, b, &r) || r > CAP) return CAP;
    return r;
}
static u64 spow(u64 a, u64 e) {
    u64 r = 1;
    while (e--) r = smul(r, a);
    return r;
}
static int ordmod(int p, int d) {
    int k = 1;
    long long x = p % d;
    while (x != 1) {
        x = x * p % d;
        k++;
    }
    return k;
}
static int totient(int d) {
    int r = 0;
    for (int k = 1; k <= d; k++)
        if (gcd(k, d) == 1) r++;
    return r;
}
static u64 count(int n, int p) {
    cm::check(n % p != 0, "p divides n");
    u64 tot = 1;
    for (int d = 2; d <= n; d++) {
        if (n % d) continue;
        if (d == 2) {
            tot = smul(tot, 2);
            continue;
        }
        int e = ordmod(p, d), k = totient(d) / e;
        bool selfrec = false;
        long long x = p % d;
        for (int i = 0; i < e; i++) {
            if (x == d - 1) {
                selfrec = true;
                break;
            }
            x = x * p % d;
        }
        tot = selfrec ? smul(tot, spow(spow(p, e / 2) + 1, k)) : smul(tot, spow(spow(p, e) - 1, k / 2));
    }
    return tot;
}
int main(int, char** argv) {
    cm::chdir_data(argv[0]);
    vector<int> primes;
    for (int q = 3; q < 200; q++) {
        bool pr = true;
        for (int d = 2; d * d <= q; d++)
            if (q % d == 0) pr = false;
        if (pr) primes.push_back(q);
    }
    string bad;
    int nb = 0;
    for (int n = 4; n <= 40; n++)
        for (int p : primes) {
            if (n % p == 0) continue;
            u64 c = count(n, p);
            if (c <= (u64)2 * n) bad += cm::fmt("%s(%d, %d, %llu, %d)", nb++ ? ", " : "", n, p, c, 2 * n);
        }
    printf("(n,p) with |N| <= 2n, p odd, p not | n, 4<=n<=40, p<200: [%s]\n", bad.c_str());
    vector<pair<int, int>> ch{{4, 7}, {5, 3}, {6, 5}, {6, 7}, {7, 3}, {8, 3}};
    string s;
    for (auto [n, p] : ch) {
        u64 c = count(n, p);
        cm::check(c < CAP, "saturated");
        s += cm::fmt("%s(%d,%d)=%llu", s.empty() ? "" : " ", n, p, c);
    }
    printf("checks: %s\n", s.c_str());
}
