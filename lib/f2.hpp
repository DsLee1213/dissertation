// Shared header for the programs of Appendix A of the dissertation; see README.md.
// Laurent polynomials over F_2 in the variable t and matrices over F_2[t,t^-1] (Appendix A, (C2)).  A Laurent polynomial
// is t^lo times a 128-bit polynomial with nonzero constant term; any operation whose result does not fit into 128
// consecutive exponents stops the program (it never truncates).  Matrices modulo homotheties t^k are normalized so that
// the least exponent occurring is 0 (norm), which makes equality of normalized matrices equality in Hbar = H/<tI>.
#pragma once
#include "common.hpp"

namespace f2 {
typedef unsigned __int128 u128;
typedef uint64_t u64;

inline int ctz128(u128 x) {
    u64 lo = (u64)x;
    return lo ? __builtin_ctzll(lo) : 64 + __builtin_ctzll((u64)(x >> 64));
}
inline int hib128(u128 x) {
    u64 hi = (u64)(x >> 64);
    return hi ? 127 - __builtin_clzll(hi) : 63 - __builtin_clzll((u64)x);
}
inline int pop128(u128 x) { return __builtin_popcountll((u64)x) + __builtin_popcountll((u64)(x >> 64)); }

struct L2 {
    int lo = 0;
    u128 b = 0;  // b == 0: zero; otherwise bit 0 of b is set and the value is t^lo * b(t)
    L2() {}
    static L2 mono(int e) {
        L2 r;
        r.lo = e;
        r.b = 1;
        return r;
    }
    static L2 raw(int lo, u128 b) {
        L2 r;
        r.lo = lo;
        r.b = b;
        r.normalize();
        return r;
    }
    void normalize() {
        if (!b) {
            lo = 0;
            return;
        }
        int s = ctz128(b);
        b >>= s;
        lo += s;
    }
    bool zero() const { return b == 0; }
    bool operator==(const L2& o) const { return b == o.b && (b == 0 || lo == o.lo); }
    bool operator!=(const L2& o) const { return !(*this == o); }
    int deg() const { return lo + hib128(b); }  // largest exponent (only for nonzero)
    int ldeg() const { return lo; }             // least exponent
    int terms() const { return pop128(b); }
    bool coeff(int e) const {
        int k = e - lo;
        return b && k >= 0 && k < 128 && ((b >> k) & 1);
    }
    int at1() const { return terms() & 1; }  // value at t = 1
    std::vector<int> exps() const {
        std::vector<int> v;
        u128 x = b;
        while (x) {
            int k = ctz128(x);
            v.push_back(lo + k);
            x &= x - 1;
        }
        return v;
    }
    L2 shift(int k) const {
        L2 r = *this;
        if (b) r.lo += k;
        return r;
    }  // multiplication by t^k
    L2 conj() const {  // t -> t^-1
        if (!b) return *this;
        int h = hib128(b);
        u128 r = 0;
        u128 x = b;
        while (x) {
            int k = ctz128(x);
            r |= (u128)1 << (h - k);
            x &= x - 1;
        }
        return raw(-(lo + h), r);
    }
    size_t hash() const {
        u64 a = (u64)b, c = (u64)(b >> 64);
        size_t h = a * 0x9E3779B97F4A7C15ULL ^ (c + 0x632BE59BD9B4E019ULL + (a << 6));
        return h ^ ((size_t)(unsigned)lo * 0xC2B2AE3D27D4EB4FULL);
    }
};
inline L2 operator+(const L2& a, const L2& c) {
    if (!a.b) return c;
    if (!c.b) return a;
    if (a.lo <= c.lo) {
        int d = c.lo - a.lo;
        cm::check(d + hib128(c.b) < 128, "F_2 Laurent polynomial exceeds 128 exponents");
        return L2::raw(a.lo, a.b ^ (c.b << d));
    }
    return c + a;
}
inline L2& operator+=(L2& a, const L2& c) {
    a = a + c;
    return a;
}
inline L2 operator*(const L2& a, const L2& c) {
    if (!a.b || !c.b) return L2();
    cm::check(hib128(a.b) + hib128(c.b) < 128, "F_2 Laurent product exceeds 128 exponents");
    const L2 &x = a.terms() <= c.terms() ? a : c, &y = a.terms() <= c.terms() ? c : a;
    u128 r = 0, s = x.b;
    while (s) {
        int k = ctz128(s);
        r ^= y.b << k;
        s &= s - 1;
    }
    L2 out;
    out.lo = a.lo + c.lo;
    out.b = r;
    return out;  // bit 0 of r is set: both constant terms are 1
}
inline const L2 ONE = L2::mono(0), T = L2::mono(1), TI = L2::mono(-1);
inline L2 poly(std::initializer_list<int> exps) {
    L2 r;
    for (int e : exps) r += L2::mono(e);
    return r;
}
// exact division f / d of Laurent polynomials (d != 0); returns false if d does not divide f
inline bool divide(const L2& f, const L2& d, L2& q) {
    q = L2();
    if (!f.b) return true;
    u128 rem = f.b, dv = d.b;
    int dd = hib128(dv);
    u128 qq = 0;
    while (rem) {
        int h = hib128(rem);
        if (h < dd) return false;
        rem ^= dv << (h - dd);
        qq |= (u128)1 << (h - dd);
    }
    q = L2::raw(f.lo - d.lo, qq);
    return true;
}
inline std::string str(const L2& a) {  // e.g. "1 + t^2 + t^-1" style, increasing exponents
    if (!a.b) return "0";
    std::string s;
    for (int e : a.exps()) {
        if (!s.empty()) s += " + ";
        s += e == 0 ? "1" : e == 1 ? "t" : "t^" + std::to_string(e);
    }
    return s;
}

// ------------------------------------------------------------------------------------------------------- matrices
struct LMat {
    int r = 0, c = 0;
    std::vector<L2> e;
    LMat() {}
    LMat(int rows, int cols) : r(rows), c(cols), e(rows * cols) {}
    L2& operator()(int i, int j) { return e[i * c + j]; }
    const L2& operator()(int i, int j) const { return e[i * c + j]; }
    bool operator==(const LMat& o) const { return r == o.r && c == o.c && e == o.e; }
    bool operator!=(const LMat& o) const { return !(*this == o); }
    size_t hash() const {
        size_t h = 1469598103934665603ULL;
        for (auto& x : e) h = (h ^ x.hash()) * 1099511628211ULL;
        return h;
    }
    int size_terms() const {
        int s = 0;
        for (auto& x : e) s += x.terms();
        return s;
    }  // total number of monomials
};
struct LMatHash {
    size_t operator()(const LMat& a) const { return a.hash(); }
};
typedef std::unordered_set<LMat, LMatHash> MatSet;
template <class V> using MatMap = std::unordered_map<LMat, V, LMatHash>;

inline LMat eye(int m) {
    LMat A(m, m);
    for (int i = 0; i < m; i++) A(i, i) = ONE;
    return A;
}
inline LMat operator*(const LMat& A, const LMat& B) {
    cm::check(A.c == B.r, "matrix size mismatch");
    LMat C(A.r, B.c);
    for (int i = 0; i < A.r; i++)
        for (int k = 0; k < A.c; k++) {
            const L2& a = A(i, k);
            if (!a.b) continue;
            for (int j = 0; j < B.c; j++) {
                const L2& b = B(k, j);
                if (b.b) C(i, j) += a * b;
            }
        }
    return C;
}
inline LMat operator+(const LMat& A, const LMat& B) {
    LMat C = A;
    for (size_t i = 0; i < C.e.size(); i++) C.e[i] += B.e[i];
    return C;
}
inline LMat scale(const LMat& A, int k) {
    LMat B = A;
    for (auto& x : B.e) x = x.shift(k);
    return B;
}  // t^k A
inline LMat transpose(const LMat& A) {
    LMat B(A.c, A.r);
    for (int i = 0; i < A.r; i++)
        for (int j = 0; j < A.c; j++) B(j, i) = A(i, j);
    return B;
}
inline LMat conjT(const LMat& A) {
    LMat B(A.c, A.r);
    for (int i = 0; i < A.r; i++)
        for (int j = 0; j < A.c; j++) B(j, i) = A(i, j).conj();
    return B;
}
inline int minexp(const LMat& A) {
    int lo = INT_MAX;
    for (auto& x : A.e)
        if (x.b) lo = std::min(lo, x.lo);
    return lo;
}
inline int maxexp(const LMat& A) {
    int hi = INT_MIN;
    for (auto& x : A.e)
        if (x.b) hi = std::max(hi, x.deg());
    return hi;
}
inline LMat norm(const LMat& A) {
    int lo = minexp(A);
    return lo == INT_MAX ? A : scale(A, -lo);
}  // representative modulo homotheties
inline bool is_scalar(const LMat& A, int* k = nullptr) {
    const L2& d = A(0, 0);
    if (d.terms() != 1) return false;
    for (int i = 0; i < A.r; i++)
        for (int j = 0; j < A.c; j++)
            if (A(i, j) != (i == j ? d : L2())) return false;
    if (k) *k = d.lo;
    return true;
}
inline std::vector<std::vector<int>> at1(const LMat& A) {  // value at t = 1, over F_2
    std::vector<std::vector<int>> R(A.r, std::vector<int>(A.c));
    for (int i = 0; i < A.r; i++)
        for (int j = 0; j < A.c; j++) R[i][j] = A(i, j).at1();
    return R;
}
// determinant by the Leibniz formula (sizes up to 7), and the inverse of a matrix with monomial determinant (adjugate)
inline L2 det(const LMat& A) {
    int m = A.r;
    std::vector<int> p(m);
    std::iota(p.begin(), p.end(), 0);
    L2 tot;
    do {
        L2 term = ONE;
        for (int a = 0; a < m && term.b; a++) term = term * A(a, p[a]);
        tot += term;
    } while (std::next_permutation(p.begin(), p.end()));
    return tot;
}
inline L2 minor_(const LMat& A, int skipr, int skipc) {
    int m = A.r;
    LMat B(m - 1, m - 1);
    for (int i = 0, ii = 0; i < m; i++) {
        if (i == skipr) continue;
        for (int j = 0, jj = 0; j < m; j++) {
            if (j == skipc) continue;
            B(ii, jj++) = A(i, j);
        }
        ii++;
    }
    return m == 1 ? ONE : det(B);
}
inline LMat inverse(const LMat& A) {
    int m = A.r;
    L2 d = det(A);
    cm::check(d.terms() == 1, "determinant is not a monomial");
    LMat B(m, m);
    for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++) B(i, j) = minor_(A, j, i).shift(-d.lo);
    return B;
}
inline LMat ninv(const LMat& A) { return norm(inverse(A)); }

// ------------------------------------------------------------------------------------------------------- Burau
// reduced Burau matrix beta_n(sigma_i) modulo 2: row i is (.., t, t, 1, ..) with t in position i (Section 4.2)
inline LMat burau(int n, int i) {
    int m = n - 1;
    LMat A = eye(m);
    A(i - 1, i - 1) = T;
    if (i > 1) A(i - 1, i - 2) = T;
    if (i < m) A(i - 1, i) = ONE;
    return A;
}
// beta_n(sigma_i)^-1 = I + t^-1 e_i r_i: row i is (.., 1, t^-1, t^-1, ..)
inline LMat burau_inv(int n, int i) {
    int m = n - 1;
    LMat A = eye(m);
    A(i - 1, i - 1) = TI;
    if (i > 1) A(i - 1, i - 2) = ONE;
    if (i < m) A(i - 1, i) = TI;
    return A;
}
// a braid word as a list of signed generator indices (+i = sigma_i, -i = sigma_i^-1)
inline LMat word(int n, const std::vector<int>& w) {
    LMat M = eye(n - 1);
    for (int g : w) M = M * (g > 0 ? burau(n, g) : burau_inv(n, -g));
    return M;
}
// the eight (2(n-1)) generators sigma_1..sigma_{n-1}, sigma_1^-1..sigma_{n-1}^-1, in this order
inline std::vector<LMat> braid_gens(int n) {
    std::vector<LMat> g;
    for (int i = 1; i < n; i++) g.push_back(burau(n, i));
    for (int i = 1; i < n; i++) g.push_back(burau_inv(n, i));
    return g;
}

// Squier's form over F_2 (Section 4.3): N = (s + s^-1) J^S, diagonal t + t^-1, subdiagonal 1 + t, superdiagonal 1 + t^-1
inline LMat squier(int m) {
    LMat N(m, m);
    for (int i = 0; i < m; i++) {
        N(i, i) = poly({1, -1});
        if (i + 1 < m) {
            N(i + 1, i) = poly({0, 1});
            N(i, i + 1) = poly({0, -1});
        }
    }
    return N;
}
inline bool unitary(const LMat& A, const LMat& N) { return conjT(A) * N * A == N; }
inline L2 herm(const LMat& N, const LMat& x, const LMat& y) {
    return (conjT(x) * N * y)(0, 0);
}  // h(x,y) = x^* N y for columns
inline LMat colvec(const std::vector<L2>& v) {
    LMat x((int)v.size(), 1);
    for (size_t i = 0; i < v.size(); i++) x((int)i, 0) = v[i];
    return x;
}

// readable form of a matrix: rows of sorted exponent lists, e.g. [[[0], [], [1, 2]], ...]
inline std::string matstr(const LMat& A) {
    std::string s = "[";
    for (int i = 0; i < A.r; i++) {
        s += i ? ", [" : "[";
        for (int j = 0; j < A.c; j++) {
            s += j ? ", " : "";
            s += cm::vecstr(A(i, j).exps());
        }
        s += "]";
    }
    return s + "]";
}
// serialization: entries as "k e_1 ... e_k"
inline void write_mat(FILE* f, const LMat& A) {
    fprintf(f, "%d %d", A.r, A.c);
    for (auto& x : A.e) {
        auto v = x.exps();
        fprintf(f, "  %d", (int)v.size());
        for (int e : v) fprintf(f, " %d", e);
    }
    fprintf(f, "\n");
}
inline LMat read_mat(std::istream& in) {
    int r, c;
    in >> r >> c;
    LMat A(r, c);
    for (auto& x : A.e) {
        int k;
        in >> k;
        for (int q = 0; q < k; q++) {
            int e;
            in >> e;
            x += L2::mono(e);
        }
    }
    cm::check((bool)in, "bad matrix in input file");
    return A;
}
}  // namespace f2
