// Shared header for the programs of Appendix A of the dissertation; see README.md.
// Finitely presented groups: words in a free group, free and cyclic reduction, Tietze simplification driven by short
// relators (used for pi_1 of quotient complexes), and the Smith normal form of an integer matrix (for H_1).
#pragma once
#include "common.hpp"
#include "bigint.hpp"

namespace pi1 {

using Letter = std::pair<int, int>;  // (generator, exponent +-1)
using Word = std::vector<Letter>;

inline Word inverse(const Word& w) {
    Word r;
    for (auto it = w.rbegin(); it != w.rend(); ++it) r.push_back({it->first, -it->second});
    return r;
}

// free reduction followed by cyclic reduction
inline Word freereduce(const Word& w) {
    Word out;
    for (auto& l : w) {
        if (!out.empty() && out.back().first == l.first && out.back().second == -l.second)
            out.pop_back();
        else
            out.push_back(l);
    }
    size_t a = 0, b = out.size();
    while (b - a >= 2 && out[a].first == out[b - 1].first && out[a].second == -out[b - 1].second) {
        a++;
        b--;
    }
    return Word(out.begin() + a, out.begin() + b);
}
// free reduction only (no cyclic reduction)
inline Word reduce(const Word& w) {
    Word out;
    for (auto& l : w) {
        if (!out.empty() && out.back().first == l.first && out.back().second == -l.second)
            out.pop_back();
        else
            out.push_back(l);
    }
    return out;
}

// ---------------------------------------------------------------- Smith normal form
// Invariant factors d_1 | d_2 | ... (the nonzero ones) of an integer matrix.  Sparse relation matrices are first reduced
// by unit pivots (|entry| = 1) in Markowitz order (least (row count - 1)(column count - 1)), each giving an invariant
// factor 1, in 64-bit arithmetic with overflow checks; the remaining block is brought to Hermite normal form one row at a
// time (extended Euclid on the pivot column, entries above a pivot reduced modulo the pivot) and then to Smith normal
// form, both in exact arbitrary-precision arithmetic (lib/bigint.hpp).
inline int64_t mulc(int64_t a, int64_t b) {
    int64_t r;
    cm::check(!__builtin_mul_overflow(a, b, &r), "Smith form overflow");
    return r;
}
inline int64_t subc(int64_t a, int64_t b) {
    int64_t r;
    cm::check(!__builtin_sub_overflow(a, b, &r), "Smith form overflow");
    return r;
}
typedef std::vector<std::vector<BigInt>> BMat;
inline BigInt floordiv(const BigInt& a, const BigInt& b) {
    BigInt q, r;
    BigInt::divmod(a, b, q, r);
    if (!r.zero() && (r.neg != b.neg)) q = q - BigInt(1);
    return q;
}
inline BMat hnf(const BMat& rows) {
    size_t C = rows.empty() ? 0 : rows[0].size();
    std::map<size_t, std::vector<BigInt>> basis;  // pivot column -> row
    for (auto r : rows) {
        while (true) {
            size_t piv = 0;
            while (piv < C && r[piv].zero()) piv++;
            if (piv == C) break;
            auto it = basis.find(piv);
            if (it == basis.end()) {
                if (r[piv].neg)
                    for (auto& x : r) x = -x;
                basis[piv] = r;
                break;
            }
            auto& b = it->second;
            if ((r[piv] % b[piv]).zero()) {
                BigInt q = r[piv] / b[piv];
                for (size_t k = piv; k < C; k++) r[k] = r[k] - q * b[k];
                continue;
            }
            BigInt x = r[piv], y = b[piv], u0(1), v0(0), u1(0), v1(1), a0 = x, a1 = y;
            while (!a1.zero()) {
                BigInt q = a0 / a1, t;
                t = a0 - q * a1;
                a0 = a1;
                a1 = t;
                t = u0 - q * u1;
                u0 = u1;
                u1 = t;
                t = v0 - q * v1;
                v0 = v1;
                v1 = t;
            }
            if (a0.neg) {
                a0 = -a0;
                u0 = -u0;
                v0 = -v0;
            }
            BigInt yg = y / a0, xg = x / a0;
            std::vector<BigInt> nb(C), r2(C);
            for (size_t k = 0; k < C; k++) {
                nb[k] = u0 * r[k] + v0 * b[k];
                r2[k] = yg * r[k] - xg * b[k];
            }
            b = nb;
            r = r2;
        }
        for (auto it = basis.begin(); it != basis.end(); ++it) {
            size_t j = it->first;
            const BigInt& dj = it->second[j];
            for (auto jt = basis.begin(); jt != it; ++jt) {
                auto& rr = jt->second;
                BigInt q = floordiv(rr[j], dj);
                if (!q.zero())
                    for (size_t k = j; k < C; k++) rr[k] = rr[k] - q * it->second[k];
            }
        }
    }
    BMat out;
    for (auto& [j, r] : basis) out.push_back(r);
    return out;
}
inline std::vector<BigInt> smith_big(BMat A) {
    size_t R = A.size(), C = R ? A[0].size() : 0;
    std::vector<BigInt> diag;
    size_t t = 0;
    while (t < R && t < C) {
        size_t pi = R, pj = C;
        BigInt best;
        for (size_t i = t; i < R; i++)
            for (size_t j = t; j < C; j++)
                if (!A[i][j].zero() && (best.zero() || A[i][j].abs() < best)) {
                    best = A[i][j].abs();
                    pi = i;
                    pj = j;
                }
        if (best.zero()) break;
        std::swap(A[t], A[pi]);
        for (auto& r : A) std::swap(r[t], r[pj]);
        bool clean = false;
        while (!clean) {
            clean = true;
            for (size_t i = t + 1; i < R; i++)
                if (!A[i][t].zero()) {
                    BigInt q = A[i][t] / A[t][t];
                    for (size_t j = t; j < C; j++) A[i][j] = A[i][j] - q * A[t][j];
                    if (!A[i][t].zero()) {
                        std::swap(A[t], A[i]);
                        clean = false;
                    }
                }
            for (size_t j = t + 1; j < C; j++)
                if (!A[t][j].zero()) {
                    BigInt q = A[t][j] / A[t][t];
                    for (size_t i = t; i < R; i++) A[i][j] = A[i][j] - q * A[i][t];
                    if (!A[t][j].zero()) {
                        for (auto& r : A) std::swap(r[t], r[j]);
                        clean = false;
                    }
                }
            if (clean)
                for (size_t i = t + 1; i < R && clean; i++)
                    for (size_t j = t + 1; j < C; j++)
                        if (!(A[i][j] % A[t][t]).zero()) {
                            for (size_t k = t; k < C; k++) A[t][k] = A[t][k] + A[i][k];
                            clean = false;
                            break;
                        }
        }
        diag.push_back(A[t][t].abs());
        t++;
    }
    return diag;
}
inline std::vector<int64_t> smith(std::vector<std::vector<int64_t>> A) {
    size_t R = A.size(), C = R ? A[0].size() : 0;
    std::vector<char> rowon(R, 1), colon(C, 1);
    size_t units = 0;
    while (true) {
        std::vector<int> rc(R, 0), cc(C, 0);
        for (size_t i = 0; i < R; i++)
            if (rowon[i])
                for (size_t j = 0; j < C; j++)
                    if (colon[j] && A[i][j]) {
                        rc[i]++;
                        cc[j]++;
                    }
        long best = -1;
        size_t bi = 0, bj = 0;
        for (size_t i = 0; i < R; i++)
            if (rowon[i])
                for (size_t j = 0; j < C; j++)
                    if (colon[j] && (A[i][j] == 1 || A[i][j] == -1)) {
                        long cost = (long)(rc[i] - 1) * (cc[j] - 1);
                        if (best < 0 || cost < best) {
                            best = cost;
                            bi = i;
                            bj = j;
                        }
                    }
        if (best < 0) break;
        int64_t u = A[bi][bj];
        for (size_t k = 0; k < R; k++)
            if (k != bi && rowon[k] && A[k][bj]) {
                int64_t f = mulc(A[k][bj], u);
                for (size_t j = 0; j < C; j++)
                    if (colon[j] && A[bi][j]) A[k][j] = subc(A[k][j], mulc(f, A[bi][j]));
            }
        rowon[bi] = 0;
        colon[bj] = 0;
        units++;
    }
    BMat B;
    for (size_t i = 0; i < R; i++)
        if (rowon[i]) {
            std::vector<BigInt> r;
            bool nz = false;
            for (size_t j = 0; j < C; j++)
                if (colon[j]) {
                    r.push_back(BigInt(A[i][j]));
                    nz |= A[i][j] != 0;
                }
            if (nz) B.push_back(r);
        }
    std::vector<int64_t> d(units, 1);
    for (auto& x : smith_big(hnf(B))) d.push_back(x.to64());
    std::sort(d.begin(), d.end());
    return d;
}
// abelianization of <x_0..x_{n-1} | rels>: (free rank, torsion invariant factors > 1)
inline std::pair<int, std::vector<int64_t>> abelianization(int n, const std::vector<Word>& rels) {
    if (n == 0) return {0, {}};
    std::vector<std::vector<int64_t>> A;
    for (auto& w : rels) {
        std::vector<int64_t> r(n, 0);
        bool nz = false;
        for (auto& l : w) r[l.first] += l.second;
        for (auto x : r) nz |= x != 0;
        if (nz) A.push_back(r);
    }
    auto d = smith(A);
    std::vector<int64_t> tors;
    for (auto x : d)
        if (x != 1) tors.push_back(x);
    return {n - (int)d.size(), tors};
}
inline std::string torstr(const std::vector<int64_t>& t) { return cm::vecstr(t); }

// ---------------------------------------------------------------- Tietze simplification
// Moves (each a Tietze transformation, so the group is unchanged):
//   a relator g^{+-1}                         -> g = 1, eliminate g;
//   a relator g^a h^b with g != h             -> g = h^{-ab}, eliminate g;
//   a relator with a generator g occurring once -> solve for g and substitute it everywhere.
struct Simplified {
    int ngens;
    std::vector<Word> rels;
    int h1_free;
    std::vector<int64_t> h1_tors;
};
inline Simplified simplify_presentation(int ngens, const std::vector<Word>& rels0) {
    std::vector<char> alive(ngens, 1);
    std::vector<int> sub_g(ngens, -2), sub_s(ngens, 0);  // -2: not substituted; -1: trivial; else g = sub_g^sub_s
    auto resolve = [&](int g, int s, Word& out) {
        while (sub_g[g] != -2) {
            if (sub_g[g] == -1) return;
            s *= sub_s[g];
            g = sub_g[g];
        }
        out.push_back({g, s});
    };
    std::vector<Word> words;
    for (auto& w : rels0) words.push_back(freereduce(w));
    bool changed = true;
    while (changed) {
        changed = false;
        for (auto& w : words) {
            Word w2;
            for (auto& l : w) resolve(l.first, l.second, w2);
            w = freereduce(w2);
        }
        for (auto& w : words) {
            if (w.empty()) continue;
            std::map<int, int> occ;
            for (auto& l : w) occ[l.first]++;
            if (w.size() == 1) {
                int g = w[0].first;
                if (alive[g]) {
                    alive[g] = 0;
                    sub_g[g] = -1;
                    changed = true;
                    break;
                }
            }
            if (w.size() == 2 && occ.size() == 2) {
                int g = w[0].first, a = w[0].second, h = w[1].first, b = w[1].second;
                if (alive[g] && alive[h]) {
                    alive[g] = 0;
                    sub_g[g] = h;
                    sub_s[g] = -a * b;
                    changed = true;
                    break;
                }
            }
            int single = -1;
            for (auto& l : w)
                if (occ[l.first] == 1) {
                    single = l.first;
                    break;
                }
            if (single >= 0 && w.size() > 2 && alive[single]) {
                int g = single;
                size_t i = 0;
                while (w[i].first != g) i++;
                int s0 = w[i].second;
                Word rest(w.begin() + i + 1, w.end());
                rest.insert(rest.end(), w.begin(), w.begin() + i);
                Word rep = s0 == 1 ? inverse(rest) : rest;  // g = rep
                Word repi = inverse(rep);
                alive[g] = 0;
                for (auto& x : words) {
                    Word out;
                    for (auto& l : x) {
                        if (l.first == g) {
                            auto& r = l.second == 1 ? rep : repi;
                            out.insert(out.end(), r.begin(), r.end());
                        } else
                            out.push_back(l);
                    }
                    x = freereduce(out);
                }
                changed = true;
                break;
            }
        }
    }
    std::vector<int> idx(ngens, -1);
    int k = 0;
    for (int g = 0; g < ngens; g++)
        if (alive[g]) idx[g] = k++;
    Simplified res;
    res.ngens = k;
    for (auto& w : words)
        if (!w.empty()) {
            Word w2;
            for (auto& l : w) w2.push_back({idx[l.first], l.second});
            res.rels.push_back(w2);
        }
    auto ab = abelianization(k, res.rels);
    res.h1_free = ab.first;
    res.h1_tors = ab.second;
    return res;
}

}  // namespace pi1
