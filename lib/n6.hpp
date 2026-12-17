// Shared header for the programs of Appendix A of the dissertation; see README.md.
// Six strands modulo 2 (Chapter 15), m = 5: the six representatives [I], L_1(l_1), L_1(l_2), L_1(l_3), L_1(Pi_1),
// L_1(Pi_2) of the Hbar-orbits on Link([I]) (named I, l1, l2, l3, Pi1, Pi2), the lattices of neighbors,
// certified stabilizers and transporters (lib/stabenum.hpp), and the splitting type of the vector bundle of a vertex
// (Section 15.3; compared with the independent implementation of A5_six/energy_core.h by splitting_type_check).
#pragma once
#include "stabenum.hpp"
#include "braid2.hpp"

namespace n6 {
using namespace f2;
using lat::Sub;
using lat::CMat;
const int n = 6, m = 5;
inline int E(std::initializer_list<int> idx) {
    int v = 0;
    for (int i : idx) v |= 1 << (i - 1);
    return v;
}  // e_i1 + e_i2 + ...
inline const std::vector<std::string> REPN = {"I", "l1", "l2", "l3", "Pi1", "Pi2"};
// W = 0 for [I]; l_1 = <e2+e4>, l_2 = <e1+e2+e4>, l_3 = <e1+e4>, Pi_1 = <e2+e4, e1+e4+e5>, Pi_2 = <e1+e4, e2+e5>
inline Sub rep_sub(const std::string& nm) {
    if (nm == "I") return 0;
    if (nm == "l1") return lat::span({E({2, 4})});
    if (nm == "l2") return lat::span({E({1, 2, 4})});
    if (nm == "l3") return lat::span({E({1, 4})});
    if (nm == "Pi1") return lat::span({E({2, 4}), E({1, 4, 5})});
    if (nm == "Pi2") return lat::span({E({1, 4}), E({2, 5})});
    cm::fail("unknown representative " + nm);
    return 0;
}
inline LMat lat_of(Sub W) { return W ? lat::BW(W, m) : eye(m); }
inline LMat rep_lat(const std::string& nm) { return lat_of(rep_sub(nm)); }
inline const std::vector<Sub>& subs() {
    static std::vector<Sub> s = lat::subspaces(m);
    return s;
}
inline std::vector<LMat> stab(const LMat& L) { return se::stab(L); }
inline bool is_abelian(const std::vector<LMat>& S) {
    for (size_t i = 0; i < S.size(); i++)
        for (size_t j = i + 1; j < S.size(); j++) {
            LMat x = norm(S[i] * S[j]), y = norm(S[j] * S[i]);
            if (x != y) return false;
        }
    return true;
}
inline std::vector<LMat> neighbors(const LMat& L) {
    std::vector<LMat> v;
    for (Sub W : subs()) v.push_back(L * lat::BW(W, m));
    return v;
}

// splitting type a_1 >= ... >= a_5 of E_Lambda for the lattice with basis B: d(k) = dim of {y : deg y <= k, val_t(J_B y) >= 0},
// J_B = B^* N B, and d(k) - d(k-1) = #{i : a_i >= -k}
inline std::vector<int> splitting_type(const LMat& B, int L = -30, int K0 = -4, int K1 = 7) {
    LMat J = conjT(B) * squier(m) * B;
    std::map<int, int> d;
    for (int k = K0 - 1; k <= K1; k++) {
        int nper = k - L + 1;
        if (nper <= 0) {
            d[k] = 0;
            continue;
        }
        int nun = m * nper, nw = (nun + 63) / 64;
        std::map<std::pair<int, int>, std::vector<uint64_t>> eq;
        for (int j = 0; j < m; j++)
            for (int e = L; e <= k; e++) {
                int idx = j * nper + (e - L);
                for (int i = 0; i < m; i++)
                    for (int dd : J(i, j).exps()) {
                        int f = dd + e;
                        if (f < 0) {
                            auto& row = eq[{i, f}];
                            if (row.empty()) row.assign(nw, 0);
                            row[idx >> 6] ^= 1ULL << (idx & 63);
                        }
                    }
            }
        std::vector<std::vector<uint64_t>> rows;
        for (auto& kv : eq) rows.push_back(kv.second);
        int r = 0, nr = rows.size();
        for (int c = 0; c < nw * 64 && r < nr; c++) {
            int w = c >> 6;
            uint64_t bit = 1ULL << (c & 63);
            int piv = -1;
            for (int i = r; i < nr; i++)
                if (rows[i][w] & bit) {
                    piv = i;
                    break;
                }
            if (piv < 0) continue;
            std::swap(rows[r], rows[piv]);
            for (int i = 0; i < nr; i++)
                if (i != r && (rows[i][w] & bit))
                    for (int q = 0; q < nw; q++) rows[i][q] ^= rows[r][q];
            r++;
        }
        d[k] = nun - r;
    }
    std::vector<int> a;
    int prev = 0;
    for (int k = K0; k <= K1; k++) {
        int cc = d[k] - d[k - 1];
        for (int q = 0; q < cc - prev; q++) a.push_back(-k);
        prev = cc;
    }
    std::sort(a.rbegin(), a.rend());
    return a;
}
inline int energy(const std::vector<int>& a) {
    int e = 0;
    for (int x : a) e += (x + 1) * (x + 1);
    return e;
}
}  // namespace n6
