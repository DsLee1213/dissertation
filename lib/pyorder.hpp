// Shared header for the programs of Appendix A of the dissertation; see README.md.
// Iteration orders of Python sets.  Several choices in the computations are arbitrary (which transporter of a coset,
// which vertex of a simplex is visited first, which root of a spanning tree), and any choice gives a valid result.  The
// programs that produce data printed in the text (the presentations P_0 and P_1, the relator R', the input of the coset
// enumeration for n = 6) make these choices in the order in which the first implementation, in Python, met the elements
// of its sets, so that they reproduce the printed data word for word.  That order is the slot order of a CPython 3.13
// hash table: hashes of small integers, frozensets and tuples (Objects/setobject.c, Objects/tupleobject.c) and the
// probing of set insertions (linear probes, then perturbation), emulated here.
#pragma once
#include "f2.hpp"
#include "lattice.hpp"

namespace py {
inline uint64_t shuffle_bits(uint64_t h) { return ((h ^ 89869747ULL) ^ (h << 16)) * 3644798167ULL; }
inline uint64_t int_hash(int64_t v) { return v == -1 ? (uint64_t)-2 : (uint64_t)v; }  // small integers
inline uint64_t frozenset_hash(const std::vector<int>& el) {
    uint64_t h = 0;
    for (int e : el) h ^= shuffle_bits(int_hash(e));
    h ^= ((uint64_t)el.size() + 1) * 1927868237ULL;
    h ^= (h >> 11) ^ (h >> 25);
    h = h * 69069ULL + 907133923ULL;
    return h == ~0ULL ? 590923713ULL : h;
}
inline uint64_t tuple_hash(const std::vector<uint64_t>& lanes) {
    const uint64_t P1 = 11400714785074694791ULL, P2 = 14029467366897019727ULL, P5 = 2870177450012600261ULL;
    uint64_t acc = P5;
    for (uint64_t l : lanes) {
        acc += l * P2;
        acc = (acc << 31) | (acc >> 33);
        acc *= P1;
    }
    acc += lanes.size() ^ (P5 ^ 3527539ULL);
    return acc == ~0ULL ? 1546275796ULL : acc;
}
inline uint64_t sub_hash(lat::Sub s) { return frozenset_hash(lat::elems(s)); }  // a subspace as a frozenset of vectors
inline uint64_t mat_hash(const f2::LMat& g) {  // a matrix as a tuple of tuples of frozensets
    std::vector<uint64_t> rows;
    for (int i = 0; i < g.r; i++) {
        std::vector<uint64_t> ent;
        for (int j = 0; j < g.c; j++) ent.push_back(frozenset_hash(g(i, j).exps()));
        rows.push_back(tuple_hash(ent));
    }
    return tuple_hash(rows);
}
// the slot layout of a CPython set under insertions of distinct elements (indices into the caller's list)
struct Set {
    size_t mask = 7, used = 0;
    std::vector<int> slot = std::vector<int>(8, -1);
    std::vector<uint64_t> hs;
    void insert_clean(std::vector<int>& tab, size_t msk, int k) const {
        uint64_t h = hs[k], perturb = h;
        size_t i = h & msk;
        while (true) {
            if (tab[i] < 0) {
                tab[i] = k;
                return;
            }
            if (i + 9 <= msk)
                for (size_t j = 1; j <= 9; j++)
                    if (tab[i + j] < 0) {
                        tab[i + j] = k;
                        return;
                    }
            perturb >>= 5;
            i = (i * 5 + 1 + perturb) & msk;
        }
    }
    void resize(size_t minused) {
        size_t ns = 8;
        while (ns <= minused) ns <<= 1;
        std::vector<int> t(ns, -1);
        for (int k : slot)
            if (k >= 0) insert_clean(t, ns - 1, k);
        slot = t;
        mask = ns - 1;
    }
    int add(uint64_t h) {
        hs.push_back(h);
        int k = hs.size() - 1;
        insert_clean(slot, mask, k);
        used++;
        if (used * 5 >= mask * 3) resize(used > 50000 ? used * 2 : used * 4);
        return k;
    }
    std::vector<int> order() const {
        std::vector<int> o;
        for (int k : slot)
            if (k >= 0) o.push_back(k);
        return o;
    }
};
// the elements of v in the iteration order of set(v) (v without repetitions)
template <class T, class H> std::vector<T> set_order(const std::vector<T>& v, H hash) {
    Set S;
    for (auto& x : v) S.add(hash(x));
    std::vector<T> o;
    for (int k : S.order()) o.push_back(v[k]);
    return o;
}
}  // namespace py
