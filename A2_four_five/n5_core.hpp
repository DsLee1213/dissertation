// (C5)-(C7) The quotient near the core. Appendix A of the dissertation; see README.md.
// Certified local data at the cusp vertices L_0 = [I], L_1, ..., L_M for n = 5 (written by n5_core_links to
// n5_core_links.txt and read by n5_core_quotient and cog_presentation): the stabilizer stab_H(L_m) (in a fixed
// canonical order), its image in GL_4(F_2) on Link(L_m), the orbits on the 65 link vertices, and for one vertex u per
// orbit its certified stabilizer order, its level m' and one transporter h with h u = L_{m'} (preferring elements of
// P_H, then the order canon_less).
#pragma once
#include "../lib/n5.hpp"
namespace core {
using namespace f2;
using lat::Sub;
using lat::CMat;
// canonical order of matrices: number of monomials, then the sum of all exponents, then the exponent lists entry by entry
inline int expsum(const LMat& a) {
    int s = 0;
    for (auto& x : a.e)
        for (int e : x.exps()) s += e;
    return s;
}
inline bool canon_less(const LMat& a, const LMat& b) {
    int ta = a.size_terms(), tb = b.size_terms();
    if (ta != tb) return ta < tb;
    int sa = expsum(a), sb = expsum(b);
    if (sa != sb) return sa < sb;
    for (size_t i = 0; i < a.e.size(); i++) {
        auto x = a.e[i].exps(), y = b.e[i].exps();
        if (x != y) return x < y;
    }
    return false;
}
inline void canon_sort(std::vector<LMat>& v) { std::sort(v.begin(), v.end(), canon_less); }
inline bool sub_less(Sub a, Sub b) {
    int pa = lat::popc(a), pb = lat::popc(b);
    if (pa != pb) return pa < pb;
    return lat::elems(a) < lat::elems(b);
}
// h b = t^k b for b = e_2 + e_4: h lies in the line parabolic P_H
inline bool fixes_end(const LMat& h) {
    LMat w = h * n5::bvec();
    for (int i : {0, 2})
        if (!w(i, 0).zero()) return false;
    return w(1, 0) == w(3, 0) && w(1, 0).terms() == 1;
}
struct OrbitRec {
    Sub srep = 0;
    std::vector<Sub> orbit;
    int dim = 0, stab = 0, level = 0;
    bool has_h = false;
    LMat h;
    Sub image_sub = 0;
    int ntransp = 0, in_PH = 0;
};
struct Rep {
    std::vector<LMat> stab;
    std::vector<OrbitRec> orbits;
};
inline void write(const std::string& fn, const std::map<int, Rep>& D) {
    FILE* f = fopen(fn.c_str(), "w");
    fprintf(f, "%zu\n", D.size());
    for (auto& [m, R] : D) {
        fprintf(f, "%d %zu %zu\n", m, R.stab.size(), R.orbits.size());
        for (auto& g : R.stab) write_mat(f, g);
        for (auto& o : R.orbits) {
            fprintf(f, "%llu %zu", (unsigned long long)o.srep, o.orbit.size());
            for (Sub s : o.orbit) fprintf(f, " %llu", (unsigned long long)s);
            fprintf(f, " %d %d %d %d %llu %d %d\n", o.dim, o.stab, o.level, (int)o.has_h,
                    (unsigned long long)o.image_sub, o.ntransp, o.in_PH);
            if (o.has_h) write_mat(f, o.h);
        }
    }
    fclose(f);
}
inline std::map<int, Rep> read(const std::string& fn) {
    std::ifstream in(fn);
    cm::check((bool)in, "missing " + fn + " (run n5_core_links first)");
    size_t k;
    in >> k;
    std::map<int, Rep> D;
    for (size_t q = 0; q < k; q++) {
        int m;
        size_t ns, no;
        in >> m >> ns >> no;
        Rep& R = D[m];
        for (size_t i = 0; i < ns; i++) R.stab.push_back(read_mat(in));
        for (size_t i = 0; i < no; i++) {
            OrbitRec o;
            unsigned long long s, is;
            size_t sz;
            in >> s >> sz;
            o.srep = s;
            for (size_t j = 0; j < sz; j++) {
                in >> s;
                o.orbit.push_back(s);
            }
            int hh;
            in >> o.dim >> o.stab >> o.level >> hh >> is >> o.ntransp >> o.in_PH;
            o.has_h = hh;
            o.image_sub = is;
            if (o.has_h) o.h = read_mat(in);
            R.orbits.push_back(o);
        }
    }
    return D;
}
inline std::set<CMat> image(const std::vector<LMat>& S, int m) {
    LMat B = n5::Lm(m), Bi = n5::Lminv(m);
    std::vector<CMat> v;
    for (auto& g : S) v.push_back(n5::resimg(g, B, Bi));
    return lat::gl_closure(v, 4);
}
template <class T, class F>
std::vector<std::vector<T>> orbits(const std::vector<T>& items, const std::set<CMat>& G, F apply) {
    std::set<T> seen;
    std::vector<std::vector<T>> out;
    for (auto& it : items) {
        if (seen.count(it)) continue;
        std::set<T> o;
        for (auto& M : G) o.insert(apply(M, it));
        for (auto& x : o) seen.insert(x);
        out.push_back(std::vector<T>(o.begin(), o.end()));
    }
    return out;
}
}  // namespace core
