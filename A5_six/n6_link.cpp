// (C17) Local data (Section 15.1). Appendix A of the dissertation; see README.md.
// n6_link: n = 6, p = 2.  The 372 neighbors of [I] (the subspaces of F_2^5), their orbits under <C> (C the Coxeter
// element, the constant generator of stab_H([I]) = Z/6), certified stabilizers, and their sorting into the six
// Hbar-orbits of [I], L_1(l_1), L_1(l_2), L_1(l_3), L_1(Pi_1), L_1(Pi_2) (names I, l1, l2, l3, Pi1, Pi2) by certified
// transporters; the counts of Figure 15.1; the counting identity #(Hbar[I] n Link(v)) = N_v |stab v| / |stab [I]|; the
// edge orbits at [I]; and the stabilizer orders of the second vertices L_2(W) = [O W + u^2 O^5].
#include "../lib/n6.hpp"
using namespace std;
using namespace f2;
using lat::Sub;
using lat::CMat;
int main(int, char** argv) {
    cm::chdir_data(argv[0]);
    cm::Timer T;
    const int m = n6::m;
    CMat C = b2::coxeter(6);
    auto actW = [&](Sub W) { return lat::acts(C, W); };
    printf("|stab_H([I])| = %zu\n", n6::stab(eye(m)).size());
    vector<vector<Sub>> classes;
    set<Sub> seen;
    for (Sub W : n6::subs()) {
        if (seen.count(W)) continue;
        vector<Sub> o{W};
        Sub y = actW(W);
        while (y != W) {
            o.push_back(y);
            y = actW(y);
        }
        for (Sub x : o) seen.insert(x);
        classes.push_back(o);
    }
    map<int, int> sizes, bydim;
    for (auto& o : classes) {
        sizes[o.size()]++;
        bydim[lat::dim(o[0])]++;
    }
    printf("neighbors: %zu in %zu <C>-orbits (sizes %s; by dimension of W %s)\n", seen.size(), classes.size(),
           cm::mapstr(sizes).c_str(), cm::mapstr(bydim).c_str());
    // the flag complex: edges between subspaces of consecutive dimensions and the others; orbit pairs in the quotient
    long econs = 0, eother = 0;
    for (Sub a : n6::subs())
        for (Sub b : n6::subs())
            if (lat::psubset(a, b)) (lat::dim(b) == lat::dim(a) + 1 ? econs : eother)++;
    map<Sub, int> oid;
    for (size_t i = 0; i < classes.size(); i++)
        for (Sub x : classes[i]) oid[x] = i;
    set<pair<int, int>> qp;
    for (Sub a : n6::subs())
        for (Sub b : n6::subs())
            if (lat::psubset(a, b) && lat::dim(b) == lat::dim(a) + 1) qp.insert({oid[a], oid[b]});
    printf(
        "flag complex of F_2^5: %ld edges between consecutive dimensions, %ld others; %zu pairs of <C>-orbits joined by consecutive incidences\n",
        econs, eother, qp.size());
    map<string, pair<size_t, bool>> repinfo;
    for (auto& nm : n6::REPN) {
        auto S = n6::stab(n6::rep_lat(nm));
        repinfo[nm] = {S.size(), n6::is_abelian(S)};
    }
    printf("representatives (order, abelian):");
    for (auto& nm : n6::REPN)
        printf(" %s (%zu, %s)", nm.c_str(), repinfo[nm].first, repinfo[nm].second ? "True" : "False");
    printf("\n");
    struct Res {
        Sub W;
        int sz, d;
        size_t s;
        string typ;
    };
    vector<Res> res;
    for (auto& o : classes) {
        Sub W = o[0];
        LMat L = n6::lat_of(W);
        auto S = n6::stab(L);
        pair<size_t, bool> sig{S.size(), n6::is_abelian(S)};
        string typ;
        for (auto& nm : n6::REPN) {
            if (repinfo[nm] != sig) continue;
            if (!se::transporters(n6::rep_lat(nm), L, true).empty()) {
                typ = nm;
                break;
            }
        }
        res.push_back({W, (int)o.size(), lat::dim(W), S.size(), typ});
    }
    printf("classification done (%.0fs)\n", T.sec());
    int uncl = 0;
    for (auto& nm : n6::REPN) {
        int N = 0;
        map<int, int> sz, dims;
        for (auto& r : res)
            if (r.typ == nm) {
                N += r.sz;
                sz[r.sz]++;
                dims[r.d] += r.sz;
            }
        printf("  type %-3s |stab| %4zu : %3d neighbors; <C>-orbit sizes %s; by dim of W %s\n", nm.c_str(),
               repinfo[nm].first, N, cm::mapstr(sz).c_str(), cm::mapstr(dims).c_str());
    }
    for (auto& r : res) uncl += r.typ.empty();
    printf("unclassified: %d\n", uncl);
    cm::check(uncl == 0, "classification");
    for (auto& nm : n6::REPN) {
        if (nm == "I") continue;
        int N = 0;
        for (auto& r : res)
            if (r.typ == nm) N += r.sz;
        size_t s = repinfo[nm].first;
        printf("  group points in Link(%s): %d * %zu / 6 = %s\n", nm.c_str(), N, s,
               (N * s) % 6 == 0 ? to_string(N * s / 6).c_str() : "not an integer");
    }
    int nI = 0;
    map<int, int> lst;
    for (auto& r : res)
        if (r.typ == "I") {
            nI++;
            lst[6 / r.sz]++;
        }
    printf("loops at [I]: %d/2 = %d ; loop stabilizer orders %s\n", nI, nI / 2, cm::mapstr(lst).c_str());
    for (auto& nm : n6::REPN) {
        if (nm == "I") continue;
        int k = 0;
        map<int, int> st;
        for (auto& r : res)
            if (r.typ == nm) {
                k++;
                st[6 / r.sz]++;
            }
        printf("  edge orbits [I]--%s: %d, stabilizer orders %s\n", nm.c_str(), k, cm::mapstr(st).c_str());
    }
    for (auto& nm : n6::REPN) {
        if (nm == "I") continue;
        cm::Timer t1;
        auto S = n6::stab(lat::BWc(n6::rep_sub(nm), m, 2));
        printf("  |stab_H(L_2(%s))| = %zu (%.0fs)\n", nm.c_str(), S.size(), t1.sec());
        fflush(stdout);
    }
    printf("total %.0fs\n", T.sec());
}
