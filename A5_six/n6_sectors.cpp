// (C20) The sectors through [I] (Figure 15.2). Appendix A of the dissertation; see README.md.
// n6_sectors: n = 6, p = 2.  The data of Figure 15.2 (no proof uses them).
//   * the 15 isotropic points and 7 totally isotropic planes of F_2^5, as the <C>-orbits of l_1, l_2, l_3 and Pi_1, Pi_2,
//     the 21 flags l < Pi among them and their four <C>-orbits (one representative each, with Pi = Pi_1 or Pi_2);
//   * the wall vertices L_c(W) = [O W + u^c O^5] (W = l_1, l_2, l_3, Pi_1, Pi_2; c = 1, 2, 3) and the sector vertices
//     [O l + u^{c_1} O Pi + u^{c_1+c_2} O^5] with (c_1, c_2) = (1, 1), (2, 1), (1, 2);
//   * their Hbar-orbits: vertices with different splitting types, or different multisets of the splitting types of their
//     372 neighbors, lie in different orbits; vertices agreeing in both are compared by the certified enumeration of
//     transporters (an empty result proves that they lie in different orbits);
//   * the labels of the figure: sector a is the sector of type (l_2, Pi_1) whose vertex (1, 1) lies in the orbit of that
//     of l_1 < Pi_1, and V_1, ..., V_8 (sans-serif in Figure 15.2) are the orbits of the vertices (1, 1), (2, 1), (1, 2)
//     in the order of the caption;
//     the program checks the equalities stated in the caption and that all other labels are distinct;
//   * the representatives in n6_reps.txt (read by energy_check, energy_closure and detours) are identified with these
//     vertices, which checks their names; the two orbits of type (0,0,-1,-1,-3) met in the proof of Theorem 15.10 are not
//     among them and are named E6_96 and E6_256 after their stabilizer orders.
#include "../lib/n6.hpp"
using namespace std;
using namespace f2;
using lat::Sub;
using lat::CMat;
const int m = n6::m;
typedef vector<pair<vector<int>, int>> Spec;
static string tstr(const vector<int>& a) {
    string s = "(";
    for (size_t i = 0; i < a.size(); i++) s += (i ? "," : "") + to_string(a[i]);
    return s + ")";
}
static Spec spectrum(const LMat& L) {
    map<vector<int>, int> c;
    for (Sub W : n6::subs()) c[n6::splitting_type(L * lat::BW(W, m))]++;
    return Spec(c.begin(), c.end());
}
// the lattice O l + u^c1 O Pi + u^(c1+c2) O^5, by a basis adapted to the flag l < Pi < F_2^5
static LMat sector_vertex(Sub l, Sub Pi, int c1, int c2) {
    vector<int> basis;
    Sub S = 1;
    auto addv = [&](int v) {
        if (!((S >> v) & 1)) {
            basis.push_back(v);
            S = lat::span(basis);
        }
    };
    for (int v : lat::elems(l)) addv(v);
    size_t d1 = basis.size();
    for (int v : lat::elems(Pi)) addv(v);
    size_t d2 = basis.size();
    for (int v = 1; v < 32; v++) addv(v);
    cm::check(d1 == 1 && d2 == 2 && basis.size() == 5, "adapted basis");
    LMat B(m, m);
    for (int j = 0; j < m; j++) {
        int e = j < 1 ? 0 : j < 2 ? -c1 : -(c1 + c2);
        for (int i = 0; i < m; i++)
            if ((basis[j] >> i) & 1) B(i, j) = L2::mono(e);
    }
    return B;
}
struct Vtx {
    string name;
    LMat L;
    vector<int> type;
    Spec spec;
    size_t stab = 0;
    int orbit = -1;
};
int main(int, char** argv) {
    cm::chdir_data(argv[0]);
    cm::Timer T;
    CMat C = b2::coxeter(6);
    auto orbitC = [&](Sub W) {
        vector<Sub> o{W};
        for (Sub y = lat::acts(C, W); y != W; y = lat::acts(C, y)) o.push_back(y);
        return o;
    };
    // isotropic points and planes, flags
    map<string, Sub> REP;
    for (auto& nm : n6::REPN) REP[nm] = n6::rep_sub(nm);
    map<Sub, string> typeof_;
    for (string nm : {"l1", "l2", "l3", "Pi1", "Pi2"})
        for (Sub W : orbitC(REP[nm])) typeof_[W] = nm;
    int npts = 0, npl = 0;
    for (auto& [W, nm] : typeof_) (lat::dim(W) == 1 ? npts : npl)++;
    vector<pair<Sub, Sub>> flags;
    for (auto& [l, a] : typeof_)
        for (auto& [P, b] : typeof_)
            if (lat::dim(l) == 1 && lat::dim(P) == 2 && lat::subset(l, P)) flags.push_back({l, P});
    printf(
        "isotropic points %d (orbits of l1, l2, l3: %zu, %zu, %zu), totally isotropic planes %d (orbits of Pi1, Pi2: %zu, %zu); flags l < Pi: %zu\n",
        npts, orbitC(REP["l1"]).size(), orbitC(REP["l2"]).size(), orbitC(REP["l3"]).size(), npl,
        orbitC(REP["Pi1"]).size(), orbitC(REP["Pi2"]).size(), flags.size());
    set<pair<Sub, Sub>> seen;
    vector<pair<Sub, Sub>> frep;
    vector<size_t> fsize;
    for (auto& f : flags) {
        if (seen.count(f)) continue;
        vector<pair<Sub, Sub>> o{f};
        for (auto y = make_pair(lat::acts(C, f.first), lat::acts(C, f.second)); y != f;
             y = {lat::acts(C, y.first), lat::acts(C, y.second)})
            o.push_back(y);
        for (auto& x : o) seen.insert(x);
        pair<Sub, Sub> r = o[0];
        for (auto& x : o)
            if (x.second == REP["Pi1"] || x.second == REP["Pi2"]) {
                r = x;
                if (x.first == REP["l1"] || x.first == REP["l3"]) break;
            }
        frep.push_back(r);
        fsize.push_back(o.size());
    }
    printf("<C>-orbits of flags: %zu;", frep.size());
    for (size_t i = 0; i < frep.size(); i++)
        printf(" (%s < %s) x %zu", typeof_[frep[i].first].c_str(), typeof_[frep[i].second].c_str(), fsize[i]);
    printf("\n");
    cm::check(npts == 15 && npl == 7 && flags.size() == 21 && frep.size() == 4, "isotropic flags");
    // the vertices
    vector<Vtx> V;
    for (string nm : {"l1", "l2", "l3", "Pi1", "Pi2"})
        for (int c = 1; c <= 3; c++) V.push_back({cm::fmt("L%d(%s)", c, nm.c_str()), lat::BWc(REP[nm], m, c), {}, {}});
    vector<string> fname;
    int nl2 = 0;
    for (auto& [l, P] : frep) {
        string nm = typeof_[l] + "<" + typeof_[P];
        if (typeof_[l] == "l2") nm += nl2++ ? "#2" : "#1";
        fname.push_back(nm);
        for (auto [c1, c2] : vector<pair<int, int>>{{1, 1}, {2, 1}, {1, 2}})
            V.push_back({cm::fmt("(%d,%d) of %s", c1, c2, nm.c_str()), sector_vertex(l, P, c1, c2), {}, {}});
    }
    for (auto& v : V) {
        v.type = n6::splitting_type(v.L);
        v.spec = spectrum(v.L);
    }
    printf("%zu vertices: splitting types and neighbor spectra (%.0fs)\n", V.size(), T.sec());
    fflush(stdout);
    // orbits
    vector<int> orep;
    int ntr = 0;
    for (size_t i = 0; i < V.size(); i++) {
        for (int r : orep) {
            if (V[r].type != V[i].type || V[r].spec != V[i].spec) continue;
            ntr++;
            cm::Timer t1;
            bool same = !se::transporters(V[r].L, V[i].L, true).empty();
            printf("  same invariants: %s and %s; transporter %s (%.0fs)\n", V[r].name.c_str(), V[i].name.c_str(),
                   same ? "found" : "none: different orbits", t1.sec());
            if (same) {
                V[i].orbit = V[r].orbit;
                break;
            }
        }
        if (V[i].orbit < 0) {
            V[i].orbit = orep.size();
            orep.push_back(i);
        }
    }
    printf("%zu Hbar-orbits; %d transporter searches (%.0fs)\n", orep.size(), ntr, T.sec());
    fflush(stdout);
    // labels
    auto idx = [&](const string& nm) {
        for (size_t i = 0; i < V.size(); i++)
            if (V[i].name == nm) return (int)i;
        cm::fail("no vertex " + nm);
        return -1;
    };
    auto orb = [&](const string& nm) { return V[idx(nm)].orbit; };
    string a = orb("(1,1) of l2<Pi1#1") == orb("(1,1) of l1<Pi1") ? "l2<Pi1#1" : "l2<Pi1#2",
           b = a == "l2<Pi1#1" ? "l2<Pi1#2" : "l2<Pi1#1";
    cm::check(orb("(1,1) of " + a) == orb("(1,1) of l1<Pi1") && orb("(1,1) of " + b) != orb("(1,1) of l1<Pi1"),
              "sector a");
    vector<pair<string, vector<string>>> S = {{"V1", {"(1,1) of l1<Pi1", "(1,1) of " + a}},
                                              {"V2", {"(1,1) of " + b}},
                                              {"V3", {"(1,1) of l3<Pi2"}},
                                              {"V4", {"(2,1) of l1<Pi1", "(2,1) of " + a}},
                                              {"V5", {"(2,1) of " + b}},
                                              {"V6", {"(2,1) of l3<Pi2"}},
                                              {"V7", {"(1,2) of l1<Pi1", "(1,2) of " + a, "(1,2) of " + b}},
                                              {"V8", {"(1,2) of l3<Pi2"}}};
    map<int, string> label;
    for (auto& v : V)
        if (v.name[0] == 'L') label[v.orbit] = v.name;
    bool ok = true;
    for (auto& [s, members] : S) {
        int o = orb(members[0]);
        bool same = true;
        for (auto& x : members) same &= orb(x) == o;
        bool fresh = !label.count(o);
        ok &= same && fresh;
        label[o] = s;
        string eq;
        for (auto& x : members) eq += (eq.empty() ? "" : " = ") + x;
        printf("  %s = %s: same orbit %s, distinct from the labels before it %s\n", s.c_str(), eq.c_str(),
               same ? "True" : "False", fresh ? "True" : "False");
    }
    set<int> wall;
    for (auto& v : V)
        if (v.name[0] == 'L') wall.insert(v.orbit);
    bool walls_distinct = wall.size() == 15;
    auto line_of = [&](const string& f) {
        return lat::spanstr(frep[find(fname.begin(), fname.end(), f) - fname.begin()].first);
    };
    printf("the 15 wall vertices L_c(W) lie in 15 distinct orbits: %s\n", walls_distinct ? "True" : "False");
    printf("sector a = %s, the flag %s < Pi1; sector b = %s, the flag %s < Pi1\n", a.c_str(), line_of(a).c_str(),
           b.c_str(), line_of(b).c_str());
    cm::check(ok && walls_distinct && orep.size() == 23, "Figure 15.2");
    printf("orbits (splitting type, energy, and |stab| for the vertices at distance at most 2 from [I]):\n");
    for (int r : orep) {
        bool near = V[r].name.rfind("L1", 0) == 0 || V[r].name.rfind("L2", 0) == 0 || V[r].name.rfind("(1,1)", 0) == 0;
        if (near) V[r].stab = n6::stab(V[r].L).size();
        string mem;
        for (auto& v : V)
            if (v.orbit == V[r].orbit) mem += (mem.empty() ? "" : ", ") + v.name;
        printf("  %-8s %-18s E = %2d  %-14s: %s\n", label[V[r].orbit].c_str(), tstr(V[r].type).c_str(),
               n6::energy(V[r].type), near ? cm::fmt("|stab| = %zu", V[r].stab).c_str() : "", mem.c_str());
        fflush(stdout);
    }
    // the representatives of n6_reps.txt
    ifstream in("n6_reps.txt");
    cm::check((bool)in, "missing n6_reps.txt");
    int cnt;
    in >> cnt;
    printf("n6_reps.txt:\n");
    for (int q = 0; q < cnt; q++) {
        string nm;
        in >> nm;
        LMat B(m, m);
        for (int i = 0; i < m; i++)
            for (int j = 0; j < m; j++) {
                int k;
                in >> k;
                for (int s = 0; s < k; s++) {
                    int e;
                    in >> e;
                    B(i, j) += L2::mono(e);
                }
            }
        if (q < 6) {
            bool same = nm == n6::REPN[q] && lat::key(B) == lat::key(n6::rep_lat(n6::REPN[q]));
            printf("  %-8s = the representative %s: %s\n", nm.c_str(), n6::REPN[q].c_str(), same ? "True" : "False");
            cm::check(same, "n6_reps.txt");
            continue;
        }
        auto t = n6::splitting_type(B);
        Spec sp;
        string hit;
        for (int r : orep) {
            if (V[r].type != t) continue;
            if (sp.empty()) sp = spectrum(B);
            if (V[r].spec != sp) continue;
            if (!se::transporters(V[r].L, B, true).empty()) {
                hit = label[V[r].orbit];
                break;
            }
        }
        printf("  %-8s %-18s E = %2d : %s\n", nm.c_str(), tstr(t).c_str(), n6::energy(t),
               hit.empty() ? "not among the vertices above" : ("the orbit of " + hit).c_str());
        fflush(stdout);
        cm::check(hit.empty() ? nm[0] != 'L' && nm[0] != 'S' : nm == hit, "the name in n6_reps.txt");
    }
    printf("done (%.0fs)\n", T.sec());
}
