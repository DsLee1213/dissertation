// (C10) Propositions 17.2 and 17.3. Appendix A of the dissertation; see README.md.
// star_W: the complex W of the proof of Proposition 17.2 (the union of the closed stars, in the 2-skeleton of X_1, of
// L_1 and its 40 level-one neighbors) and its intersection with the complex Y.  Reads the files written by region into
// DIR (edges.bin, w_down.bin, w_level1.bin: a count, then pairs of 32-bit integers) and checks that W is simply connected
// (spanning tree, one relator per triangle, Tietze moves) and that Y n W is connected.
//   usage: star_W [DIR]     (default region, relative to data/; run run_region first)
#include "../lib/pi1.hpp"
using namespace std;
static vector<pair<int, int>> rpairs(const string& fn) {
    FILE* f = fopen(fn.c_str(), "rb");
    cm::check(f, "missing " + fn);
    uint64_t n;
    cm::check(fread(&n, 8, 1, f) == 1, "read " + fn);
    vector<pair<int, int>> v(n);
    vector<int32_t> buf(2 * n);
    cm::check(n == 0 || fread(buf.data(), 4, 2 * n, f) == 2 * n, "read " + fn);
    fclose(f);
    for (size_t i = 0; i < n; i++) v[i] = {buf[2 * i], buf[2 * i + 1]};
    return v;
}
int main(int argc, char** argv) {
    cm::chdir_data(argv[0]);
    string d = argc > 1 ? argv[1] : "region";
    auto E = rpairs(d + "/edges.bin"), E0 = rpairs(d + "/w_down.bin"), E1 = rpairs(d + "/w_level1.bin");
    const long TAG = 1000000000L;
    auto L1 = [&](long a) { return TAG + a; };  // level-one vertices
    map<long, set<long>> nbr;
    set<long> S;
    for (auto [x, a] : E0) {
        nbr[L1(a)].insert(x);
        S.insert(x);
    }
    map<long, set<long>> adjS;
    for (auto [x, y] : E)
        if (S.count(x) && S.count(y)) {
            adjS[x].insert(y);
            adjS[y].insert(x);
        }
    for (auto [a, b] : E1) {
        cm::check(nbr.count(L1(a)) && nbr.count(L1(b)), "level-one vertex without down-link");
        nbr[L1(a)].insert(L1(b));
        nbr[L1(b)].insert(L1(a));
    }
    auto adjacent = [&](long u, long w) {
        if (u >= TAG) return nbr[u].count(w) > 0;
        if (w >= TAG) return nbr[w].count(u) > 0;
        auto it = adjS.find(u);
        return it != adjS.end() && it->second.count(w) > 0;
    };
    set<array<long, 3>> Tr;
    set<pair<long, long>> WE;
    for (auto& [v, ns0] : nbr) {
        vector<long> ns(ns0.begin(), ns0.end());
        for (size_t i = 0; i < ns.size(); i++)
            for (size_t j = i + 1; j < ns.size(); j++)
                if (adjacent(ns[i], ns[j])) {
                    array<long, 3> t{v, ns[i], ns[j]};
                    sort(t.begin(), t.end());
                    Tr.insert(t);
                }
    }
    for (auto& t : Tr)
        for (int i = 0; i < 3; i++)
            for (int j = i + 1; j < 3; j++) WE.insert({t[i], t[j]});
    for (auto& [v, ns] : nbr)
        for (long w : ns) WE.insert({min(v, w), max(v, w)});
    set<long> WVs;
    for (auto& e : WE) {
        WVs.insert(e.first);
        WVs.insert(e.second);
    }
    vector<long> WV(WVs.begin(), WVs.end());
    map<long, int> idx;
    for (size_t i = 0; i < WV.size(); i++) idx[WV[i]] = i;
    vector<vector<int>> adj(WV.size());
    for (auto& [u, w] : WE) {
        adj[idx[u]].push_back(idx[w]);
        adj[idx[w]].push_back(idx[u]);
    }
    vector<int> par(WV.size(), -2);
    par[0] = -1;
    set<pair<int, int>> tree;
    vector<int> fr{0};
    size_t reached = 1;
    while (!fr.empty()) {
        vector<int> nf;
        for (int v : fr)
            for (int w : adj[v])
                if (par[w] == -2) {
                    par[w] = v;
                    tree.insert({min(v, w), max(v, w)});
                    nf.push_back(w);
                    reached++;
                }
        fr = nf;
    }
    map<pair<int, int>, int> gid;
    for (auto& [u, w] : WE) {
        auto e = make_pair(min(idx[u], idx[w]), max(idx[u], idx[w]));
        if (!tree.count(e) && !gid.count(e)) {
            int k = gid.size();
            gid[e] = k;
        }
    }
    auto let = [&](int a, int b, pi1::Word& w) {
        auto e = make_pair(min(a, b), max(a, b));
        if (tree.count(e)) return;
        w.push_back({gid[e], a < b ? 1 : -1});
    };
    vector<pi1::Word> rels;
    for (auto& t : Tr) {
        pi1::Word w;
        let(idx[t[0]], idx[t[1]], w);
        let(idx[t[1]], idx[t[2]], w);
        let(idx[t[2]], idx[t[0]], w);
        rels.push_back(w);
    }
    auto res = pi1::simplify_presentation(gid.size(), rels);
    printf("W: %zu vertices, %zu edges, %zu triangles; connected %s; pi_1: %d generators, %zu relators%s\n", WV.size(),
           WE.size(), Tr.size(), reached == WV.size() ? "True" : "False", res.ngens, res.rels.size(),
           reached == WV.size() && res.ngens == 0 ? "  => simply connected" : "");
    map<long, long> comp;
    for (long v : S) comp[v] = v;
    function<long(long)> f = [&](long x) {
        while (comp[x] != x) {
            comp[x] = comp[comp[x]];
            x = comp[x];
        }
        return x;
    };
    size_t ne = 0;
    for (auto& [u, w] : WE)
        if (u < TAG && w < TAG) {
            comp[f(u)] = f(w);
            ne++;
        }
    set<long> roots;
    for (long v : S) roots.insert(f(v));
    printf("Y n W: %zu vertices, %zu edges, components %zu\n", S.size(), ne, roots.size());
    cm::check(reached == WV.size() && res.ngens == 0 && roots.size() == 1, "W simply connected and Y n W connected");
}
