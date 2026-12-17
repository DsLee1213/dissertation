// (C10) Propositions 17.2 and 17.3. Appendix A of the dissertation; see README.md.
// region_pi1: a presentation of pi_1 of the complex Y of the proof of Proposition 17.2, or of Y u W, from the files
// written by region into DIR.  The 2-cells are the triangles of the 1-skeleton and the cells along the loops of R and of
// gamma; for Y u W the 41 level-one vertices of W are added with their edges.  The edges of a spanning tree (breadth-first
// from vertex 0) are collapsed, one generator per remaining edge, and relators of length at most two are removed by
// union-find (with signs) until nothing changes.  Writes DIR/pres_<VARIANT>.txt (first line: generators, relators; then
// one relator per line: length, letters +-(g+1)), which region_tietze reduces further.
//   usage: region_pi1 DIR VARIANT      VARIANT = Y or YW     (DIR relative to data/)
#include "../lib/common.hpp"
using namespace std;
typedef unsigned long long u64;
template <class T> static vector<T> rvec(const string& fn) {
    FILE* f = fopen(fn.c_str(), "rb");
    cm::check(f, "missing " + fn);
    size_t n;
    cm::check(fread(&n, sizeof n, 1, f) == 1, "read " + fn);
    vector<T> v(n);
    cm::check(n == 0 || fread(v.data(), sizeof(T), n, f) == n, "read " + fn);
    fclose(f);
    return v;
}
struct Mat {
    u64 e[16];
};
int main(int argc, char** argv) {
    cm::chdir_data(argv[0]);
    cm::check(argc == 3, "usage: region_pi1 DIR Y|YW");
    string dir = argv[1], variant = argv[2];
    cm::check(variant == "Y" || variant == "YW", "VARIANT must be Y or YW");
    bool withW = variant == "YW";
    size_t NV = rvec<Mat>(dir + "/verts.bin").size();
    vector<pair<int, int>> E = rvec<pair<int, int>>(dir + "/edges.bin");
    size_t NW = 0;
    if (withW) {
        auto Ed = rvec<pair<int, int>>(dir + "/w_down.bin"), El = rvec<pair<int, int>>(dir + "/w_level1.bin");
        int mx = -1;
        for (auto& e : Ed) mx = max(mx, e.second);
        for (auto& e : El) mx = max(mx, max(e.first, e.second));
        NW = mx + 1;
        for (auto& e : Ed) E.push_back({e.first, (int)NV + e.second});
        for (auto& e : El) E.push_back({(int)NV + e.first, (int)NV + e.second});
    }
    size_t N = NV + NW;
    for (auto& e : E)
        if (e.first > e.second) swap(e.first, e.second);
    sort(E.begin(), E.end());
    E.erase(unique(E.begin(), E.end()), E.end());
    // adjacency (CSR)
    vector<int> deg(N, 0);
    for (auto& e : E) {
        deg[e.first]++;
        deg[e.second]++;
    }
    vector<size_t> off(N + 1, 0);
    for (size_t i = 0; i < N; i++) off[i + 1] = off[i] + deg[i];
    vector<int> adj(off[N]);
    vector<size_t> pos(off.begin(), off.end() - 1);
    for (auto& e : E) {
        adj[pos[e.first]++] = e.second;
        adj[pos[e.second]++] = e.first;
    }
    for (size_t i = 0; i < N; i++) sort(adj.begin() + off[i], adj.begin() + off[i + 1]);
    // spanning tree (breadth-first from 0)
    vector<int> par(N, -2);
    par[0] = -1;
    vector<int> q = {0};
    size_t qi = 0;
    vector<u64> treeE;
    auto ek = [](int a, int b) -> u64 {
        if (a > b) swap(a, b);
        return ((u64)a << 32) | (u64)b;
    };
    while (qi < q.size()) {
        int v = q[qi++];
        for (size_t k = off[v]; k < off[v + 1]; k++) {
            int w = adj[k];
            if (par[w] == -2) {
                par[w] = v;
                q.push_back(w);
                treeE.push_back(ek(v, w));
            }
        }
    }
    printf("[%s] vertices %zu (level-one %zu), edges %zu, connected: %s\n", variant.c_str(), N, NW, E.size(),
           q.size() == N ? "yes" : "NO");
    sort(treeE.begin(), treeE.end());
    // generators: the non-tree edges
    vector<u64> EK(E.size());
    for (size_t i = 0; i < E.size(); i++) EK[i] = ek(E[i].first, E[i].second);
    vector<int> gid(E.size(), -1);
    int ng = 0;
    for (size_t i = 0; i < E.size(); i++)
        if (!binary_search(treeE.begin(), treeE.end(), EK[i])) gid[i] = ng++;
    auto letter = [&](int a, int b, int& g, int& s) -> bool {
        u64 k = ek(a, b);
        size_t i = lower_bound(EK.begin(), EK.end(), k) - EK.begin();
        cm::check(i < EK.size() && EK[i] == k, cm::fmt("edge missing %d %d", a, b));
        if (gid[i] < 0) return false;
        g = gid[i];
        s = (a < b) ? 1 : -1;
        return true;
    };
    // relators: triangles, loops of R, loops gamma
    vector<vector<pair<int, int>>> rels;
    rels.reserve(1 << 20);
    auto addcyc = [&](const vector<int>& cy) {
        vector<pair<int, int>> w;
        for (size_t i = 0; i < cy.size(); i++) {
            int g, s;
            if (letter(cy[i], cy[(i + 1) % cy.size()], g, s)) w.push_back({g, s});
        }
        if (!w.empty()) rels.push_back(w);
    };
    size_t ntri = 0;
    for (auto& e : E) {
        int i = e.first, j = e.second;
        size_t a = off[i], b = off[j];
        while (a < off[i + 1] && b < off[j + 1]) {
            if (adj[a] < adj[b])
                a++;
            else if (adj[a] > adj[b])
                b++;
            else {
                int l = adj[a];
                if (l > j) {
                    addcyc({i, j, l});
                    ntri++;
                }
                a++;
                b++;
            }
        }
    }
    vector<int> rc = rvec<int>(dir + "/r_cells.bin"), gc = rvec<int>(dir + "/gamma_cells.bin");
    size_t nr = 0, ngam = 0;
    for (size_t c = 0; c + 30 <= rc.size(); c += 30) {
        addcyc(vector<int>(rc.begin() + c, rc.begin() + c + 30));
        nr++;
    }
    for (size_t c = 0; c + 9 <= gc.size(); c += 9) {
        addcyc(vector<int>(gc.begin() + c, gc.begin() + c + 8));
        ngam++;
    }
    printf("[%s] generators %d, triangles %zu, cells along R %zu, cells along gamma %zu\n", variant.c_str(), ng, ntri,
           nr, ngam);
    // collapse relators of length <= 2 (union-find with signs)
    vector<int> P(ng);
    vector<signed char> S(ng, 1);
    vector<char> triv(ng, 0);
    iota(P.begin(), P.end(), 0);
    auto find = [&](int g) -> pair<int, int> {
        int s = 1, x = g;
        vector<int> path;
        while (P[x] != x) {
            path.push_back(x);
            s *= S[x];
            x = P[x];
        }
        for (int y : path) {
            int sy = 1, z = y;
            while (P[z] != z) {
                sy *= S[z];
                z = P[z];
            }
            P[y] = x;
            S[y] = sy;
        }
        return {x, s};
    };
    bool changed = true;
    int pass = 0;
    while (changed) {
        changed = false;
        pass++;
        vector<vector<pair<int, int>>> keep;
        keep.reserve(rels.size());
        for (auto& w : rels) {
            vector<pair<int, int>> u;
            u.reserve(w.size());
            for (auto& [g, s] : w) {
                auto [r, sg] = find(g);
                if (triv[r]) continue;
                int ss = s * sg;
                if (!u.empty() && u.back().first == r && u.back().second == -ss)
                    u.pop_back();
                else
                    u.push_back({r, ss});
            }
            while (u.size() >= 2 && u.front().first == u.back().first && u.front().second == -u.back().second) {
                u.pop_back();
                u.erase(u.begin());
            }
            if (u.empty()) {
                changed = true;
                continue;
            }
            if (u.size() == 1) {
                triv[u[0].first] = 1;
                changed = true;
                continue;
            }
            if (u.size() == 2 && u[0].first != u[1].first) {
                int r1 = u[0].first, r2 = u[1].first;
                P[r1] = r2;
                S[r1] = -u[0].second * u[1].second;
                changed = true;
                continue;
            }
            keep.push_back(u);
        }
        if (keep.size() != rels.size()) changed = true;
        rels.swap(keep);
        fprintf(stderr, "   pass %d: %zu relators remain\n", pass, rels.size());
        if (pass > 60) break;
    }
    vector<int> ren(ng, -1);
    int na = 0;
    for (int g = 0; g < ng; g++) {
        auto [r, s] = find(g);
        if (!triv[r] && ren[r] < 0) ren[r] = na++;
    }
    string out = dir + "/pres_" + variant + ".txt";
    FILE* f = fopen(out.c_str(), "w");
    fprintf(f, "%d %zu\n", na, rels.size());
    for (auto& w : rels) {
        vector<pair<int, int>> u;
        for (auto& [g, s] : w) {
            auto [r, sg] = find(g);
            if (triv[r]) continue;
            u.push_back({ren[r], s * sg});
        }
        fprintf(f, "%zu", u.size());
        for (auto& [g, s] : u) fprintf(f, " %d", s > 0 ? (g + 1) : -(g + 1));
        fprintf(f, "\n");
    }
    fclose(f);
    printf("[%s] after collapsing: %d generators, %zu relators -> %s\n", variant.c_str(), na, rels.size(), out.c_str());
}
