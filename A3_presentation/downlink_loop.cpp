// (C10) Propositions 17.2 and 17.3. Appendix A of the dissertation; see README.md.
// downlink_loop: the down-link loop gamma and the relator R' (Section 17.5).
//   * the down-link of L_1 in X_0: the full subcomplex of Link(L_1) on its 20 group points (level 0), with its edges and
//     triangles; connected, Euler characteristic 0, fundamental group infinite cyclic (spanning tree + Tietze moves);
//   * a generating loop: the non-tree edges whose loops are nontrivial (adding the loop as a relator kills H_1), and the
//     shortest such loop gamma (8 edges);
//   * the group points g_W [I] = L_1 Lambda_W of gamma, reached by breadth-first search through the 40 level-0 steps
//     from [I] (radius 4), the steps d_i = g_i^-1 g_{i+1} = x_i a^k with x_i one of the 40 steps, and the braid words of
//     the x_i (breadth-first search over braid words of length <= 6);
//   * R' = the (a,b)-word of gamma via s_j -> a^(j-1) b^-1 a^(1-j): its length, its value t^10 I as a matrix, and
//     agreement with R' in relators_P0_R.txt (line 16) and relators_F.txt (line 5);
//   * agreement of C, kappa, the 40 steps and the group points of gamma with the generator data region_input.txt of the
//     computation of Proposition 17.2 (tags C, KAPPA, STEP, GAMMA; read by region).
// The spanning tree visits the neighbors of a vertex in the order of a Python set (lib/pyorder.hpp), so that the loop,
// and hence R', is the one printed in the text; any generating loop would serve.
#include "../lib/n5.hpp"
#include "../lib/pi1.hpp"
#include "../lib/pyorder.hpp"
using namespace std;
using namespace f2;
using lat::Sub;
static const char* TF(bool x) { return x ? "True" : "False"; }
int main(int, char** argv) {
    cm::chdir_data(argv[0]);
    cm::Timer T;
    const int m = 4;
    auto subs = lat::subspaces(m);
    auto lvl = n5::link_levels_L1();
    LMat L1 = n5::Lm(1);
    vector<Sub> V0;
    for (size_t i = 0; i < subs.size(); i++)
        if (lvl[i] == 0) V0.push_back(subs[i]);
    int n = V0.size();
    vector<pair<int, int>> E0;
    vector<array<int, 3>> T0;
    for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n; j++)
            if (lat::nested(V0[i], V0[j])) E0.push_back({i, j});
    for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n; j++)
            for (int k = j + 1; k < n; k++)
                if (lat::nested(V0[i], V0[j]) && lat::nested(V0[i], V0[k]) && lat::nested(V0[j], V0[k]))
                    T0.push_back({i, j, k});
    // spanning tree
    vector<py::Set> adjset(n);
    vector<vector<int>> adjv(n);
    for (auto [x, y] : E0) {
        adjset[x].add(py::sub_hash(V0[y]));
        adjv[x].push_back(y);
        adjset[y].add(py::sub_hash(V0[x]));
        adjv[y].push_back(x);
    }
    vector<int> parent(n, -2);
    parent[0] = -1;
    set<pair<int, int>> tree;
    vector<int> fr{0};
    int reached = 1;
    while (!fr.empty()) {
        vector<int> nw;
        for (int v : fr)
            for (int k : adjset[v].order()) {
                int w = adjv[v][k];
                if (parent[w] == -2) {
                    parent[w] = v;
                    tree.insert({min(v, w), max(v, w)});
                    nw.push_back(w);
                    reached++;
                }
            }
        fr = nw;
    }
    vector<pair<int, int>> nontree;
    for (auto e : E0)
        if (!tree.count(e)) nontree.push_back(e);
    map<pair<int, int>, int> gid;
    for (size_t i = 0; i < nontree.size(); i++) gid[nontree[i]] = i;
    auto edge = [&](int x, int y, pi1::Word& w) {
        auto k = make_pair(min(x, y), max(x, y));
        if (tree.count(k)) return;
        int g = gid[k];
        w.push_back({g, make_pair(x, y) == nontree[g] ? 1 : -1});
    };
    vector<pi1::Word> rels;
    for (auto& t : T0) {
        pi1::Word w;
        edge(t[0], t[1], w);
        edge(t[1], t[2], w);
        edge(t[2], t[0], w);
        rels.push_back(pi1::freereduce(w));
    }
    auto res = pi1::simplify_presentation(nontree.size(), rels);
    printf(
        "down-link of L_1 in X_0: %d group points, %zu edges, %zu triangles; connected: %s; Euler characteristic %ld\n",
        n, E0.size(), T0.size(), TF(reached == n), (long)n - (long)E0.size() + (long)T0.size());
    printf("pi_1: %d generators, %zu relators after Tietze moves; H_1 = Z^%d%s\n", res.ngens, res.rels.size(),
           res.h1_free, res.ngens == 1 && res.rels.empty() ? "  => infinite cyclic" : "");
    cm::check(n == 20 && E0.size() == 40 && T0.size() == 20 && reached == n && res.ngens == 1 && res.rels.empty(),
              "down-link of L_1");
    vector<int> cands;
    for (size_t i = 0; i < nontree.size(); i++) {
        auto r2 = rels;
        r2.push_back({{(int)i, 1}});
        auto s2 = pi1::simplify_presentation(nontree.size(), r2);
        if (!(s2.h1_free == res.h1_free && s2.rels.size() == res.rels.size())) cands.push_back(i);
    }
    printf("non-tree edges whose loop is nontrivial: %zu of %zu\n", cands.size(), nontree.size());
    auto path_to_root = [&](int v) {
        vector<int> p{v};
        while (parent[p.back()] >= 0) p.push_back(parent[p.back()]);
        return p;
    };
    vector<int> cyc;
    for (int i : cands) {
        auto px = path_to_root(nontree[i].first), py = path_to_root(nontree[i].second);
        vector<int> c(px.rbegin(), px.rend());
        c.insert(c.end(), py.begin(), py.end());
        if (cyc.empty() || c.size() < cyc.size()) cyc = c;
    }
    printf("shortest nontrivial loop gamma: %zu vertices (%zu edges)\n", cyc.size(), cyc.size() - 1);
    // group points of gamma
    auto G0 = n5::level0_steps(false);
    lat::KeyMap<int> G0key;
    for (size_t i = 0; i < G0.size(); i++) G0key[lat::key(G0[i])] = i;
    lat::KeySet need;
    for (int v : cyc) need.insert(lat::key(norm(L1 * lat::BW(V0[v], m))));
    lat::KeyMap<LMat> rep;
    rep[lat::key(eye(m))] = eye(m);
    vector<LMat> layer{eye(m)};
    int r = 0;
    auto all_found = [&] {
        for (auto& k : need)
            if (!rep.count(k)) return false;
        return true;
    };
    while (!all_found()) {
        vector<LMat> nw;
        for (auto& g : layer)
            for (auto& x : G0) {
                LMat y = norm(g * x);
                auto k = lat::key(y);
                if (!rep.count(k)) {
                    rep[k] = y;
                    nw.push_back(y);
                }
            }
        layer = nw;
        r++;
    }
    printf("group points of gamma reached within radius %d of [I] (%zu vertices) (%.0fs)\n", r, rep.size(), T.sec());
    vector<LMat> gs;
    for (int v : cyc) gs.push_back(rep[lat::key(norm(L1 * lat::BW(V0[v], m)))]);
    LMat A = norm(word(5, {1, 2, 3, 4}));
    vector<LMat> Apow{eye(m)};
    for (int k = 1; k < 5; k++) Apow.push_back(norm(Apow.back() * A));
    // braid words of the 40 steps
    vector<LMat> gens = braid_gens(5);
    map<int, vector<int>> wordof;
    MatMap<vector<int>> seen;
    seen[eye(m)] = {};
    vector<pair<LMat, vector<int>>> bfr{{eye(m), {}}};
    MatMap<int> G0idx;
    for (size_t i = 0; i < G0.size(); i++) G0idx[G0[i]] = i;
    for (int d = 1; d <= 6 && wordof.size() < 40; d++) {
        vector<pair<LMat, vector<int>>> nw;
        for (auto& [g, w] : bfr)
            for (size_t i = 0; i < gens.size(); i++) {
                LMat y = norm(g * gens[i]);
                if (seen.count(y)) continue;
                auto w2 = w;
                w2.push_back(i);
                seen[y] = w2;
                nw.push_back({y, w2});
                auto it = G0idx.find(y);
                if (it != G0idx.end() && !wordof.count(it->second)) wordof[it->second] = w2;
            }
        bfr = nw;
    }
    cm::check(wordof.size() == 40, "braid words for the 40 steps");
    string Rp;
    LMat prod = eye(m);
    auto sig = [&](int i) {
        int j = i < 4 ? i + 1 : i - 3;
        string s(j - 1, 'a');
        s += i < 4 ? 'B' : 'b';
        s += string(j - 1, 'A');
        return s;
    };
    for (size_t i = 0; i + 1 < gs.size(); i++) {
        LMat d = norm(ninv(gs[i]) * gs[i + 1]);
        auto it = G0key.find(lat::key(d));
        cm::check(it != G0key.end(), "not a level-0 step");
        LMat rr = norm(ninv(G0[it->second]) * d);
        int k = find(Apow.begin(), Apow.end(), rr) - Apow.begin();
        cm::check(k < 5, "step not in x <a>");
        for (int g : wordof[it->second]) Rp += sig(g);
        Rp += string(k, 'a');
        prod = norm(prod * d);
    }
    int kk = find(Apow.begin(), Apow.end(), prod) - Apow.begin();
    cm::check(kk < 5, "closing power");
    kk = (5 - kk) % 5;
    Rp += string(kk, 'a');
    string red;
    for (char c : Rp) {
        char ci = islower(c) ? toupper(c) : tolower(c);
        if (!red.empty() && red.back() == ci)
            red.pop_back();
        else
            red += c;
    }
    printf("product of the steps = a^%d (closing power a^%d)\n", (5 - kk) % 5, kk);
    LMat X = eye(m);
    LMat Ai = norm(word(5, {-4, -3, -2, -1})), B = norm(burau_inv(5, 1)), Bi = norm(burau(5, 1));
    for (char c : red)
        X = X * (c == 'a'   ? word(5, {1, 2, 3, 4})
                 : c == 'A' ? word(5, {-4, -3, -2, -1})
                 : c == 'b' ? burau_inv(5, 1)
                            : burau(5, 1));
    int ks;
    bool sc = f2::is_scalar(X, &ks);
    printf("R' length %zu ; as a matrix (a, b -> beta_5(s1 s2 s3 s4), beta_5(s1)^-1): %s\n", red.size(),
           sc ? cm::fmt("t^%d I", ks).c_str() : "not a scalar");
    vector<string> R16, R5;
    {
        ifstream a("relators_P0_R.txt"), b("relators_F.txt");
        string w;
        while (a >> w) R16.push_back(w);
        while (b >> w) R5.push_back(w);
    }
    printf("R' = %s\n", red.c_str());
    printf("equals R' in relators_P0_R.txt (line 16) and relators_F.txt (line 5): %s\n",
           TF(R16.size() == 16 && R5.size() == 5 && R16[15] == red && R5[4] == red));
    cm::check(sc && red.size() == 57, "R'");
    // the generator data of Proposition 17.2 (region_input.txt, read by region): C, kappa, the 40 steps and the loop gamma
    auto parse = [&](istringstream& ss) {
        LMat A(m, m);
        for (int i = 0; i < m * m; i++) {
            unsigned long long x;
            ss >> x;
            A.e[i] = L2::raw(0, (u128)x);
        }
        return A;
    };
    LMat Cd, cd;
    MatSet G0d;
    vector<LMat> tl;
    {
        ifstream in("region_input.txt");
        string line;
        while (getline(in, line)) {
            for (char& ch : line)
                if (ch == '|') ch = ' ';
            istringstream ss(line);
            string tag;
            ss >> tag;
            if (tag == "C")
                Cd = parse(ss);
            else if (tag == "KAPPA")
                cd = parse(ss);
            else if (tag == "STEP")
                G0d.insert(parse(ss));
            else if (tag == "GAMMA") {
                while (ss >> ws, !ss.eof()) tl.push_back(parse(ss));
            }
        }
    }
    MatSet G0s(G0.begin(), G0.end());
    bool gl = tl.size() == gs.size();
    for (size_t i = 0; gl && i < gs.size(); i++) gl = norm(tl[i]) == norm(gs[i]);
    printf(
        "region_input.txt: C = beta_5(s1 s2 s3 s4): %s ; KAPPA = kappa: %s ; the 40 steps: %s ; the loop gamma (GAMMA, %zu group points): %s\n",
        TF(Cd == A), TF(cd == norm(n5::kappa())), TF(G0d == G0s), tl.size(), TF(gl));
    cm::check(Cd == A && cd == norm(n5::kappa()) && G0d == G0s && gl, "region_input.txt");
}
