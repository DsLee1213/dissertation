// (C8) Cusp links (Section 17.3). Appendix A of the dissertation; see README.md.
// cusp_links: the three attachment stages showing pi_1(X_{c-1}) = pi_1(X_c) for c >= 2.  The labels of Link(L_c) are
// sorted by the height of the neighbor (40 downward, 20 horizontal, 5 upward; independent of c by Lemma 11.6, checked
// here for c = 2, 3), and the type of a vertex is the u-adic valuation of the determinant of a basis, modulo 4.
//   stage (1): the full subcomplex on the 40 downward vertices (the down-link of L_c) is simply connected;
//   stage (2): for the 12 horizontal neighbors w attached to subspaces of dimension 1 and 3 (type difference +-1), the
//              down-link of the edge {L_c, w} (downward vertices incident with w) is nonempty and connected;
//   stage (3): for the 8 horizontal neighbors w attached to lines (type difference 2), the down-link of {L_c, w} has two
//              vertices, and together with the three horizontal vertices of dimension 1 or 3 incident with w (joined to
//              L_c and to w in stage (2)) the link is connected;
// and every horizontal triangle {L_c, w, z} has exactly one edge whose endpoint types differ by 2.
#include "../lib/n5.hpp"
#include "../lib/pi1.hpp"
using namespace std;
using namespace f2;
using lat::Sub;
static const char* TF(bool x) { return x ? "True" : "False"; }
static int type4(const LMat& Lam) { return ((n5::val_u(det(Lam)) % 4) + 4) % 4; }
static bool connected(const vector<Sub>& V, const function<bool(Sub, Sub)>& adj) {
    if (V.empty()) return false;
    vector<char> seen(V.size(), 0);
    seen[0] = 1;
    vector<size_t> st{0};
    size_t k = 1;
    while (!st.empty()) {
        size_t a = st.back();
        st.pop_back();
        for (size_t b = 0; b < V.size(); b++)
            if (!seen[b] && adj(V[a], V[b])) {
                seen[b] = 1;
                st.push_back(b);
                k++;
            }
    }
    return k == V.size();
}
static int components(const vector<Sub>& V) {
    vector<int> c(V.size(), -1);
    int nc = 0;
    for (size_t s = 0; s < V.size(); s++)
        if (c[s] < 0) {
            c[s] = nc;
            vector<size_t> st{s};
            while (!st.empty()) {
                size_t a = st.back();
                st.pop_back();
                for (size_t b = 0; b < V.size(); b++)
                    if (c[b] < 0 && lat::nested(V[a], V[b]) && V[a] != V[b]) {
                        c[b] = nc;
                        st.push_back(b);
                    }
            }
            nc++;
        }
    return nc;
}
// pi_1 of the full subcomplex of the flag complex on V: spanning tree, one relator per triangle, Tietze simplification
static void pi1_full(const vector<Sub>& V, const char* label) {
    int n = V.size();
    vector<pair<int, int>> E;
    map<pair<int, int>, int> eid;
    for (int a = 0; a < n; a++)
        for (int b = 0; b < n; b++)
            if (lat::psubset(V[a], V[b])) {
                eid[{a, b}] = E.size();
                E.push_back({a, b});
            }
    vector<array<int, 3>> T;
    for (int a = 0; a < n; a++)
        for (int b = 0; b < n; b++)
            for (int c = 0; c < n; c++)
                if (lat::psubset(V[a], V[b]) && lat::psubset(V[b], V[c])) T.push_back({a, b, c});
    vector<vector<pair<int, int>>> adj(n);
    for (size_t i = 0; i < E.size(); i++) {
        adj[E[i].first].push_back({E[i].second, i});
        adj[E[i].second].push_back({E[i].first, i});
    }
    vector<char> seen(n, 0), tree(E.size(), 0);
    seen[0] = 1;
    vector<int> fr{0};
    int reached = 1;
    while (!fr.empty()) {
        vector<int> nw;
        for (int a : fr)
            for (auto [b, i] : adj[a])
                if (!seen[b]) {
                    seen[b] = 1;
                    tree[i] = 1;
                    nw.push_back(b);
                    reached++;
                }
        fr = nw;
    }
    vector<int> g(E.size(), -1);
    int ng = 0;
    for (size_t i = 0; i < E.size(); i++)
        if (!tree[i]) g[i] = ng++;
    vector<pi1::Word> rels;
    for (auto& t : T) {
        pi1::Word w;
        int e[3] = {eid[{t[0], t[1]}], eid[{t[1], t[2]}], eid[{t[0], t[2]}]}, sg[3] = {1, 1, -1};
        for (int j = 0; j < 3; j++)
            if (g[e[j]] >= 0) w.push_back({g[e[j]], sg[j]});
        rels.push_back(w);
    }
    auto res = pi1::simplify_presentation(ng, rels);
    bool sc = reached == n && res.ngens == 0;
    printf(
        "   %s: %d vertices, %zu edges, %zu triangles (chi = %ld); connected: %s; generators after Tietze simplification: %d%s\n",
        label, n, E.size(), T.size(), (long)n - (long)E.size() + (long)T.size(), TF(reached == n), res.ngens,
        sc ? "  => simply connected" : "");
    cm::check(sc, "stage (1)");
}
int main(int, char** argv) {
    cm::chdir_data(argv[0]);
    auto rel = [&](int c, Sub s) { return n5::height(n5::Lm(c) * lat::BW(s, 4)) - n5::height(n5::Lm(c)); };
    const int c = 2;
    vector<Sub> D, H, U;
    bool same = true, types = true;
    for (Sub s : n5::subs()) {
        int d = rel(c, s);
        same &= d == rel(3, s);
        (d < 0 ? D : d == 0 ? H : U).push_back(s);
        types &= ((type4(n5::Lm(c) * lat::BW(s, 4)) - type4(n5::Lm(c)) + lat::dim(s)) % 4 + 4) % 4 == 0;
    }
    int hd[4] = {0, 0, 0, 0};
    for (Sub w : H) hd[lat::dim(w)]++;
    printf(
        "labels of Link(L_c): %zu downward, %zu horizontal (%d points, %d lines, %d planes), %zu upward; the same for c = 2, 3: %s\n",
        D.size(), H.size(), hd[1], hd[2], hd[3], U.size(), TF(same));
    printf("type of the neighbor attached to a subspace of dimension d = type of L_c - d (mod 4): %s\n", TF(types));
    cm::check(D.size() == 40 && H.size() == 20 && U.size() == 5 && hd[1] == 6 && hd[2] == 8 && hd[3] == 6 && same &&
                  types,
              "labels");

    printf("\nstage (1): the level-c vertices with the cones over their down-links\n");
    pi1_full(D, "down-link of L_c (full subcomplex on the 40 downward vertices)");

    printf("\nstage (2): horizontal edges {L_c, w} with w a point or a plane (type difference +-1)\n");
    int n2 = 0, ok2 = 0;
    map<pair<int, int>, int> st2;
    for (Sub w : H)
        if (lat::dim(w) != 2) {
            vector<Sub> S;
            for (Sub s : D)
                if (lat::nested(s, w)) S.push_back(s);
            bool ok = connected(S, [](Sub a, Sub b) { return a != b && lat::nested(a, b); });
            n2++;
            ok2 += ok;
            st2[{lat::dim(w), (int)S.size()}]++;
        }
    for (auto& [k, v] : st2)
        printf("   %d edges with w of dimension %d: down-link of %d vertices\n", v, k.first, k.second);
    printf("   %d edges, down-link nonempty and connected for all: %s\n", n2, TF(ok2 == n2));
    cm::check(n2 == 12 && ok2 == n2, "stage (2)");

    printf("\nstage (3): horizontal edges {L_c, w} with w a line (type difference 2)\n");
    int n3 = 0, ok3 = 0;
    for (Sub w : H)
        if (lat::dim(w) == 2) {
            vector<Sub> Dw, X;
            for (Sub s : D)
                if (lat::nested(s, w)) Dw.push_back(s);
            for (Sub x : H)
                if (x != w && lat::dim(x) != 2 && lat::nested(x, w)) X.push_back(x);
            vector<Sub> V = Dw;
            V.insert(V.end(), X.begin(), X.end());
            set<Sub> Xs(X.begin(), X.end());
            // edges of the link used: a horizontal x and a downward z incident with each other (the triangles {L_c,x,z}, {w,x,z} come from stage (2))
            bool ok = connected(V, [&](Sub a, Sub b) { return (Xs.count(a) != Xs.count(b)) && lat::nested(a, b); });
            printf(
                "   w = %-26s down-link: %zu vertices in %d components; with the %zu horizontal vertices incident with w: connected %s\n",
                lat::substr_(w).c_str(), Dw.size(), components(Dw), X.size(), TF(ok));
            n3++;
            ok3 += ok && Dw.size() == 2 && X.size() == 3;
        }
    printf("   %d edges, link connected after stage (2) for all: %s\n", n3, TF(ok3 == n3));
    cm::check(n3 == 8 && ok3 == n3, "stage (3)");

    int ntri = 0, good = 0;
    for (Sub w : H)
        for (Sub z : H)
            if (lat::psubset(w, z)) {
                ntri++;
                int dw = lat::dim(w), dz = lat::dim(z);
                int k = (dw % 4 == 2) + (dz % 4 == 2) + ((dz - dw) % 4 == 2);
                good += k == 1;
            }
    printf("\nhorizontal triangles {L_c, w, z}: %d, each with exactly one edge of type difference 2: %s\n", ntri,
           TF(good == ntri));
    cm::check(good == ntri, "triangles");
    printf("pi_1(X_{c-1}) -> pi_1(X_c) is an isomorphism for every c >= 2: all checks passed\n");
}
