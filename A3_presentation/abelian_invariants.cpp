// (C11) Abelian invariants (Proposition 17.3). Appendix A of the dissertation; see README.md.
// abelian_invariants: the abelianization of the preimage of Hbar(1+t) (the kernel of the reduction at t = 1, Hbar ->
// S_5, of index 120) in the group presented by the five relators of Theorem F (relators_F.txt: a^5, (a^-1 b)^4, r, R,
// R') and in the groups obtained by dropping one of them.  The map to S_5 sends a to a 5-cycle and b to a transposition
// (checked on every relator).  Reidemeister-Schreier rewriting over the regular action of S_5 (a spanning tree of the
// coset graph, one Schreier generator per non-tree edge, 121 in all) gives an integer relation matrix (600 rows for
// five relators); its Smith normal form is computed exactly over Z (with overflow checks), which gives the free rank
// and all torsion invariants, and the dimension of the abelianization tensored with F_p for p = 2, 3, 5.
#include "../lib/pi1.hpp"
using namespace std;
typedef array<int, 5> Perm;
static Perm pmul(const Perm& p, const Perm& q) {
    Perm r;
    for (int i = 0; i < 5; i++) r[i] = q[p[i]];
    return r;
}  // p, then q
int main(int, char** argv) {
    cm::chdir_data(argv[0]);
    vector<string> W;
    {
        ifstream in("relators_F.txt");
        string w;
        while (in >> w) W.push_back(w);
    }
    cm::check(W.size() == 5, "relators_F.txt");
    Perm id{0, 1, 2, 3, 4}, tr{1, 0, 2, 3, 4};
    map<char, Perm> ga;
    bool found = false;
    for (Perm a : {Perm{1, 2, 3, 4, 0}, Perm{4, 0, 1, 2, 3}}) {
        Perm ai;
        for (int i = 0; i < 5; i++) ai[a[i]] = i;
        ga = {{'a', a}, {'A', ai}, {'b', tr}, {'B', tr}};
        bool ok = true;
        for (auto& w : W) {
            Perm P = id;
            for (char c : w) P = pmul(P, ga[c]);
            ok &= P == id;
        }
        if (ok) {
            found = true;
            break;
        }
    }
    cm::check(found, "no map to S_5");
    printf("a -> 5-cycle, b -> transposition (0 1): every relator maps to the identity of S_5\n");
    // regular action: cosets = S_5, identity first
    vector<Perm> els{id};
    {
        Perm p = id;
        while (next_permutation(p.begin(), p.end())) els.push_back(p);
    }
    map<Perm, int> pos;
    for (size_t i = 0; i < els.size(); i++) pos[els[i]] = i;
    int N = els.size();
    map<char, vector<int>> act;
    for (char g : {'a', 'b'}) {
        vector<int> f(N), fi(N);
        for (int i = 0; i < N; i++) { f[i] = pos[pmul(els[i], ga[g])]; }
        for (int i = 0; i < N; i++) fi[f[i]] = i;
        act[g] = f;
        act[toupper(g)] = fi;
    }
    // spanning tree and Schreier generators
    vector<int> order{0};
    vector<char> inT(N, 0);
    inT[0] = 1;
    set<pair<int, char>> tree;
    for (size_t q = 0; q < order.size(); q++)
        for (char g : {'a', 'b'}) {
            int d = act[g][order[q]];
            if (!inT[d]) {
                inT[d] = 1;
                order.push_back(d);
                tree.insert({order[q], g});
            }
        }
    map<pair<int, char>, int> idx;
    for (int c = 0; c < N; c++)
        for (char g : {'a', 'b'})
            if (!tree.count({c, g})) {
                int k = idx.size();
                idx[{c, g}] = k;
            }
    int n = idx.size();
    auto rows_for = [&](const vector<string>& rels) {
        vector<vector<int64_t>> rows;
        for (auto& w : rels)
            for (int c = 0; c < N; c++) {
                vector<int64_t> v(n, 0);
                int cur = c;
                for (char ch : w) {
                    char g = tolower(ch);
                    if (ch == g) {
                        auto it = idx.find({cur, g});
                        if (it != idx.end()) v[it->second]++;
                        cur = act[g][cur];
                    } else {
                        int prev = act[ch][cur];
                        auto it = idx.find({prev, g});
                        if (it != idx.end()) v[it->second]--;
                        cur = prev;
                    }
                }
                rows.push_back(v);
            }
        return rows;
    };
    printf("Reidemeister-Schreier: %d cosets, %d Schreier generators\n\n", N, n);
    const char* names[5] = {"a^5", "(Ab)^4", "r", "R", "R'"};
    for (int drop = -1; drop < 5; drop++) {
        vector<string> rs;
        for (int j = 0; j < 5; j++)
            if (j != drop) rs.push_back(W[j]);
        auto rows = rows_for(rs);
        auto d = pi1::smith(rows);
        int free_rank = n - (int)d.size();
        vector<int64_t> tors;
        for (auto x : d)
            if (x != 1) tors.push_back(x);
        auto dimp = [&](int p) {
            int k = free_rank;
            for (auto x : tors) k += x % p == 0;
            return k;
        };
        string prim;
        for (int p : {2, 3, 5}) {
            vector<int64_t> part;
            for (auto x : tors) {
                int64_t q = 1;
                while (x % p == 0) {
                    x /= p;
                    q *= p;
                }
                if (q > 1) part.push_back(q);
            }
            prim += cm::fmt("; %d-part %s", p, part.empty() ? "0" : cm::vecstr(part).c_str());
        }
        int64_t other = 1;
        for (auto x : tors) {
            while (x % 2 == 0) x /= 2;
            while (x % 3 == 0) x /= 3;
            while (x % 5 == 0) x /= 5;
            other *= x;
        }
        printf("%-12s free rank %d; invariant factors %s%s; other primes: %s | dim mod 2: %d, mod 3: %d, mod 5: %d\n",
               drop < 0 ? "all five" : cm::fmt("drop %s", names[drop]).c_str(), free_rank, cm::vecstr(tors).c_str(),
               prim.c_str(), other == 1 ? "none" : to_string(other).c_str(), dimp(2), dimp(3), dimp(5));
        fflush(stdout);
    }
}
