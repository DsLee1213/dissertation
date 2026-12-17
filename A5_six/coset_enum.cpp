// (C18) Proposition 15.1. Appendix A of the dissertation; see README.md.
// coset_enum: Felsch-strategy coset enumeration (Todd–Coxeter) with Holt's coincidence procedure.
// Input: ngens nrels nsub; then nrels relators and nsub subgroup generators, each "len l1 l2 ..." with letters +-(g+1).
// usage: coset_enum input maxcosets [dump]   (dump: print the action of the generators on the cosets)
#include <bits/stdc++.h>
using namespace std;
int NG, NC;
long MAXC;
vector<int> T;
vector<int> P;
int nalive = 0, ncos = 0;
vector<vector<int>> rels, subs;
vector<vector<pair<int, int>>> startWith;  // for each column: (relator, offset) with rel[offset]==column
deque<pair<int, int>> ded;
inline int inv(int x) { return x ^ 1; }
inline int& E(int c, int x) { return T[(size_t)c * NC + x]; }
int rep(int c) {
    int r = c;
    while (P[r] != r) r = P[r];
    while (P[c] != r) {
        int n = P[c];
        P[c] = r;
        c = n;
    }
    return r;
}
vector<int> q;
void merge(int a, int b) {
    a = rep(a);
    b = rep(b);
    if (a == b) return;
    if (a > b) swap(a, b);
    P[b] = a;
    q.push_back(b);
    nalive--;
}
void coincidence(int a, int b) {
    q.clear();
    merge(a, b);
    for (size_t qi = 0; qi < q.size(); qi++) {
        int e = q[qi];
        for (int x = 0; x < NC; x++) {
            int f = E(e, x);
            if (f < 0) continue;
            if (E(f, inv(x)) == e) E(f, inv(x)) = -1;
            int e1 = rep(e), f1 = rep(f);
            if (E(e1, x) >= 0)
                merge(f1, E(e1, x));
            else if (E(f1, inv(x)) >= 0)
                merge(e1, E(f1, inv(x)));
            else {
                E(e1, x) = f1;
                E(f1, inv(x)) = e1;
                ded.push_back({e1, x});
            }
        }
    }
}
int newcoset() {
    if (ncos >= MAXC) {
        fprintf(stderr, "coset limit reached\n");
        exit(2);
    }
    T.resize((size_t)(ncos + 1) * NC, -1);
    P.push_back(ncos);
    nalive++;
    return ncos++;
}
void scan(int c, const vector<int>& r, int off) {
    int L = r.size();
    int f = c, i = 0;
    while (i < L) {
        int x = r[(off + i) % L];
        int n = E(f, x);
        if (n < 0) break;
        f = n;
        i++;
    }
    if (i == L) {
        if (f != c) coincidence(f, c);
        return;
    }
    int b = c, j = L - 1;
    while (j >= i) {
        int x = r[(off + j) % L];
        int n = E(b, inv(x));
        if (n < 0) break;
        b = n;
        j--;
    }
    if (j < i) {
        coincidence(f, b);
        return;
    }
    if (j == i) {
        int x = r[(off + i) % L];
        E(f, x) = b;
        E(b, inv(x)) = f;
        ded.push_back({f, x});
    }
}
void process() {
    while (!ded.empty()) {
        auto [c, x] = ded.front();
        ded.pop_front();
        if (P[c] != c) continue;
        for (auto [ri, off] : startWith[x]) {
            if (P[c] != c) break;
            scan(c, rels[ri], off);
        }
        int d = E(c, x);
        if (d < 0 || P[d] != d) continue;
        for (auto [ri, off] : startWith[inv(x)]) {
            if (P[d] != d) break;
            scan(d, rels[ri], off);
        }
    }
}
int main(int argc, char** argv) {
    FILE* f = fopen(argv[1], "r");
    MAXC = atol(argv[2]);
    int nr, ns;
    if (fscanf(f, "%d %d %d", &NG, &nr, &ns) != 3) return 1;
    NC = 2 * NG;
    auto rd = [&]() {
        int L;
        if (fscanf(f, "%d", &L) != 1) exit(3);
        vector<int> w(L);
        for (int i = 0; i < L; i++) {
            int a;
            if (fscanf(f, "%d", &a) != 1) exit(3);
            w[i] = a > 0 ? 2 * (a - 1) : 2 * (-a - 1) + 1;
        }
        return w;
    };
    for (int i = 0; i < nr; i++) {
        auto w = rd();  // free and cyclic reduction
        vector<int> r;
        for (int x : w) {
            if (!r.empty() && r.back() == inv(x))
                r.pop_back();
            else
                r.push_back(x);
        }
        while (r.size() >= 2 && r.front() == inv(r.back())) {
            r.erase(r.begin());
            r.pop_back();
        }
        if (!r.empty()) rels.push_back(r);
    }
    for (int i = 0; i < ns; i++) subs.push_back(rd());
    fclose(f);
    startWith.assign(NC, {});
    for (int ri = 0; ri < (int)rels.size(); ri++) {
        auto& r = rels[ri];
        for (int o = 0; o < (int)r.size(); o++) startWith[r[o]].push_back({ri, o});
    }
    fprintf(stderr, "%d generators, %zu relators (total length %ld), %zu subgroup generators\n", NG, rels.size(),
            accumulate(rels.begin(), rels.end(), 0L, [](long a, const vector<int>& r) { return a + (long)r.size(); }),
            subs.size());
    newcoset();
    // subgroup generators: fill from coset 0
    for (auto& w : subs) {
        int c = 0;
        for (size_t i = 0; i + 1 < w.size(); i++) {
            int n = E(c, w[i]);
            if (n < 0) {
                n = newcoset();
                E(c, w[i]) = n;
                E(n, inv(w[i])) = c;
                ded.push_back({c, w[i]});
            }
            c = n;
        }
        int x = w.back();
        int n = E(c, x);
        if (n < 0) {
            if (E(0, inv(x)) < 0) {
                E(c, x) = 0;
                E(0, inv(x)) = c;
                ded.push_back({c, x});
            } else
                coincidence(E(0, inv(x)), c);
        } else if (n != 0)
            coincidence(n, 0);
        process();
    }
    // relators at coset 0
    for (int ri = 0; ri < (int)rels.size(); ri++) scan(0, rels[ri], 0);
    process();
    long lastrep = 0;
    int c = 0;
    while (true) {
        while (c < ncos && P[c] != c) c++;
        if (c >= ncos) break;
        int x = 0;
        while (x < NC && E(c, x) >= 0) x++;
        if (x == NC) {
            c++;
            continue;
        }
        int d = newcoset();
        E(c, x) = d;
        E(d, inv(x)) = c;
        ded.push_back({c, x});
        process();
        if (ncos - lastrep >= 200000) {
            lastrep = ncos;
            fprintf(stderr, "defined %d cosets, alive %d\n", ncos, nalive);
        }
    }
    // verification: every relator and every subgroup generator closes
    long bad = 0;
    for (int cc = 0; cc < ncos; cc++) {
        if (P[cc] != cc) continue;
        for (auto& r : rels) {
            int f2 = cc;
            for (int x : r) {
                f2 = E(f2, x);
                if (f2 < 0) {
                    bad++;
                    break;
                }
            }
            if (f2 >= 0 && f2 != cc) bad++;
        }
    }
    for (auto& w : subs) {
        int f2 = 0;
        for (int x : w) f2 = E(f2, x);
        if (f2 != 0) bad++;
    }
    printf("index %d (cosets defined %d); verification failures %ld\n", nalive, ncos, bad);
    if (argc > 3 &&
        string(argv[3]) == "dump") {  // image of coset 0 under each generator, cosets numbered by alive order
        vector<int> num(ncos, -1);
        int k = 0;
        for (int cc = 0; cc < ncos; cc++)
            if (P[cc] == cc) num[cc] = k++;
        for (int g = 0; g < NG; g++) printf("gen %d %d\n", g, num[E(0, 2 * g)]);
    }
    return 0;
}
