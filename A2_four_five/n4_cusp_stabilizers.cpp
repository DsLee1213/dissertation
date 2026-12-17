// (C4) Four strands (Chapter 13). Appendix A of the dissertation; see README.md.
// n4_cusp_stabilizers: n = 4, p = 2: the certified stabilizers of the cusp vertices L_1, ..., L_4 (written to
// n4_stab_Lc.txt), their nesting, the heights nu + mu + 1 of L_0, ..., L_4 (Section 11.3) and the link spectra of L_1,
// L_2, L_3 by kind.
#include "n4.hpp"
using namespace std;
using namespace n4;
static int uval(const L2& f) { return f.zero() ? 1000000000 : -f.deg(); }
static int height(const LMat& Lam) {
    LMat coords = inverse(Lam) * bvec();
    int nu = INT_MAX, mu = INT_MAX;
    for (int i = 0; i < 3; i++) nu = min(nu, uval(coords(i, 0)));
    for (int j = 0; j < 3; j++) {
        LMat col(3, 1);
        for (int i = 0; i < 3; i++) col(i, 0) = Lam(i, j);
        mu = min(mu, uval(herm(bvec(), col)));
    }
    return nu + mu + 1;
}
int main(int, char** argv) {
    cm::chdir_data(argv[0]);
    cm::Timer T;
    map<int, vector<LMat>> ST;
    for (int c = 1; c <= 4; c++) {
        ST[c] = se::stab(Lc(c));
        printf("|stab_H(L_%d)| = %zu  (%.0fs)\n", c, ST[c].size(), T.sec());
        fflush(stdout);
    }
    bool nested = true;
    for (int c = 1; c < 4; c++) {
        MatSet nx(ST[c + 1].begin(), ST[c + 1].end());
        for (auto& g : ST[c])
            if (!nx.count(g)) nested = false;
    }
    printf("nested: %s\n", nested ? "True" : "False");
    FILE* f = fopen("n4_stab_Lc.txt", "w");
    fprintf(f, "%zu\n", ST.size());
    for (auto& [c, S] : ST) {
        fprintf(f, "%d %zu\n", c, S.size());
        for (auto& g : S) write_mat(f, g);
    }
    fclose(f);
    vector<int> hts;
    for (int c = 0; c <= 4; c++) hts.push_back(height(Lc(c)));
    printf("heights of L_0..L_4: %s\n", cm::vecstr(hts).c_str());
    for (int c : {1, 2, 3}) {
        auto nb = neighbors(Lc(c));
        lat::KeyMap<int> lab;
        for (size_t i = 0; i < nb.size(); i++) lab[lat::key(nb[i].second)] = i;
        set<int> seen;
        vector<pair<int, int>> orbs;
        for (size_t i = 0; i < nb.size(); i++) {
            if (seen.count(i)) continue;
            set<int> o;
            for (auto& g : ST[c]) o.insert(lab.at(lat::key(g * nb[i].second)));
            for (int x : o) seen.insert(x);
            orbs.push_back({(int)i, (int)o.size()});
        }
        map<int, int> spec;
        vector<pair<pair<string, int>, int>> kinds;
        for (auto [i, sz] : orbs) {
            int hg = height(nb[i].second) - c;
            string kd = hg == -1 ? "down" : hg == 0 ? "hor" : "up";
            int so = se::stab(nb[i].second).size();
            spec[so] += sz;
            bool fnd = false;
            for (auto& k : kinds)
                if (k.first == make_pair(kd, so)) {
                    k.second += sz;
                    fnd = true;
                }
            if (!fnd) kinds.push_back({{kd, so}, sz});
        }
        string ks = "{";
        for (size_t i = 0; i < kinds.size(); i++)
            ks += cm::fmt("%s('%s', %d): %d", i ? ", " : "", kinds[i].first.first.c_str(), kinds[i].first.second,
                          kinds[i].second);
        printf("Link(L_%d): %zu orbits of stab(L_%d); spectrum %s ; (kind, stabilizer order): %s}  (%.0fs)\n", c,
               orbs.size(), c, cm::mapstr(spec).c_str(), ks.c_str(), T.sec());
        fflush(stdout);
    }
}
