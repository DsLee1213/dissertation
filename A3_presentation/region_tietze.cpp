// (C10) Propositions 17.2 and 17.3. Appendix A of the dissertation; see README.md.
// region_tietze: Tietze elimination for the large sparse presentations written by region_pi1.  For LMAX = 1, 2, ..., a
// generator occurring exactly once in a relator of length at most LMAX is eliminated (preferring the generator with the
// fewest occurrences), until no such relator is left.  Writes the residual presentation in the same format.
//   usage: region_tietze IN OUT [LMAX]     (default LMAX = 20; paths relative to data/)
#include "../lib/common.hpp"
using namespace std;
typedef vector<int> W;  // letters: +(g+1) or -(g+1)
static void freered(W& w) {
    W o;
    o.reserve(w.size());
    for (int x : w) {
        if (!o.empty() && o.back() == -x)
            o.pop_back();
        else
            o.push_back(x);
    }
    size_t a = 0, b = o.size();
    while (b - a >= 2 && o[a] == -o[b - 1]) {
        a++;
        b--;
    }
    w.assign(o.begin() + a, o.begin() + b);
}
int main(int argc, char** argv) {
    cm::chdir_data(argv[0]);
    cm::check(argc >= 3, "usage: region_tietze IN OUT [LMAX]");
    string in = argv[1], out = argv[2];
    int LMAXF = argc > 3 ? atoi(argv[3]) : 20;
    FILE* f = fopen(in.c_str(), "r");
    cm::check(f, "missing " + in);
    int ng;
    size_t nr;
    if (fscanf(f, "%d %zu", &ng, &nr) != 2) return 1;
    vector<W> R(nr);
    for (size_t i = 0; i < nr; i++) {
        size_t L;
        if (fscanf(f, "%zu", &L) != 1) return 1;
        R[i].resize(L);
        for (size_t k = 0; k < L; k++)
            if (fscanf(f, "%d", &R[i][k]) != 1) return 1;
        freered(R[i]);
    }
    vector<vector<int>> occ(ng);
    vector<char> dead(nr, 0), gone(ng, 0);
    for (size_t i = 0; i < nr; i++)
        for (int x : R[i]) occ[abs(x) - 1].push_back(i);
    auto cleanocc = [&](int g) {
        auto& v = occ[g];
        sort(v.begin(), v.end());
        v.erase(unique(v.begin(), v.end()), v.end());
        vector<int> o;
        for (int r : v)
            if (!dead[r]) {
                bool has = false;
                for (int x : R[r])
                    if (abs(x) - 1 == g) {
                        has = true;
                        break;
                    }
                if (has) o.push_back(r);
            }
        v.swap(o);
    };
    size_t elim = 0;
    for (int LMAX = 1; LMAX <= LMAXF; LMAX++) {
        bool progress = true;
        while (progress) {
            progress = false;
            // candidate relators of length <= LMAX
            vector<int> cand;
            for (size_t i = 0; i < R.size(); i++)
                if (!dead[i] && R[i].size() <= (size_t)LMAX) cand.push_back(i);
            sort(cand.begin(), cand.end(), [&](int a, int b) { return R[a].size() < R[b].size(); });
            for (int ri : cand) {
                if (dead[ri]) continue;
                W& w = R[ri];
                freered(w);
                if (w.empty()) {
                    dead[ri] = 1;
                    continue;
                }
                if (w.size() > (size_t)LMAX) continue;
                // generators occurring exactly once
                map<int, int> cnt;
                for (int x : w) cnt[abs(x) - 1]++;
                int best = -1;
                size_t bo = SIZE_MAX;
                for (auto& [g, c] : cnt)
                    if (c == 1) {
                        cleanocc(g);
                        if (occ[g].size() < bo) {
                            bo = occ[g].size();
                            best = g;
                        }
                    }
                if (best < 0) continue;
                int g = best;
                size_t pos = 0;
                while (abs(w[pos]) - 1 != g) pos++;
                int s = w[pos] > 0 ? 1 : -1;
                W rest;
                for (size_t k = 1; k < w.size(); k++) rest.push_back(w[(pos + k) % w.size()]);
                W inv;
                for (int k = (int)rest.size() - 1; k >= 0; k--) inv.push_back(-rest[k]);  // x^{-1}
                W rep = (s == 1) ? inv : rest;  // g = x^{-1} if s=1, g = x if s=-1
                W repi;
                for (int k = (int)rep.size() - 1; k >= 0; k--) repi.push_back(-rep[k]);
                dead[ri] = 1;
                gone[g] = 1;
                elim++;
                for (int r : occ[g]) {
                    if (dead[r]) continue;
                    W nw;
                    nw.reserve(R[r].size() + rep.size());
                    for (int x : R[r]) {
                        if (abs(x) - 1 == g) {
                            const W& t = (x > 0) ? rep : repi;
                            nw.insert(nw.end(), t.begin(), t.end());
                        } else
                            nw.push_back(x);
                    }
                    freered(nw);
                    R[r].swap(nw);
                    for (int x : R[r]) occ[abs(x) - 1].push_back(r);
                    if (R[r].empty()) dead[r] = 1;
                }
                occ[g].clear();
                progress = true;
            }
        }
    }
    vector<int> ren(ng, -1);
    int na = 0;
    for (int g = 0; g < ng; g++)
        if (!gone[g]) ren[g] = na++;
    size_t nl = 0;
    for (size_t i = 0; i < R.size(); i++)
        if (!dead[i] && !R[i].empty()) nl++;
    FILE* o = fopen(out.c_str(), "w");
    fprintf(o, "%d %zu\n", na, nl);
    for (size_t i = 0; i < R.size(); i++)
        if (!dead[i] && !R[i].empty()) {
            fprintf(o, "%zu", R[i].size());
            for (int x : R[i]) {
                int g = abs(x) - 1;
                fprintf(o, " %d", x > 0 ? ren[g] + 1 : -(ren[g] + 1));
            }
            fprintf(o, "\n");
        }
    fclose(o);
    printf("region_tietze: eliminated %zu generators; residual %d generators, %zu relators\n", elim, na, nl);
}
