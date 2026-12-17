// (C4) Four strands (Chapter 13). Appendix A of the dissertation; see README.md.
// n4_braid_words: n = 4, p = 2: breadth-first search over braid words (without immediate cancellations) up to length D
// (default 7); transporters carrying the base vertices [I], L_1, ..., L_4 to the neighbors of [I], L_1, L_2, L_3.
// A failed search proves nothing.      usage: n4_braid_words [D]
#include "n4.hpp"
using namespace std;
using namespace n4;
int main(int argc, char** argv) {
    cm::chdir_data(argv[0]);
    int D = argc > 1 ? atoi(argv[1]) : 7;
    cm::Timer T;
    vector<LMat> base;
    for (int j = 0; j <= 4; j++) base.push_back(Lc(j));
    vector<lat::KeySet> orb(5);
    for (int j = 0; j <= 4; j++) orb[j].insert(lat::key(base[j]));
    unordered_set<string> seen{b2::pack(eye(3))};
    vector<pair<LMat, string>> fr{{eye(3), ""}};
    vector<LMat> G;
    for (auto& x : NAMES) G.push_back(gen(x));
    for (int d = 1; d <= D; d++) {
        vector<pair<LMat, string>> nf;
        for (auto& [Mx, last] : fr)
            for (int g = 0; g < 6; g++) {
                const string& x = NAMES[g];
                if (!last.empty() && last[1] == x[1] && last[0] != x[0]) continue;  // no immediate cancellation
                LMat M2 = norm(Mx * G[g]);
                if (!seen.insert(b2::pack(M2)).second) continue;
                nf.push_back({M2, x});
                for (int j = 0; j <= 4; j++) orb[j].insert(lat::key(M2 * base[j]));
            }
        fr.swap(nf);
        printf("depth %d: %zu group elements, orbit sizes {0: %zu, 1: %zu, 2: %zu, 3: %zu, 4: %zu} (%.0fs)\n", d,
               seen.size(), orb[0].size(), orb[1].size(), orb[2].size(), orb[3].size(), orb[4].size(), T.sec());
        fflush(stdout);
    }
    for (int c = 0; c < 4; c++) {
        vector<pair<string, int>> cnt;
        auto bump = [&](const string& k) {
            for (auto& x : cnt)
                if (x.first == k) {
                    x.second++;
                    return;
                }
            cnt.push_back({k, 1});
        };
        for (auto& [W, A] : neighbors(Lc(c))) {
            auto k = lat::key(A);
            vector<int> hits;
            for (int j = 0; j <= 4; j++)
                if (orb[j].count(k)) hits.push_back(j);
            string s = "(";
            for (size_t i = 0; i < hits.size(); i++) s += (i ? ", " : "") + to_string(hits[i]);
            s += hits.size() == 1 ? ",)" : ")";
            bump(s);
        }
        string s = "{";
        for (size_t i = 0; i < cnt.size(); i++) s += (i ? ", " : "") + cnt[i].first + ": " + to_string(cnt[i].second);
        printf("Link(L_%d): classification by G-orbits of L_j found by words: %s}\n", c, s.c_str());
    }
}
