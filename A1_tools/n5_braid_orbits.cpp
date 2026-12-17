// (C3) Braid words. Appendix A of the dissertation; see README.md.
// n5_braid_orbits: n = 5: classify Link([I]) and Link(L_1) into the G-orbits of [I], L_1, ..., L_4 by braid-word
// transporters: the orbits Orb_7 of the five vertices under the words of length <= 7, met by the words of length <= 5
// applied to the link vertex (total length 12); for (14.1) and Lemma 14.1.  A failed search proves nothing.
#include "../lib/n5.hpp"
using namespace std;
using namespace f2;
using lat::Sub;
int main(int, char** argv) {
    cm::chdir_data(argv[0]);
    cm::Timer T;
    const int m = 4;
    n5::print_basic_checks();
    vector<LMat> Ls{eye(m)};
    for (int j = 1; j <= 4; j++) Ls.push_back(n5::Lm(j));
    vector<lat::KeySet> orb(5);
    for (int j = 0; j < 5; j++) orb[j].insert(lat::key(Ls[j]));
    vector<LMat> shortw{eye(m)};
    b2::BFS B(5);
    for (int d = 1; d <= 7; d++)
        B.step([&](const LMat& yn) {
            if (d <= 5) shortw.push_back(yn);
            for (int j = 0; j < 5; j++) orb[j].insert(lat::key(yn * Ls[j]));
        });
    printf("Orb_7 sizes: {0: %zu, 1: %zu, 2: %zu, 3: %zu, 4: %zu} (%.0fs)\n", orb[0].size(), orb[1].size(),
           orb[2].size(), orb[3].size(), orb[4].size(), T.sec());
    fflush(stdout);
    for (int c : {0, 1}) {
        vector<pair<string, int>> cnt;  // in order of first occurrence
        auto bump = [&](const string& k) {
            for (auto& x : cnt)
                if (x.first == k) {
                    x.second++;
                    return;
                }
            cnt.push_back({k, 1});
        };
        for (Sub W : lat::subspaces(m)) {
            LMat y = norm(Ls[c] * lat::BW(W, m));
            int hit = -1;
            auto ky = lat::key(y);
            for (int j = 0; j < 5 && hit < 0; j++)
                if (orb[j].count(ky)) hit = j;
            for (size_t s = 0; s < shortw.size() && hit < 0; s++) {
                auto k2 = lat::key(shortw[s] * y);
                for (int j = 0; j < 5 && hit < 0; j++)
                    if (orb[j].count(k2)) hit = j;
            }
            bump(hit < 0 ? "None" : to_string(hit));
        }
        string s = "{";
        for (size_t i = 0; i < cnt.size(); i++) s += (i ? ", " : "") + cnt[i].first + ": " + to_string(cnt[i].second);
        printf("Link(L_%d) -> G-orbits of L_j: %s} (%.0fs)\n", c, s.c_str(), T.sec());
        fflush(stdout);
    }
}
