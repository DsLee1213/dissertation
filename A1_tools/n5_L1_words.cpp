// (C3) Braid words. Appendix A of the dissertation; see README.md.
// n5_L1_words: n = 5: transporters g_v in G with g_v L_1 = v for the 40 level-1 neighbors v of L_1 (Lemma 14.1),
// by braid words of length <= 8 together with the action of stab_H(L_1) = <kappa>.  Writes n5_L1_transporters.txt (pairs:
// index of the label, element); n5_L1_mitm completes the list.
#include "../lib/n5.hpp"
using namespace std;
using namespace f2;
using lat::Sub;
int main(int, char** argv) {
    cm::chdir_data(argv[0]);
    cm::Timer T;
    const int m = 4;
    n5::print_basic_checks();
    n5::level0_steps(true);
    auto subs = lat::subspaces(m);
    auto lvl = n5::link_levels_L1();
    LMat L1 = n5::Lm(1);
    lat::KeyMap<int> targets;
    for (size_t i = 0; i < subs.size(); i++)
        if (lvl[i] == 1) targets[lat::key(norm(L1 * lat::BW(subs[i], m)))] = i;
    LMat kap = norm(n5::kappa());
    vector<LMat> kpow{eye(m)};
    for (int k = 1; k < 4; k++) kpow.push_back(norm(kpow.back() * kap));
    map<int, LMat> gv;  // subspace index -> transporter
    b2::BFS B(5);
    for (int d = 1; d <= 8; d++) {
        B.step([&](const LMat& yn) {
            auto k = lat::key(yn * L1);
            auto it = targets.find(k);
            if (it == targets.end() || gv.count(it->second)) return;
            gv[it->second] = yn;
            for (int j = 1; j < 4; j++) {
                auto it2 = targets.find(lat::key(kpow[j] * yn * L1));
                if (it2 != targets.end() && !gv.count(it2->second)) gv[it2->second] = norm(kpow[j] * yn);
            }
        });
        printf("depth %d: transporters L_1 -> level-1 neighbors of L_1: %zu/40 (%.0fs)\n", d, gv.size(), T.sec());
        fflush(stdout);
        if (gv.size() == 40) break;
    }
    FILE* f = fopen("n5_L1_transporters.txt", "w");
    fprintf(f, "%zu\n", gv.size());
    for (auto& [i, g] : gv) {
        fprintf(f, "%d ", i);
        write_mat(f, g);
    }
    fclose(f);
}
