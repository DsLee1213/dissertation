// (C3) Braid words. Appendix A of the dissertation; see README.md.
// n5_L1_mitm: n = 5: the transporters missing from n5_L1_transporters.txt by meet-in-the-middle: v = s^-1 g L_1 with braid
// words |s| <= 5 and |g| <= 7.  Every transporter is checked (g L_1 = v); rewrites n5_L1_transporters.txt.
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
    map<int, LMat> gv;
    {
        ifstream in("n5_L1_transporters.txt");
        cm::check((bool)in, "missing n5_L1_transporters.txt (run n5_L1_words first)");
        size_t k;
        in >> k;
        for (size_t q = 0; q < k; q++) {
            int i;
            in >> i;
            gv[i] = read_mat(in);
        }
    }
    vector<int> missing;
    for (size_t i = 0; i < subs.size(); i++)
        if (lvl[i] == 1 && !gv.count(i)) missing.push_back(i);
    printf("missing: %zu\n", missing.size());
    lat::KeyMap<LMat> orb;
    orb[lat::key(L1)] = eye(m);
    vector<LMat> shortw{eye(m)};
    b2::BFS B(5);
    for (int d = 1; d <= 7; d++)
        B.step([&](const LMat& yn) {
            auto k = lat::key(yn * L1);
            if (!orb.count(k)) orb[k] = yn;
            if (d <= 5) shortw.push_back(yn);
        });
    printf("Orb_7(L_1): %zu (%.0fs)\n", orb.size(), T.sec());
    fflush(stdout);
    for (int i : missing) {
        LMat v = norm(L1 * lat::BW(subs[i], m));
        auto kv = lat::key(v);
        for (auto& s : shortw) {
            auto it = orb.find(lat::key(s * v));
            if (it == orb.end()) continue;
            LMat g = norm(ninv(s) * it->second);
            cm::check(lat::key(g * L1) == kv, "transporter check");
            gv[i] = g;
            break;
        }
    }
    printf("transporters now: %zu/40 (%.0fs)\n", gv.size(), T.sec());
    FILE* f = fopen("n5_L1_transporters.txt", "w");
    fprintf(f, "%zu\n", gv.size());
    for (auto& [i, g] : gv) {
        fprintf(f, "%d ", i);
        write_mat(f, g);
    }
    fclose(f);
}
