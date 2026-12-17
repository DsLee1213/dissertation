// (C1) Stabilizers and transporters (Lemma 10.7). Appendix A of the dissertation; see README.md.
// stab_mod2: modulo 2, general n: the certified stabilizers stab_H(L) for L = [I] and for the neighbors L_W of [I]
// (W a subspace of F_2^m, m = n-1, one per orbit of the Coxeter element), and the t = 1 certificate: an element of H
// whose value at t = 1 is not in the image of S_n cannot lie in the braid image, even up to homotheties.
//   usage: stab_mod2 n I        stabilizer of [I]
//          stab_mod2 n 1,2,3    stabilizers of the neighbors L_W with dim W in the list
#include "../lib/braid2.hpp"
using namespace std;
using namespace f2;
int main(int argc, char** argv) {
    cm::chdir_data(argv[0]);
    int n = atoi(argv[1]), m = n - 1;
    string which = argc > 2 ? argv[2] : "I";
    auto Sn = b2::sn_image(n);
    printf("n = %d: |image of S_n at t = 1| = %zu\n", n, Sn.size());
    fflush(stdout);
    auto outside = [&](const vector<LMat>& S) {
        int c = 0;
        for (auto& h : S)
            if (!Sn.count(b2::at_one(h))) c++;
        return c;
    };
    if (which == "I") {
        auto S = se::stab(eye(m));
        printf("stab_H([I]): order %zu ; elements whose value at t = 1 lies outside the image of S_n: %d\n", S.size(),
               outside(S));
        return 0;
    }
    vector<int> dims;
    {
        stringstream ss(which);
        string tok;
        while (getline(ss, tok, ',')) dims.push_back(stoi(tok));
    }
    auto reps = b2::orbit_reps(lat::subspaces(m), b2::coxeter(n));
    printf("%zu representatives of the <C>-orbits on Link([I]); dimensions tested: %s\n", reps.size(),
           cm::vecstr(dims).c_str());
    fflush(stdout);
    cm::Timer T;
    int total = 0;
    for (auto& [W, osz] : reps) {
        int d = lat::dim(W);
        if (find(dims.begin(), dims.end(), d) == dims.end()) continue;
        auto S = se::stab(lat::BW(W, m));
        int bad = outside(S);
        total += bad;
        printf(
            "   W dim %d: |stab_H(L_W)| = %zu ; elements whose value at t = 1 lies outside the image of S_n: %d  (%.0fs)\n",
            d, S.size(), bad, T.sec());
        fflush(stdout);
        if (bad)
            for (auto& h : S)
                if (!Sn.count(b2::at_one(h))) {
                    printf("      element outside the braid image: h = %s\n", matstr(h).c_str());
                    break;
                }
    }
    printf("stabilizer elements outside the braid image (certified by their value at t = 1): %d\n", total);
}
