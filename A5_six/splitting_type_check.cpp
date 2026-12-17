// (C19) The energy argument (Section 15.3). Appendix A of the dissertation; see README.md.
// splitting_type_check: the splitting type of a vertex is computed by two independent implementations, n6::splitting_type
// in lib/n6.hpp (used by n6_sectors; Laurent polynomials f2::L2, a fixed window of exponents) and stype in energy_core.h
// (used by energy_check, energy_closure and detours; bitset polynomials, a window enlarged until the result is
// consistent).  Both find a_1 >= ... >= a_5 from d(k) = dim{y : deg_t y <= k, val_t(J y) >= 0}, J = B^* N B.  For every
// representative in n6_reps.txt and each of its 372 neighbors this program compares
//   (i)  the two types of the same lattice (the neighbor L W of lib/lattice.hpp, converted entry by entry), and
//   (ii) the multisets of the types of the 372 neighbors, each built by its own code (L * BW(W) for lib/n6.hpp; the
//        Hermite normal forms of energy_core.h).
#include "energy_core.h"
#include "../lib/n6.hpp"
static M5 to_m5(const f2::LMat& A) {
    M5 B;
    for (int i = 0; i < 5; i++)
        for (int j = 0; j < 5; j++)
            for (int e : A(i, j).exps()) setb(B[i * 5 + j], e);
    return B;
}
static f2::LMat to_lmat(const M5& B) {
    f2::LMat A(5, 5);
    for (int q = 0; q < 25; q++)
        for (int b = B[q]._Find_first(); b < NB; b = B[q]._Find_next(b)) A(q / 5, q % 5) += f2::L2::mono(b - OFF);
    return A;
}
static string tstr(const vector<int>& a) {
    string s = "(";
    for (size_t i = 0; i < a.size(); i++) s += (i ? "," : "") + to_string(a[i]);
    return s + ")";
}
int main(int, char** argv) {
    cm::chdir_data(argv[0]);
    cm::Timer T;
    NN = Nform();
    build_subspaces();
    FILE* f = fopen("n6_reps.txt", "r");
    cm::check(f, "missing n6_reps.txt");
    int cnt;
    if (fscanf(f, "%d", &cnt) != 1) return 1;
    long same = 0, total = 0, spec_same = 0;
    for (int c = 0; c < cnt; c++) {
        string nm;
        M5 B = readLat(f, &nm);
        M5 v = hnf(B, detval_u(B));
        f2::LMat L = to_lmat(B);
        // (i) the lattice itself and its neighbors L W, one lattice at a time
        int agree = (n6::splitting_type(L) == stype(v));
        total++;
        map<vector<int>, int> specA, specB;
        for (lat::Sub W : n6::subs()) {
            f2::LMat N = L * lat::BW(W, 5);
            vector<int> ta = n6::splitting_type(N);
            M5 Nm = to_m5(N);
            vector<int> tb = stype(hnf(Nm, detval_u(Nm)));
            agree += (ta == tb);
            total++;
            specA[ta]++;
            if (ta != tb)
                printf("  %s: neighbor %s: lib %s, energy_core %s\n", nm.c_str(), lat::substr_(W).c_str(),
                       tstr(ta).c_str(), tstr(tb).c_str());
        }
        // (ii) the neighbors as built by energy_core.h
        int Dv = hdet(v), n = subsMask.size();
        for (int s = 0; s < n; s++) specB[stype(hnf(mmul(v, BWm[s]), Dv + 5 - subsDim[s]))]++;
        bool sp = specA == specB;
        spec_same += sp;
        same += agree;
        printf("%-8s type %s: %d of 373 types agree; neighbor spectra agree: %s\n", nm.c_str(), tstr(stype(v)).c_str(),
               agree, sp ? "True" : "False");
        fflush(stdout);
    }
    fclose(f);
    printf("splitting types compared: %ld, agreeing %ld; neighbor spectra agreeing: %ld of %d (%.0fs)\n", total, same,
           spec_same, cnt, T.sec());
    cm::check(same == total && spec_same == cnt, "the two implementations disagree");
}
