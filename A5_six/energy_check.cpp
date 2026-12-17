// (C19) The energy argument (Section 15.3). Appendix A of the dissertation; see README.md.
// energy_check: for each lattice of a lattice file (default n6_reps.txt), its splitting type and energy, the numbers of
// neighbors of smaller and of equal energy, and conditions (a), (b) and (b') (energy_core.h).
//   usage: energy_check [FILE]     (FILE relative to data/)
#include "energy_core.h"
#include "../lib/common.hpp"
int main(int argc, char** argv) {
    cm::chdir_data(argv[0]);
    NN = Nform();
    build_subspaces();
    string fn = argc > 1 ? argv[1] : "n6_reps.txt";
    FILE* f = fopen(fn.c_str(), "r");
    cm::check(f, "missing " + fn);
    int cnt;
    if (fscanf(f, "%d", &cnt) != 1) return 1;
    for (int c = 0; c < cnt; c++) {
        string nm;
        M5 B = readLat(f, &nm);
        Res R = check(hnf(B, detval_u(B)));
        printf("%-8s type ", nm.c_str());
        printType(R.t);
        printf(" E=%d: down %d, horizontal %d; (a) %s, (b) %s, (b') %s\n", R.E, R.ndown, R.nhor, R.a ? "yes" : "NO",
               R.b ? "yes" : "NO", R.bp ? "yes" : "NO");
        fflush(stdout);
    }
    fclose(f);
}
