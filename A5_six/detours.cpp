// (C19) The energy argument (Section 15.3). Appendix A of the dissertation; see README.md.
// detours: (6,2): for the lattice named NAME in n6_reps.txt (the energy-6 vertex where (b) fails), list the horizontal
// neighbors (equal energy) that are incident with no neighbor of smaller energy, with their label dimension and
// splitting type, and test whether each such edge can be replaced by a two-step detour v - w' - w through a horizontal
// neighbor w' of v that has a smaller-energy neighbor in common with v and one in common with w (the second test uses
// the link of w).
//   usage: detours [NAME]     (default E6_96)
#include "energy_core.h"
#include "../lib/common.hpp"
int main(int argc, char** argv) {
    cm::chdir_data(argv[0]);
    NN = Nform();
    build_subspaces();
    string want = argc > 1 ? argv[1] : "E6_96";
    FILE* f = fopen("n6_reps.txt", "r");
    cm::check(f, "missing n6_reps.txt");
    int cnt;
    if (fscanf(f, "%d", &cnt) != 1) return 1;
    M5 B;
    bool got = false;
    for (int c = 0; c < cnt && !got; c++) {
        string nm;
        B = readLat(f, &nm);
        got = nm == want;
    }
    fclose(f);
    cm::check(got, "no lattice named " + want + " in n6_reps.txt");
    M5 v = hnf(B, detval_u(B));
    vector<M5> nb;
    vector<int> En;
    Res R = check(v, &nb, &En);
    int n = nb.size();
    printf("vertex %s: type ", want.c_str());
    printType(R.t);
    printf(" E=%d\n", R.E);
    vector<int> down, hor;
    for (int s = 0; s < n; s++) {
        if (En[s] < R.E)
            down.push_back(s);
        else if (En[s] == R.E)
            hor.push_back(s);
    }
    vector<int> badh;
    for (int h : hor) {
        bool ok = false;
        for (int s : down)
            if (INC[h][s]) {
                ok = true;
                break;
            }
        if (!ok) badh.push_back(h);
    }
    printf("horizontal neighbors %zu, without a common lower neighbor %zu\n", hor.size(), badh.size());
    for (int h : badh) {
        vector<int> th = stype(nb[h]);
        printf("  label %d (dim %d): type ", h, subsDim[h]);
        printType(th);
        // neighbors of w=nb[h] with their energies; locate v in Link(w)
        vector<M5> nbw;
        vector<int> Ew;
        Res Rw = check(nb[h], &nbw, &Ew);
        string kv = keyof(v);
        int vpos = -1;
        for (int s = 0; s < n; s++)
            if (keyof(nbw[s]) == kv) vpos = s;
        // detours: w' = nb[h2], h2 horizontal incident with h and with some down label of v; and (w', w) has a common lower neighbor
        int good = 0;
        for (int h2 : hor) {
            if (h2 == h || !INC[h][h2]) continue;
            bool c1 = false;
            for (int s : down)
                if (INC[h2][s]) {
                    c1 = true;
                    break;
                }
            if (!c1) continue;
            string k2 = keyof(nb[h2]);
            int p2 = -1;
            for (int s = 0; s < n; s++)
                if (keyof(nbw[s]) == k2) p2 = s;
            if (p2 < 0) continue;
            bool c2 = false;
            for (int s = 0; s < n; s++)
                if (Ew[s] < R.E && INC[p2][s]) {
                    c2 = true;
                    break;
                }
            if (c2) good++;
        }
        printf("  v in Link(w) at label %d; two-step detours: %d\n", vpos, good);
        fflush(stdout);
    }
    return 0;
}
