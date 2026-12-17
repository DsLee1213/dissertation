// (C19) The energy argument (Section 15.3). Appendix A of the dissertation; see README.md.
// energy_closure: (6,2): the breadth-first search of the proof of Theorem 15.10.  The Hbar-orbits of vertices of energy <= 6
// are those of the 11 representatives of energy <= 6 in n6_reps.txt ([I], L_1(l_1), L_1(l_2), L_1(l_3), L_1(Pi_1), L_1(Pi_2)
// of energy <= 4; L_2(l_1), L_2(l_3), L_2(l_2), E6_96, E6_256 of energy 6), provided every neighbor of energy <= 6 of each
// of them lies in the orbit of one of them.  One neighbor per stabilizer orbit is tested; equivalence by a certified
// transporter (the enumeration of (C1), lib/stabenum.hpp, for p = 2).  Then conditions (a), (b), (b') at the representatives of energy 6.
#include "energy_core.h"
#include "../lib/common.hpp"
#include "../lib/stabenum.hpp"
// the enumeration of (C1) (lib/stabenum.hpp) for p = 2; its matrices are in s = t^(1/2)
static se::PMat to_pmat(const M5& B) {
    se::PMat A(5, vector<se::Poly>(5));
    for (int q = 0; q < 25; q++)
        for (int b = B[q]._Find_first(); b < NB; b = B[q]._Find_next(b)) A[q / 5][q % 5][2 * (b - OFF)] = 1;
    return A;
}
static bool hasTransp(const M5& A, const M5& B) {
    se::Enum E{2, 5};
    return !E.run(to_pmat(A), to_pmat(B), true).empty();
}
// the solutions U of the enumeration for [A] -> [A], as matrices in the lattice basis (the stabilizer is A U A^-1)
static vector<M5> stabElems(const M5& A) {
    se::Enum E{2, 5};
    vector<M5> res;
    for (auto& U : E.run(to_pmat(A), to_pmat(A), false)) {
        M5 V;
        for (int i = 0; i < 5; i++)
            for (int j = 0; j < 5; j++)
                for (auto& kv : U[i][j])
                    if (kv.second % 2) setb(V[i * 5 + j], kv.first / 2);
        res.push_back(V);
    }
    return res;
}
int main(int, char** argv) {
    cm::chdir_data(argv[0]);
    NN = Nform();
    build_subspaces();
    int n = subsMask.size();
    FILE* f = fopen("n6_reps.txt", "r");
    cm::check(f, "missing n6_reps.txt");
    int cnt;
    if (fscanf(f, "%d", &cnt) != 1) return 1;
    vector<M5> reps;
    vector<vector<int>> rt;
    vector<string> names;
    for (int c = 0; c < cnt; c++) {
        string nm;
        M5 B = readLat(f, &nm);
        M5 H = hnf(B, detval_u(B));
        vector<int> t = stype(H);
        if (energy(t) > 6) continue;
        reps.push_back(H);
        rt.push_back(t);
        names.push_back(nm);
    }
    fclose(f);
    printf("representatives of energy <= 6:");
    for (auto& nm : names) printf(" %s", nm.c_str());
    printf("\n");
    int newOrbits = 0;
    for (size_t k = 0; k < reps.size(); k++) {
        M5 v = reps[k];
        int Dv = hdet(v);
        vector<M5> nb(n);
        map<string, int> kidx;
        for (int s = 0; s < n; s++) {
            nb[s] = hnf(mmul(v, BWm[s]), Dv + 5 - subsDim[s]);
            kidx[keyof(nb[s])] = s;
        }
        vector<M5> Us = stabElems(v);
        mt19937 rng(1);
        vector<M5> gens;
        for (int g = 0; g < min((int)Us.size(), 10); g++) gens.push_back(Us[rng() % Us.size()]);
        vector<int> orbl(n, -1);
        vector<int> repl;
        for (int s0 = 0; s0 < n; s0++) {
            if (orbl[s0] >= 0) continue;
            int id = repl.size();
            repl.push_back(s0);
            orbl[s0] = id;
            vector<int> st = {s0};
            while (!st.empty()) {
                int x = st.back();
                st.pop_back();
                for (auto& U : gens) {
                    M5 img = hnf(mmul(v, mmul(U, BWm[x])), Dv + 5 - subsDim[x]);
                    auto it = kidx.find(keyof(img));
                    if (it == kidx.end()) {
                        fprintf(stderr, "bad stabilizer image\n");
                        exit(8);
                    }
                    int y = it->second;
                    if (orbl[y] < 0) {
                        orbl[y] = id;
                        st.push_back(y);
                    }
                }
            }
        }
        map<string, int> tally;
        int tested = 0;
        for (int s : repl) {
            vector<int> t = stype(nb[s]);
            int E = energy(t);
            if (E > 6) continue;
            tested++;
            int found = -1;
            for (size_t j = 0; j < reps.size() && found < 0; j++) {
                if (rt[j] != t) continue;
                if (hasTransp(nb[s], reps[j])) found = j;
            }
            int sz = 0;
            for (int y = 0; y < n; y++)
                if (orbl[y] == orbl[s]) sz++;
            if (found < 0) {
                newOrbits++;
                printf("  NEW ORBIT: neighbor of %s of type ", names[k].c_str());
                printType(t);
                printf("\n");
                tally["new"] += sz;
            } else
                tally[names[found]] += sz;
        }
        printf("%s: |stab| %zu, %zu label orbits, %d of energy <= 6 tested; energy <= 6 neighbors by orbit:",
               names[k].c_str(), Us.size(), repl.size(), tested);
        for (auto& kv : tally) printf(" %s:%d", kv.first.c_str(), kv.second);
        printf("\n");
        fflush(stdout);
    }
    printf("new orbits of energy <= 6: %d\n", newOrbits);
    for (size_t k = 0; k < reps.size(); k++) {
        if (energy(rt[k]) < 6) continue;
        Res R = check(reps[k]);
        printf("%s: type ", names[k].c_str());
        printType(R.t);
        printf(" E=%d (a) %s (b) %s (b') %s\n", R.E, R.a ? "yes" : "NO", R.b ? "yes" : "NO", R.bp ? "yes" : "NO");
    }
    return 0;
}
