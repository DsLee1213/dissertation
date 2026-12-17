// (C19) The energy argument (Section 15.3). Appendix A of the dissertation; see README.md.
// admissible_M: (6,2): conditions (a) and (b) over all admissible local models (a, M) of a given splitting type a
// (a_1 >= ... >= a_5, sum -5).  Admissible means M in GL_5(F_2) with M_ij = 0 if a_i + a_j >= 0 and M_ij = M_ji if
// a_i + a_j = -1 (Lemma 15.4(i); see local_core.h).  M is taken up to the action M -> A^T M C of the
// automorphisms of O(a_1) + ... + O(a_5), where (A, C) are their values at infinity and at 0: entries (i,j) allowed when
// a_i >= a_j, equal in A and C when a_i = a_j, independent when a_i > a_j.  For each orbit: the energies of the 372
// neighbors from the local model, and conditions (a), (b).  usage: admissible_M a1 a2 a3 a4 a5 | admissible_M all R [Emin]
#include "local_core.h"
#include "../lib/common.hpp"
static int run(const vector<int>& a) {
    int sum = 0;
    for (int x : a) sum += x;
    if (sum != -5) {
        fprintf(stderr, "sum must be -5\n");
        return 1;
    }
    MOrbits O = admissible_orbits(a);
    int Ev = energy(a), n = subsMask.size(), nfa = 0, nfb = 0;
    for (uint32_t q : O.reps) {
        if (Ev <= 4) break;
        int M[5][5];
        mask_to_mat(q, M);
        vector<int> En(n);
        for (int s = 0; s < n; s++) En[s] = energy(predict(a, M, subsBasis[s]));
        LinkCheck c = link_conditions(En, Ev);
        nfa += !c.a;
        nfb += !c.b;
        if (!c.a || !c.b)
            printf("  orbit of M = %07x: %d lower, %d equal neighbors; (a) %s, (b) %s\n", q, c.ndown, c.nhor,
                   c.a ? "yes" : "NO", c.b ? "yes" : "NO");
    }
    printf("a=(%d,%d,%d,%d,%d) E=%d: %zu admissible M, %zu orbits; failures (a) %d, (b) %d\n", a[0], a[1], a[2], a[3],
           a[4], Ev, O.nadmissible, O.reps.size(), nfa, nfb);
    fflush(stdout);
    return 0;
}
int main(int argc, char** argv) {
    cm::check(argc == 6 || (argc >= 3 && string(argv[1]) == "all"),
              "usage: admissible_M a1 a2 a3 a4 a5 | admissible_M all R [Emin]");
    NN = Nform();
    build_subspaces();
    if (string(argv[1]) == "all") {  // all a_1 >= ... >= a_5 with sum -5, a_1 - a_5 <= R and energy >= Emin
        int R = atoi(argv[2]), Emin = argc > 3 ? atoi(argv[3]) : 6;
        for (int a1 = -1; a1 <= R; a1++)
            for (int a2 = a1 - R; a2 <= a1; a2++)
                for (int a3 = a1 - R; a3 <= a2; a3++)
                    for (int a4 = a1 - R; a4 <= a3; a4++) {
                        int a5 = -5 - a1 - a2 - a3 - a4;
                        if (a5 > a4 || a1 - a5 > R) continue;
                        vector<int> a = {a1, a2, a3, a4, a5};
                        if (energy(a) >= Emin) run(a);
                    }
        return 0;
    }
    vector<int> a(5);
    for (int i = 0; i < 5; i++) a[i] = atoi(argv[1 + i]);
    return run(a);
}
