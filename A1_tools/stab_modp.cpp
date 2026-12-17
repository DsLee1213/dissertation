// (C1) Stabilizers and transporters (Lemma 10.7). Appendix A of the dissertation; see README.md.
// stab_modp: for any prime p (in the conventions of Cooper and Long, lib/fp.hpp): the certified stabilizer stab_H([I]) in
// H_n(p) modulo homotheties.      usage: stab_modp n p
#include "../lib/fp.hpp"
using namespace std;
using namespace fp;
int main(int argc, char** argv) {
    cm::check(argc == 3, "usage: stab_modp n p");
    cm::chdir_data(argv[0]);
    int n = atoi(argv[1]);
    fp::p = atoi(argv[2]);
    int m = n - 1;
    M J = Jsq(m);
    bool ok = true;
    for (int i = 1; i < n; i++) {
        M B = burau_s(n, i);
        if (!eq(mat_mul(mat_mul(conjT(B), J), B), J)) ok = false;
    }
    cm::check(ok, "the Burau matrices are not unitary for the Cooper-Long form");
    printf("n=%d p=%d: the Burau matrices are unitary for the Cooper-Long form J\n", n, p);
    cm::Timer T;
    se::Enum E{p, m};
    auto sols = E.run(eye(m), eye(m), false);
    auto S = stab_H(eye(m));
    printf("stab_H([I]): %zu solutions alpha, %zu elements modulo homotheties (%.0fs)\n", sols.size(), S.size(),
           T.sec());
}
