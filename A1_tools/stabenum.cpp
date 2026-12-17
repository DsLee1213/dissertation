// (C1) Stabilizers and transporters (Lemma 10.7). Appendix A of the dissertation; see README.md.
// stabenum: command-line front end of the enumeration of Lemma 10.7 (lib/stabenum.hpp), for every prime p.
//   usage: stabenum [-1] [-c] < input      -1: stop at the first solution,  -c: print only the number of solutions
//   input: p m, then Lam1 and Lam2 as m*m entries "k e1 c1 ... ek ck" (exponents in s, t = s^2, coefficients mod p)
//   output: one line per solution U, m*m entries in the same format; the number of solutions is printed on stderr.
#include "../lib/stabenum.hpp"
using namespace std;
int main(int argc, char** argv) {
    bool first = false, countonly = false;
    for (int a = 1; a < argc; a++) {
        if (!strcmp(argv[a], "-1"))
            first = true;
        else if (!strcmp(argv[a], "-c"))
            countonly = true;
    }
    int p, m;
    if (scanf("%d %d", &p, &m) != 2) return 1;
    se::Enum E{p, m};
    auto readMat = [&]() {
        se::PMat A(m, vector<se::Poly>(m));
        for (int i = 0; i < m; i++)
            for (int j = 0; j < m; j++) {
                int k;
                if (scanf("%d", &k) != 1) exit(1);
                for (int q = 0; q < k; q++) {
                    int e, c;
                    if (scanf("%d %d", &e, &c) != 2) exit(1);
                    c %= p;
                    if (c < 0) c += p;
                    if (c) A[i][j][e] = c;
                }
            }
        return A;
    };
    se::PMat L1 = readMat(), L2 = readMat();
    auto sols = E.run(L1, L2, first);
    if (!countonly)
        for (auto& U : sols) {
            for (int i = 0; i < m; i++)
                for (int j = 0; j < m; j++) {
                    printf("%d", (int)U[i][j].size());
                    for (auto& kv : U[i][j]) printf(" %d %d", kv.first, kv.second);
                    printf("  ");
                }
            printf("\n");
        }
    fprintf(stderr, "solutions: %zu\n", sols.size());
    return 0;
}
