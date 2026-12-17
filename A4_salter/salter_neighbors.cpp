// (C15) The extension criterion. Appendix A of the dissertation; see README.md.
// salter_neighbors: Salter's criterion (salter.hpp) applied to the elements h of the stabilizers of the neighbors of
// [I] in H_n(p): (a) no scalar multiple has h(1) in S_n; (b) some multiple is in A+ but no +-t^k multiple extends to
// Gamma_{n,p}; (c) some multiple extends.  The text does not use this classification.
//   usage: salter_neighbors n p [seconds]   (time budget, default 250 s; neighbors are processed in order until it is
//     spent)
#include "salter.hpp"
using namespace std;
using namespace fp;
int main(int argc, char** argv) {
    cm::chdir_data(argv[0]);
    int n = atoi(argv[1]);
    fp::p = atoi(argv[2]);
    int m = n - 1;
    double bud = argc > 3 ? atof(argv[3]) : 250;
    cm::Timer T;
    auto S = sn_image(n);
    salter::Criterion C(n);
    map<char, int> cnt;
    int nW = 0;
    for (auto& W : subspaces(m)) {
        if (T.sec() > bud) break;
        nW++;
        for (auto& h : stab_H(mat_mul(eye(m), BW(W, m)))) cnt[salter::classify(salter::to_t(h), C, S)]++;
    }
    printf("(n,p)=(%d,%d): |S_n-image| = %zu; %d neighbors processed:\n", n, p, S.size(), nW);
    const map<char, string> nm{{'a', "a: outside +-S_n at t=1"},
                               {'b', "b: in A+, no homothety multiple extends"},
                               {'c', "c: extends to Salter target"}};
    for (auto& [k, v] : cnt) printf("     %s %d\n", nm.at(k).c_str(), v);
}
