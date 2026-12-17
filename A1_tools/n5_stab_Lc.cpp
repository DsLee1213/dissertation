// (C1) Stabilizers and transporters (Lemma 10.7). Appendix A of the dissertation; see README.md.
// n5_stab_Lc: n = 5, p = 2: the certified stabilizers stab_H(L_c) of the cusp vertices L_c (Lemma 10.7), whose orders are
// 4 * 8^(c-1) for c <= 4 (Section 14.2, (C5)).  Writes the element lists n5_stab_L<c>.txt, which n5_core_links and
// n5_covering read.     usage: n5_stab_Lc [c1 c2 ...]   (default 2 3 4)
#include "../lib/n5.hpp"
using namespace std;
using namespace f2;
int main(int argc, char** argv) {
    cm::chdir_data(argv[0]);
    vector<int> cs;
    for (int a = 1; a < argc; a++) cs.push_back(atoi(argv[a]));
    if (cs.empty()) cs = {2, 3, 4};
    for (int c : cs) {
        cm::Timer T;
        auto S = se::stab(n5::Lm(c));
        size_t expect = 4;
        for (int k = 1; k < c; k++) expect *= 8;
        printf("vertex L_%d: |stab_H| = %zu  (4 * 8^%d = %zu: %s)  (%.0fs)\n", c, S.size(), c - 1, expect,
               S.size() == expect ? "True" : "False", T.sec());
        fflush(stdout);
        FILE* f = fopen(cm::fmt("n5_stab_L%d.txt", c).c_str(), "w");
        fprintf(f, "%zu\n", S.size());
        for (auto& g : S) write_mat(f, g);
        fclose(f);
    }
}
