// (C4) Four strands (Chapter 13). Appendix A of the dissertation; see README.md.
// n4_cusp_forms: n = 4: Cooper and Long's elements x and Y = yxy in the basis P = (b | b' | e_3) of Section 13.2, and the
// groups <x, a_0, ..., a_{c-1}> (a_{c-1} = Y^c x Y^-c) against the certified stabilizers of n4_stab_Lc.txt, c = 1..4.
#include "n4.hpp"
using namespace std;
using namespace n4;
int main(int, char** argv) {
    cm::chdir_data(argv[0]);
    LMat x = word({"s1", "s2", "s3"}), y = word({"s1", "s2", "s3", "s1"}), Y = y * x * y, Yi = inverse(Y);
    LMat b = bvec(), bp = colvec({ONE, ONE, L2()}), e3 = colvec({L2(), L2(), ONE});
    LMat P(3, 3);
    for (int i = 0; i < 3; i++) {
        P(i, 0) = b(i, 0);
        P(i, 1) = bp(i, 0);
        P(i, 2) = e3(i, 0);
    }
    LMat Pi = inverse(P);
    auto inP = [&](const LMat& A) { return Pi * A * P; };
    printf("h(b,b) = %s ; h(b,b') = %s ; h(b',b') = %s ; h(b,e3) = %s\n", expl(herm(b, b)).c_str(),
           expl(herm(b, bp)).c_str(), expl(herm(bp, bp)).c_str(), expl(herm(b, e3)).c_str());
    printf("x in basis P: %s\n", showm(inP(norm(x))).c_str());
    printf("Y = yxy in basis P: %s\n", showm(inP(Y)).c_str());
    printf("x unitary: %s ; Y unitary: %s\n", unitary(x, N()) ? "True" : "False", unitary(Y, N()) ? "True" : "False");
    auto conj = [&](LMat A, int k) {
        for (int i = 0; i < k; i++) A = Y * A * Yi;
        return A;
    };
    for (int c = 1; c <= 4; c++) {
        vector<LMat> gens{norm(x)};
        for (int i = 0; i < c; i++) gens.push_back(norm(conj(x, i + 1)));
        MatSet Tw;
        b2::closure(gens, Tw);
        auto Sc = read_stabs(c);
        MatSet Ss;
        for (auto& h : Sc) Ss.insert(norm(h));
        printf("c=%d: |<x, a_0..a_%d>| = %zu ; |stab_H(L_%d)| = %zu ; equal: %s\n", c, c - 1, Tw.size(), c, Ss.size(),
               Tw == Ss ? "True" : "False");
    }
}
