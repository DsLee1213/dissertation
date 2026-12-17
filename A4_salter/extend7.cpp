// (C14) Lemma 12.5. Appendix A of the dissertation; see README.md.
// extend7: the sixteen elements of stab_H(L_1(e_1+e_3)) for n = 7 (C1), the twelve whose value at t = 1 lies outside the
// S_7-image, and their extensions h~ = [[h, B],[0, t^k]] with B = (h + t^k) N_7^-1 E, E = (1 + t^-1) e_6 (Lemma 12.5).
// For each of the twelve elements the program tries k = -7, ..., 7 and reports the first scalar for which B is integral
// and h~ is unitary for N_8 (the text uses k = -6); for one of them it checks h~ = [[h, B, 0],[0, t^-6 I]] for n = 8, 9
// directly, including that h~(1) is not in the S_n-image.
#include "../lib/braid2.hpp"
using namespace std;
using namespace f2;
typedef vector<uint16_t> RM;  // constant F_2 matrix as row bit masks
static RM rm_of(const LMat& A) {
    RM R(A.r, 0);
    for (int i = 0; i < A.r; i++)
        for (int j = 0; j < A.c; j++)
            if (A(i, j).at1()) R[i] |= 1 << j;
    return R;
}
static RM rmul(const RM& A, const RM& B) {
    RM C(A.size(), 0);
    for (size_t i = 0; i < A.size(); i++)
        for (size_t k = 0; k < A.size(); k++)
            if ((A[i] >> k) & 1) C[i] ^= B[k];
    return C;
}
static uint64_t enc(const RM& A) {
    uint64_t x = 0;
    for (size_t i = 0; i < A.size(); i++) x |= (uint64_t)A[i] << (8 * i);
    return x;
}
static unordered_set<uint64_t> sn_img(int n) {
    int m = n - 1;
    vector<RM> G;
    for (int i = 1; i < n; i++) G.push_back(rm_of(burau(n, i)));
    RM I(m);
    for (int i = 0; i < m; i++) I[i] = 1 << i;
    unordered_set<uint64_t> S{enc(I)};
    vector<RM> fr{I};
    while (!fr.empty()) {
        vector<RM> nf;
        for (auto& a : fr)
            for (auto& g : G) {
                RM c = rmul(a, g);
                if (S.insert(enc(c)).second) nf.push_back(c);
            }
        fr.swap(nf);
    }
    return S;
}
int main(int, char** argv) {
    cm::chdir_data(argv[0]);
    cm::Timer T;
    const int n = 7, m = 6;
    auto S = se::stab(lat::lattice_of({0b000101}, m, 1));
    printf("stab_H(L_1(e1+e3)) for n=7: %zu elements (%.0fs)\n", S.size(), T.sec());
    fflush(stdout);
    auto img = sn_img(n);
    printf("|S_7-image| = %zu\n", img.size());
    vector<LMat> cex;
    for (auto& h : S)
        if (!img.count(enc(rm_of(h)))) cex.push_back(h);
    printf("counterexamples (outside S_7 at t=1): %zu\n", cex.size());
    LMat N7 = squier(m), N8 = squier(m + 1);
    L2 detN = det(N7);
    LMat E(m, 1);
    E(m - 1, 0) = poly({0, -1});
    cm::check(N8(m - 1, m) == E(m - 1, 0), "E is the coupling column of N_8");
    LMat adj(m, m);
    for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++) adj(i, j) = minor_(N7, j, i);
    LMat ynum = adj * E;  // det(N_7) N_7^-1 E
    auto Bfor = [&](const LMat& h, int k, LMat& B) {
        LMat hI = h + scale(eye(m), k);
        LMat Bn = hI * ynum;
        B = LMat(m, 1);
        for (int i = 0; i < m; i++)
            if (!divide(Bn(i, 0), detN, B(i, 0))) return false;
        return true;
    };
    bool any = false;
    for (size_t idx = 0; idx < cex.size(); idx++) {
        const LMat& h = cex[idx];
        int found = INT_MAX;
        for (int k = -7; k <= 7 && found == INT_MAX; k++) {
            LMat B;
            if (!Bfor(h, k, B)) continue;
            LMat ht(m + 1, m + 1);
            for (int i = 0; i < m; i++) {
                for (int j = 0; j < m; j++) ht(i, j) = h(i, j);
                ht(i, m) = B(i, 0);
            }
            ht(m, m) = L2::mono(k);
            if (unitary(ht, N8)) found = k;
        }
        if (found != INT_MAX) {
            any = true;
            printf("  counterexample %zu extends to H_8 with D = t^%d (hence to H_n for all n >= 8)\n", idx, found);
        } else
            printf("  counterexample %zu: no extension with scalar complement action\n", idx);
    }
    printf("some n=7 counterexample extends: %s\n", any ? "True" : "False");
    fflush(stdout);
    const LMat& h = cex[0];
    int k = -6;
    LMat B;
    cm::check(Bfor(h, k, B), "B integral for k = -6");
    for (int N : {8, 9}) {
        cm::Timer T1;
        int M = N - 1;
        LMat ht(M, M);
        for (int i = 0; i < m; i++) {
            for (int j = 0; j < m; j++) ht(i, j) = h(i, j);
            ht(i, m) = B(i, 0);
        }
        for (int r = m; r < M; r++) ht(r, r) = L2::mono(k);
        bool uni = unitary(ht, squier(M));
        auto im = sn_img(N);
        printf("n = %d: h~ unitary for N_%d: %s ; |S_%d-image| = %zu ; h~(1) in S_%d-image: %s (%.0fs)\n", N, N,
               uni ? "True" : "False", N, im.size(), N, im.count(enc(rm_of(ht))) ? "True" : "False", T1.sec());
        fflush(stdout);
    }
}
