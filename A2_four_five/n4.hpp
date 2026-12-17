// (C4) Four strands (Chapter 13). Appendix A of the dissertation; see README.md.
// n = 4, p = 2 (m = 3): braid words in s1..s3 and S1..S3 (inverses), the isotropic vector b = e_1 + e_3, the cusp
// lattices L_c = <b, u^c e_2, u^c e_3>, Squier's form, neighbors of a vertex, and readable output in the style of the text.
#pragma once
#include "../lib/braid2.hpp"
namespace n4 {
using namespace f2;
using lat::Sub;
using lat::CMat;
const int n = 4, m = 3;
inline const std::vector<std::string> NAMES{"s1", "S1", "s2", "S2", "s3", "S3"};
inline LMat gen(const std::string& x) {
    int i = x[1] - '0';
    return x[0] == 's' ? burau(n, i) : burau_inv(n, i);
}
inline LMat word(const std::vector<std::string>& w) {
    LMat M = eye(m);
    for (auto& x : w) M = M * gen(x);
    return M;
}
inline LMat bvec() { return colvec({ONE, L2(), ONE}); }
inline LMat Lc(int c) {
    LMat A(3, 3);
    A(0, 0) = ONE;
    A(2, 0) = ONE;
    A(1, 1) = L2::mono(-c);
    A(2, 2) = L2::mono(-c);
    return A;
}
inline const LMat& N() {
    static LMat Nm = squier(3);
    return Nm;
}
inline L2 herm(const LMat& x, const LMat& y) { return f2::herm(N(), x, y); }
// the 14 neighbors of [Lam], labeled by the subspaces W of Lam / u Lam (in the basis of the columns of Lam), in the
// order of lat::subspaces(3)
inline std::vector<std::pair<Sub, LMat>> neighbors(const LMat& Lam) {
    std::vector<std::pair<Sub, LMat>> v;
    for (Sub W : lat::subspaces(3)) v.push_back({W, Lam * lat::BW(W, 3)});
    return v;
}
inline std::string expl(const L2& f) { return cm::vecstr(f.exps()); }
inline std::string showm(const LMat& A) { return matstr(A); }
inline std::string tup(const CMat& R) { return lat::cmatstr(R); }
inline std::vector<LMat> read_stabs(int c) {
    std::ifstream in("n4_stab_Lc.txt");
    cm::check((bool)in, "missing n4_stab_Lc.txt (run n4_cusp_stabilizers first)");
    int k;
    in >> k;
    std::vector<LMat> out;
    for (int q = 0; q < k; q++) {
        int cc;
        size_t sz;
        in >> cc >> sz;
        for (size_t i = 0; i < sz; i++) {
            LMat g = read_mat(in);
            if (cc == c) out.push_back(g);
        }
    }
    return out;
}
}  // namespace n4
