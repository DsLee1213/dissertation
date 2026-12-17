// Shared header for the programs of Appendix A of the dissertation; see README.md.
// Five strands modulo 2 (Chapter 14): the isotropic vector b = e_2 + e_4, the cusp vertices L_c = [O b + u^c O^4] in the
// basis P = (b | e_1 | e_2 | e_3), the braids tau = sigma_2 sigma_4 and kappa = sigma_2^2 sigma_3^-1 sigma_4 sigma_2^-1
// sigma_3^-1, the vectors b_2, b_3 of b^perp and the Heisenberg elements n_{xi,zeta} (Section 10.3.3), the height of a
// vertex (Section 11.3), the elements g_5, g_7, g_21 of Lemma 14.2, and the link of a vertex (65 subspaces of F_2^4,
// ordered by their sorted elements) with its edges and triangles.
#pragma once
#include "braid2.hpp"

namespace n5 {
using namespace f2;
using lat::Sub;
using lat::CMat;
const int n = 5, m = 4;
inline const int bmask = 0b1010;                               // b = e_2 + e_4
inline const int cols4[4] = {0b1010, 0b0001, 0b0010, 0b0100};  // P = (b | e_1 | e_2 | e_3)
inline LMat Lm(int c) {
    LMat A(4, 4);
    for (int j = 0; j < 4; j++)
        for (int i = 0; i < 4; i++)
            if ((cols4[j] >> i) & 1) A(i, j) = j == 0 ? ONE : L2::mono(-c);
    return A;
}
inline LMat Pm() { return Lm(0); }
inline LMat Pinv() {
    static LMat Pi = inverse(Pm());
    return Pi;
}
inline LMat Lminv(int c) {
    LMat D(4, 4);
    D(0, 0) = ONE;
    for (int i = 1; i < 4; i++) D(i, i) = L2::mono(c);
    return D * Pinv();
}
inline LMat kappa() { return word(n, {2, 2, -3, 4, -2, -3}); }
inline LMat tau() { return word(n, {2, 4}); }
inline LMat taui() { return word(n, {-4, -2}); }

// Squier's form N and the Heisenberg elements along b
inline const LMat& Nm() {
    static LMat N = squier(4);
    return N;
}
inline LMat bvec() { return colvec({L2(), ONE, L2(), ONE}); }
inline L2 h(const LMat& x, const LMat& y) { return herm(Nm(), x, y); }
// n_{xi,zeta}: x -> x + h(xi,x) b + h(b,x) (xi + zeta b)  (characteristic 2)
inline LMat n_xz(const LMat& xi, const L2& zeta) {
    LMat bv = bvec(), rowx = conjT(xi) * Nm(), rowb = conjT(bv) * Nm(), M = eye(4);
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) M(i, j) += bv(i, 0) * rowx(0, j) + (xi(i, 0) + zeta * bv(i, 0)) * rowb(0, j);
    return M;
}
// the parameter zeta with zeta + bar zeta = h(xi,xi) made of the terms of positive exponent of h(xi,xi)
inline L2 zeta_for(const LMat& xi) {
    L2 hxx = h(xi, xi), z;
    for (int e : hxx.exps())
        if (e > 0) z += L2::mono(e);
    cm::check(z + z.conj() == hxx, "zeta");
    return z;
}
inline LMat b2vec() { return colvec({poly({0, -1}), ONE, L2(), L2()}); }  // b_2 = (1 + t^-1) e_1 + e_2
inline LMat b3vec() { return colvec({L2(), L2(), ONE, ONE}); }            // b_3 = e_3 + e_4
inline L2 wpow(int k) {
    L2 r = ONE;
    for (int i = 0; i < k; i++) r = r * poly({1, -1});
    return r;
}  // w = t + t^-1
inline LMat center(int k) { return n_xz(LMat(4, 1), wpow(k)); }  // n_{0, w^k}

// the height ht = nu + mu + 1 of a vertex given by a lattice basis (Section 11.3)
inline int val_u(const L2& f) { return f.zero() ? 1000000 : -f.deg(); }
inline int height(const LMat& Lam) {
    LMat bv = bvec();
    int mu = INT_MAX;
    for (int j = 0; j < 4; j++) {
        LMat cj(4, 1);
        for (int i = 0; i < 4; i++) cj(i, 0) = Lam(i, j);
        mu = std::min(mu, val_u(h(bv, cj)));
    }
    LMat x = inverse(Lam) * bv;
    int nu = INT_MAX;
    for (int i = 0; i < 4; i++)
        if (!x(i, 0).zero()) nu = std::min(nu, val_u(x(i, 0)));
    return nu + mu + 1;
}
// the elements g_5, g_7, g_21 of Lemma 14.2 (in the standard basis)
inline LMat mk4(std::initializer_list<std::initializer_list<std::initializer_list<int>>> rows) {
    LMat A(4, 4);
    int i = 0;
    for (auto& r : rows) {
        int j = 0;
        for (auto& e : r) {
            for (int x : e) A(i, j) += L2::mono(x);
            j++;
        }
        i++;
    }
    return A;
}
inline LMat g5() { return mk4({{{0}, {}, {}, {}}, {{}, {0}, {}, {}}, {{}, {1}, {}, {1}}, {{}, {1}, {0}, {0, 1}}}); }
inline LMat g7() { return mk4({{{1}, {}, {}, {}}, {{1}, {0}, {0}, {}}, {{1}, {0}, {}, {0}}, {{1}, {0}, {}, {}}}); }
inline LMat g21() {
    return mk4({{{0}, {}, {0, 1}, {}}, {{0}, {}, {0, 1}, {0}}, {{0}, {}, {0}, {}}, {{}, {0}, {0}, {}}});
}

// residue image on Link(B O^4) of an element g fixing [B O^4]
inline CMat resimg(const LMat& g, const LMat& B, const LMat& Binv) {
    LMat hh = Binv * g * B;
    int k = maxexp(hh);
    LMat U = scale(hh, -k);
    CMat R(4, std::vector<int>(4));
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) R[i][j] = U(i, j).coeff(0);
    return R;
}
// the link: subspaces of F_2^4 by sorted elements, edges (proper inclusions) and triangles (chains)
inline const std::vector<Sub>& subs() {
    static std::vector<Sub> s = lat::subspaces(4, 1);
    return s;
}
inline const std::vector<std::pair<Sub, Sub>>& edges() {
    static std::vector<std::pair<Sub, Sub>> E;
    if (E.empty())
        for (Sub a : subs())
            for (Sub c : subs())
                if (lat::dim(a) < lat::dim(c) && lat::psubset(a, c)) E.push_back({a, c});
    return E;
}
inline const std::vector<std::array<Sub, 3>>& tris() {
    static std::vector<std::array<Sub, 3>> T;
    if (T.empty())
        for (Sub a : subs())
            for (Sub c : subs())
                for (Sub d : subs())
                    if (lat::dim(a) < lat::dim(c) && lat::dim(c) < lat::dim(d) && lat::psubset(a, c) &&
                        lat::psubset(c, d))
                        T.push_back({a, c, d});
    return T;
}
}  // namespace n5

namespace n5 {
// the three checks printed first by the programs of (C3): tau b = t b, kappa^4 = I exactly, kappa fixes L_1 with order 4
inline void print_basic_checks() {
    LMat bv = bvec(), k = kappa();
    printf("tau b = t b: %s\n", tau() * bv == scale(bv, 1) ? "True" : "False");
    printf("kappa^4 = I exactly: %s\n", k * k * k * k == eye(4) ? "True" : "False");
    printf("kappa fixes L_1, order modulo scalars: %s %d\n", lat::key(k * Lm(1)) == lat::key(Lm(1)) ? "True" : "False",
           b2::order_mod_scalar(k));
    fflush(stdout);
}
// transporters g_W in G with g_W [I] = Lambda_W for the 40 level-0 neighbors of [I] (first found by words of length <= 6)
inline std::vector<LMat> level0_steps(bool verbose) {
    cm::Timer T;
    lat::KeyMap<int> nbr;
    for (Sub W : lat::subspaces(4)) nbr[lat::key(lat::BW(W, 4))] = 1;
    lat::KeyMap<int> idx;
    std::vector<LMat> G0;
    b2::BFS B(n);
    for (int d = 1; d <= 6 && G0.size() < 40; d++)
        B.step([&](const LMat& yn) {
            auto k = lat::key(yn);
            if (nbr.count(k) && !idx.count(k)) {
                idx[k] = G0.size();
                G0.push_back(yn);
            }
        });
    if (verbose) {
        printf("level-0 neighbors of [I] with transporters: %zu (%.0fs)\n", G0.size(), T.sec());
        fflush(stdout);
    }
    return G0;
}
}  // namespace n5

namespace n5 {
// the level of each neighbor of L_1 (by the order of its certified stabilizer: 5, 4, 32 for levels 0, 1, 2), in the
// order of lat::subspaces(4)
inline std::vector<int> link_levels_L1() {
    std::vector<int> lv;
    LMat L1 = Lm(1);
    for (Sub W : lat::subspaces(4)) {
        size_t s = se::stab(norm(L1 * lat::BW(W, 4))).size();
        lv.push_back(s == 5 ? 0 : s == 4 ? 1 : s == 32 ? 2 : -1);
        cm::check(lv.back() >= 0, "unexpected stabilizer order");
    }
    return lv;
}
inline void write_mats(const std::string& fn, const std::vector<LMat>& v) {
    FILE* f = fopen(fn.c_str(), "w");
    fprintf(f, "%zu\n", v.size());
    for (auto& g : v) write_mat(f, g);
    fclose(f);
}
inline std::vector<LMat> read_mats(const std::string& fn) {
    std::ifstream in(fn);
    cm::check((bool)in, "missing file " + fn + " (run the program that writes it first)");
    size_t k;
    in >> k;
    std::vector<LMat> v;
    for (size_t i = 0; i < k; i++) v.push_back(read_mat(in));
    return v;
}
}  // namespace n5
