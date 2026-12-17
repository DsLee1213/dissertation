// (C6) The covering lemma (Lemma 14.2). Appendix A of the dissertation; see README.md.
// n5_covering: the computations behind the proof of Lemma 14.2, in the order of the proof.
//   (0) the 5 upward, 40 downward and 20 horizontal labels of Link(L_c), by the height of the neighbor, for c = 1..12;
//   (1) for every element g used, P^-1 g P = [[t^k, r], [0, X]]: the exponent k, deg_t r, whether X lies in GL_3(O),
//       g b = t^k b, and g^* N g = N exactly (N = Squier's form);
//   (2) the residue group: kappa and n_{t^-1 b_2, t+t^2} satisfy Lemma 11.6(i) with deg_t r <= 3; for c = 4..12 the five
//       elements kappa, n_{t^-1 b_2, t+t^2}, n_{0,w^(c-1)}, n_{t^(2-c) b_2, t+t^2}, n_{t^(1-c) b_3, t} fix L_c with the
//       residue images stated in the proof, and these generate the group Theta of order 32 described there;
//   (3) the twenty representatives g L_{c+j}: deg_t r - j - k <= 1, and their labels (computed from Lemma 11.6(ii)) agree
//       with the labels found numerically for c = 1..12;
//   (4) coverage: the Theta-orbits of the twenty labels are all downward, horizontal and upward labels; for c = 2, 3 the
//       same holds for the certified stabilizers stab_H(L_c) of orders 32, 256 (n5_stab_L2.txt, n5_stab_L3.txt), each of
//       whose elements maps b to t^k b and acts on b^perp / K b as t^k.
#include "../lib/n5.hpp"
using namespace std;
using namespace f2;
using lat::Sub;
using lat::CMat;

static const char* TF(bool x) { return x ? "True" : "False"; }
static bool multiple_of_b(const LMat& x) { return x(0, 0).zero() && x(2, 0).zero() && x(1, 0) == x(3, 0); }
struct Shape {
    bool ok = false;
    int k = 0, degr = INT_MIN;
    bool Xunit = false;
    LMat X;
    vector<L2> r;
};
// P^-1 g P = [[t^k, r], [0, X]]
static Shape shape(const LMat& g) {
    LMat hp = n5::Pinv() * g * n5::Pm();
    Shape s;
    if (hp(0, 0).terms() != 1) return s;
    for (int i = 1; i < 4; i++)
        if (!hp(i, 0).zero()) return s;
    s.ok = true;
    s.k = hp(0, 0).lo;
    s.X = LMat(3, 3);
    for (int j = 1; j < 4; j++) {
        s.r.push_back(hp(0, j));
        if (!hp(0, j).zero()) s.degr = max(s.degr, hp(0, j).deg());
    }
    bool integral = true;
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
            s.X(i, j) = hp(i + 1, j + 1);
            if (!s.X(i, j).zero() && s.X(i, j).deg() > 0) integral = false;
        }
    s.Xunit = integral && det(s.X).coeff(0) == 1;
    return s;
}
static string degstr(int d) { return d == INT_MIN ? "-inf" : to_string(d); }
static CMat Xmod(const LMat& X) {
    CMat R(3, vector<int>(3));
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) R[i][j] = X(i, j).coeff(0);
    return R;
}
static CMat block(const vector<int>& r, const CMat& X) {
    CMat M = lat::cid(4);
    for (int j = 0; j < 3; j++) M[0][j + 1] = r[j];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) M[i + 1][j + 1] = X[i][j];
    return M;
}
static CMat IvT(int v0, int v1, int v2) {
    int v[3] = {v0, v1, v2};
    CMat X(3, vector<int>(3));
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) X[i][j] = (i == j) ^ v[i];
    return X;
}
static void report(const string& nm, const LMat& g) {
    Shape s = shape(g);
    cm::check(s.ok, nm + " does not preserve the line K b");
    LMat bv = n5::bvec();
    printf("   %-22s k = %2d ; deg_t r = %4s ; X in GL_3(O): %-5s ; g b = t^k b: %s ; unitary: %s\n", nm.c_str(), s.k,
           degstr(s.degr).c_str(), TF(s.Xunit), TF(g * bv == scale(bv, s.k)), TF(unitary(g, n5::Nm())));
}
int main(int, char** argv) {
    cm::chdir_data(argv[0]);
    const int CMAX = 12;
    LMat bv = n5::bvec(), tau = n5::tau(), taui = n5::taui(), kap = n5::kappa();
    cm::check(n5::h(bv, bv).zero() && n5::h(bv, n5::b2vec()).zero() && n5::h(bv, n5::b3vec()).zero(),
              "b isotropic, b_2 and b_3 in b^perp");
    L2 z2 = n5::zeta_for(scale(n5::b2vec(), -1)), z3 = n5::zeta_for(n5::b3vec());
    cm::check(z2 == poly({1, 2}) && z3 == poly({1}), "zeta + bar zeta = h(xi, xi) for zeta = t + t^2, resp. t");
    auto nb2 = [&](int e) { return n5::n_xz(scale(n5::b2vec(), e), z2); };  // n_{t^e b_2, t + t^2}
    auto nb3 = [&](int e) { return n5::n_xz(scale(n5::b3vec(), e), z3); };  // n_{t^e b_3, t}

    // (0) labels by height
    auto rel = [&](int c, Sub s) { return n5::height(n5::Lm(c) * lat::BW(s, 4)) - n5::height(n5::Lm(c)); };
    vector<Sub> DOWN, HOR, UP;
    for (Sub s : n5::subs()) {
        int d = rel(1, s);
        (d < 0 ? DOWN : d == 0 ? HOR : UP).push_back(s);
        cm::check(d >= -1 && d <= 1, "height");
    }
    bool same = true;
    for (int c = 2; c <= CMAX; c++)
        for (Sub s : n5::subs()) same &= rel(c, s) == rel(1, s);
    printf("(0) labels of Link(L_c) by height: %zu downward, %zu horizontal, %zu upward; the same for c = 1..%d: %s\n",
           DOWN.size(), HOR.size(), UP.size(), CMAX, TF(same));
    cm::check(DOWN.size() == 40 && HOR.size() == 20 && UP.size() == 5 && same, "label counts");

    // (1)-(2) the residue group
    printf("\n(1) the elements used: P^-1 g P = [[t^k, r], [0, X]]\n");
    report("kappa", kap);
    report("n_{t^-1 b2, t+t^2}", nb2(-1));
    for (int c : {4, 5, 12}) {
        report(cm::fmt("n_{0,w^%d}", c - 1), n5::center(c - 1));
        report(cm::fmt("n_{t^%d b2, t+t^2}", 2 - c), nb2(2 - c));
        report(cm::fmt("n_{t^%d b3, t}", 1 - c), nb3(1 - c));
    }
    report("tau", tau);
    report("g5", n5::g5());
    report("g7", n5::g7());
    report("g21", n5::g21());
    Shape sk = shape(kap), sn = shape(nb2(-1));
    printf("   kappa: k = 0, deg_t r = %s, X in GL_3(O): %s  => kappa fixes L_c for every c >= 1 (Lemma 11.6(i))\n",
           degstr(sk.degr).c_str(), TF(sk.Xunit));
    cm::check(sk.k == 0 && sk.degr == 1 && sk.Xunit && sn.k == 0 && sn.degr <= 3 && sn.Xunit,
              "hypotheses of Lemma 11.6(i)");
    cm::check(Xmod(sk.X) == IvT(0, 1, 1) && Xmod(sn.X) == IvT(1, 1, 0), "X mod u = I + v 1^T");
    printf("   X mod u: kappa I + v 1^T with v = (0,1,1); n_{t^-1 b2, t+t^2} I + v 1^T with v = (1,1,0): True\n");
    // Theta as described in the proof
    set<CMat> ThetaDef;
    for (int r = 0; r < 8; r++)
        for (int v = 0; v < 8; v++)
            if (__builtin_popcount(v) % 2 == 0)
                ThetaDef.insert(block({r & 1, r >> 1 & 1, r >> 2 & 1}, IvT(v & 1, v >> 1 & 1, v >> 2 & 1)));
    vector<int> ONEROW{1, 1, 1}, R100{1, 0, 0}, R010{0, 1, 0};
    CMat I3 = lat::cid(3);
    set<CMat> Theta;
    printf("\n(2) residue images on Link(L_c), c = 4..%d\n", CMAX);
    for (int c = 4; c <= CMAX; c++) {
        LMat B = n5::Lm(c), Bi = n5::Lminv(c);
        auto kB = lat::key(B);
        vector<pair<LMat, CMat>> E = {{kap, block({0, 0, 0}, IvT(0, 1, 1))},
                                      {nb2(-1), block({0, 0, 0}, IvT(1, 1, 0))},
                                      {n5::center(c - 1), block(ONEROW, I3)},
                                      {nb2(2 - c), block(R100, I3)},
                                      {nb3(1 - c), block(R010, I3)}};
        bool fix = true, img = true;
        vector<CMat> gens;
        for (auto& [g, M] : E) {
            fix &= lat::key(g * B) == kB;
            CMat R = n5::resimg(g, B, Bi);
            img &= R == M;
            gens.push_back(R);
        }
        auto G = lat::gl_closure(gens, 4);
        if (c == 4) Theta = G;
        printf(
            "   c=%2d: the five elements fix L_c: %s ; residue images as stated: %s ; generated group: order %zu, equal to Theta: %s\n",
            c, TF(fix), TF(img), G.size(), TF(G == ThetaDef));
        cm::check(fix && img && G == ThetaDef, "residue group");
    }

    // (3) the twenty representatives
    printf("\n(3) the twenty representatives g L_{c+j}\n");
    struct Rep {
        string nm;
        LMat g;
        int j;
    };
    vector<Rep> reps;
    vector<pair<string, LMat>> UPW = {
        {"1", eye(4)}, {"tau^-1", taui}, {"g5", n5::g5()}, {"g7", n5::g7()}, {"g21", n5::g21()}};
    for (auto& [nm, g] : UPW) reps.push_back({nm, g, 1});
    for (auto& [nm, g] : UPW) reps.push_back({"(" + nm + ")^-1", inverse(g), -1});
    LMat g5i = inverse(n5::g5()), g7i = inverse(n5::g7()), g21i = inverse(n5::g21());
    vector<pair<string, LMat>> HORW = {{"tau", tau},
                                       {"tau^-1", taui},
                                       {"g5", n5::g5()},
                                       {"g5^-1", g5i},
                                       {"g7", n5::g7()},
                                       {"g7^-1", g7i},
                                       {"g21", n5::g21()},
                                       {"g21^-1", g21i},
                                       {"g5^-1 g7^-1", g5i * g7i},
                                       {"tau g7", tau * n5::g7()}};
    for (auto& [nm, g] : HORW) reps.push_back({nm, g, 0});
    set<Sub> lab[3];
    bool allok = true;
    for (auto& R : reps) {
        Shape s = shape(R.g);
        cm::check(s.ok, "representative not in P_H");
        cm::check(unitary(R.g, n5::Nm()), "representative not unitary");
        int bound = s.degr == INT_MIN ? INT_MIN : s.degr - R.j - s.k;
        // Lemma 11.6(ii): relative to L_c the lattice of g L_{c+j} is t^k O e_1 + u^j X O^3
        LMat A(4, 4);
        A(0, 0) = L2::mono(s.k);
        for (int i = 0; i < 3; i++)
            for (int jj = 0; jj < 3; jj++) A(i + 1, jj + 1) = s.X(i, jj).shift(-R.j);
        Sub W;
        cm::check(lat::link_vertex(A, W), "Lemma 11.6(ii) lattice is not a neighbor");
        bool agree = true;
        for (int c = 1; c <= CMAX; c++) {
            Sub W2;
            agree &= lat::link_vertex(n5::Lminv(c) * R.g * n5::Lm(c + R.j), W2) && W2 == W;
        }
        int h = rel(1, W);
        bool right = h == R.j;
        printf(
            "   %-6s %-14s k = %2d ; deg_t r - j - k = %4s ; label %-32s (%s) ; equals the label found for c = 1..%d: %s\n",
            R.j > 0   ? "up"
            : R.j < 0 ? "down"
                      : "hor",
            R.nm.c_str(), s.k, bound == INT_MIN ? "-inf" : to_string(bound).c_str(), lat::substr_(W).c_str(),
            h < 0    ? "downward"
            : h == 0 ? "horizontal"
                     : "upward",
            CMAX, TF(agree));
        allok &= bound <= 1 && agree && right;
        lab[R.j + 1].insert(W);
    }
    printf("   all twenty: deg_t r - j - k <= 1, labels c-independent and of the expected height: %s\n", TF(allok));
    cm::check(allok, "representatives");

    // (4) coverage
    auto cover = [&](const set<CMat>& G, const vector<Sub>& target, const set<Sub>& reps_) {
        set<Sub> orb;
        for (Sub s : reps_)
            for (auto& M : G) orb.insert(lat::acts(M, s));
        int k = 0;
        for (Sub s : target) k += orb.count(s);
        return k;
    };
    printf("\n(4) coverage of the labels by the orbits of the twenty representative labels\n");
    int d = cover(Theta, DOWN, lab[0]), h = cover(Theta, HOR, lab[1]), u = cover(Theta, UP, lab[2]);
    printf("   Theta (c >= 4): downward %d/40, horizontal %d/20, upward %d/5\n", d, h, u);
    cm::check(d == 40 && h == 20 && u == 5, "coverage by Theta");
    for (int c : {2, 3}) {
        auto S = n5::read_mats(cm::fmt("n5_stab_L%d.txt", c));
        LMat B = n5::Lm(c), Bi = n5::Lminv(c);
        auto kB = lat::key(B);
        bool inPH = true;
        vector<CMat> R;
        for (auto& g : S) {
            Shape s = shape(g);
            inPH &= s.ok && lat::key(g * B) == kB;
            if (s.ok) {
                inPH &= g * bv == scale(bv, s.k) && multiple_of_b(g * n5::b2vec() + scale(n5::b2vec(), s.k)) &&
                        multiple_of_b(g * n5::b3vec() + scale(n5::b3vec(), s.k));
            }
            R.push_back(n5::resimg(g, B, Bi));
        }
        set<CMat> G(R.begin(), R.end());
        d = cover(G, DOWN, lab[0]);
        h = cover(G, HOR, lab[1]);
        u = cover(G, UP, lab[2]);
        printf(
            "   stab_H(L_%d), order %zu: every element fixes L_%d, maps b to t^k b and acts on b^perp/Kb as t^k: %s ; downward %d/40, horizontal %d/20, upward %d/5\n",
            c, S.size(), c, TF(inPH), d, h, u);
        cm::check(inPH && d == 40 && h == 20 && u == 5, "coverage at c = 2, 3");
    }
    printf("\nLemma 14.2: all checks passed\n");
}
