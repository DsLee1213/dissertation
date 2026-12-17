// (C4) Four strands (Chapter 13). Appendix A of the dissertation; see README.md.
// n4_covering: n = 4, Lemma 13.2 for c = 1, ..., 12: (i) the residue images x^ and a^ of x and a_{c-1} = Y^c x Y^-c in
// GL(3, F_2) (basis eps_1, eps_2, eps_3 of L_c / u L_c) and the group Theta they generate; (ii) the labels of L_{c+1},
// Y^-1 L_{c+1} (upward), L_{c-1}, Y L_{c-1} (downward), Y L_c, Y^-1 L_c (horizontal); (iii) their Theta-orbits against the
// 2 upward, 8 downward and 4 horizontal labels.  For c <= 4 Theta is compared with the residue image of the certified
// stabilizer stab_H(L_c) (n4_stab_Lc.txt).
#include "n4.hpp"
using namespace std;
using namespace n4;
static int uval(const L2& f) { return f.zero() ? 1000000000 : -f.deg(); }
int main(int, char** argv) {
    cm::chdir_data(argv[0]);
    LMat x = word({"s1", "s2", "s3"}), y = word({"s1", "s2", "s3", "s1"}), Y = y * x * y, Yi = inverse(Y), I3 = eye(3);
    LMat P(3, 3);
    P(0, 0) = ONE;
    P(2, 0) = ONE;
    P(0, 1) = ONE;
    P(1, 1) = ONE;
    P(2, 2) = ONE;
    auto Bc = [&](int c) {
        LMat D(3, 3);
        D(0, 0) = ONE;
        D(1, 1) = L2::mono(-c);
        D(2, 2) = L2::mono(-c);
        return P * D;
    };
    auto residue = [&](const LMat& h, int c, CMat& R) {
        LMat B = Bc(c), Mx = inverse(B) * h * B;
        int v = INT_MAX;
        for (auto& e : Mx.e)
            if (!e.zero()) v = min(v, uval(e));
        Mx = scale(Mx, v);
        for (auto& e : Mx.e)
            if (!e.zero() && uval(e) < 0) return false;
        R.assign(3, vector<int>(3));
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) R[i][j] = Mx(i, j).coeff(0);
        return lat::cdet(R) == 1;
    };
    auto subs3 = lat::subspaces(3);
    auto label = [&](const LMat& Lam, int c, Sub& W) {
        LMat B = Bc(c);
        auto k = lat::key(Lam);
        for (Sub w : subs3)
            if (lat::key(B * lat::BW(w, 3)) == k) {
                W = w;
                return true;
            }
        return false;
    };
    const Sub l0 = 0b11, K0 = 0b1111;
    auto kind = [&](Sub W) {
        if (lat::subset(l0, W) && lat::subset(W, K0)) return string("up");
        if (!lat::subset(l0, W) && !lat::subset(W, K0)) return string("down");
        return string("hor");
    };
    map<string, int> kc;
    for (Sub W : subs3) kc[kind(W)]++;
    printf("labels: %d upward, %d downward, %d horizontal; l_0 = %s, W_0 = %s\n", kc["up"], kc["down"], kc["hor"],
           lat::spanstr(l0, "eps").c_str(), lat::spanstr(K0, "eps").c_str());
    auto conj = [&](LMat A, int k) {
        for (int i = 0; i < k; i++) A = Y * A * Yi;
        return A;
    };
    auto labs = [&](const vector<pair<bool, Sub>>& v) {
        string s = "[";
        for (size_t i = 0; i < v.size(); i++)
            s += (i ? ", " : "") + (v[i].first ? lat::spanstr(v[i].second, "eps") : string("None"));
        return s + "]";
    };
    for (int c = 1; c <= 12; c++) {
        CMat rx, ra;
        bool bx = residue(x, c, rx), ba = residue(conj(x, c), c, ra);
        vector<CMat> gens;
        if (bx) gens.push_back(rx);
        if (ba) gens.push_back(ra);
        auto Theta = lat::gl_closure(gens, 3);
        auto lab = [&](const LMat& L) {
            Sub W = 0;
            bool ok = label(L, c, W);
            return make_pair(ok, W);
        };
        vector<pair<bool, Sub>> up{lab(I3 * Lc(c + 1)), lab(Yi * Lc(c + 1))},
            down{lab(I3 * Lc(c - 1)), lab(Y * Lc(c - 1))}, hor{lab(Y * Lc(c)), lab(Yi * Lc(c))};
        string cov = "{";
        for (auto& [kd, ws] : vector<pair<string, vector<pair<bool, Sub>>>>{{"up", up}, {"down", down}, {"hor", hor}}) {
            set<Sub> orb;
            for (auto& w : ws)
                if (w.first)
                    for (auto& R : Theta) orb.insert(lat::acts(R, w.second));
            bool allk = true;
            for (Sub W : orb)
                if (kind(W) != kd) allk = false;
            cov += cm::fmt("%s'%s': (%zu, %d, %s)", cov.size() > 1 ? ", " : "", kd.c_str(), orb.size(), kc[kd],
                           allk ? "True" : "False");
        }
        string extra;
        if (c <= 4) {
            vector<CMat> rs;
            for (auto& h : read_stabs(c)) {
                CMat R;
                if (residue(h, c, R)) rs.push_back(R);
            }
            auto img = lat::gl_closure(rs, 3);
            extra = cm::fmt("; certified image of stab_H(L_%d): order %zu, equals Theta: %s", c, img.size(),
                            img == Theta ? "True" : "False");
        }
        auto tp = [&](bool b, const CMat& R) { return b ? tup(R) : string("None"); };
        printf("c=%2d: residues x^ %s, a^ %s ; |Theta| = %zu ; labels up %s down %s hor %s ; coverage %s}%s\n", c,
               tp(bx, rx).c_str(), tp(ba, ra).c_str(), Theta.size(), labs(up).c_str(), labs(down).c_str(),
               labs(hor).c_str(), cov.c_str(), extra.c_str());
    }
}
