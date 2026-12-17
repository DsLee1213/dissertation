// (C5) Five strands: local data; (C7) The quotient near the core. Appendix A of the dissertation; see README.md.
// n5_core_links: the quotient Delta/H near the core, certified.  Representatives L_0 = [I], L_1, ..., L_M (default M = 3).
// For each representative v = L_m: stab_H(v) (stab_H(L_0) = <C>, stab_H(L_1) = <kappa>, and n5_stab_L<m>.txt for m >= 2),
// its image in GL_4(F_2) on Link(v), the orbits on the vertices, edges and triangles of Link(v), and for one vertex u per
// orbit: |stab_H(u)| (certified), its level m', the complete transporter set T(u -> L_{m'}) (certified, a coset of the
// stabilizer), one element h of it, the vertex of Link(L_{m'}) onto which h carries v, and how many transporters lie in
// P_H.  Writes n5_core_links.txt for n5_core_quotient and cog_presentation.      usage: n5_core_links [M]
#include "n5_core.hpp"
using namespace std;
using namespace f2;
using lat::Sub;
using lat::CMat;
int main(int argc, char** argv) {
    cm::chdir_data(argv[0]);
    int MAXM = argc > 1 ? atoi(argv[1]) : 3;
    cm::Timer T;
    auto log = [&](const string& s) {
        printf("[%5.0fs] %s\n", T.sec(), s.c_str());
        fflush(stdout);
    };
    LMat x = eye(4);
    for (int i = 1; i <= 4; i++) x = x * burau(5, i);
    map<int, vector<LMat>> SH;
    MatSet S5, S4;
    b2::closure({norm(x)}, S5);
    b2::closure({norm(n5::kappa())}, S4);
    SH[0] = vector<LMat>(S5.begin(), S5.end());
    SH[1] = vector<LMat>(S4.begin(), S4.end());
    for (int m = 2; m <= 4; m++) SH[m] = n5::read_mats(cm::fmt("n5_stab_L%d.txt", m));
    for (auto& [m, v] : SH) core::canon_sort(v);
    map<int, int> O2L{{5, 0}, {4, 1}, {32, 2}, {256, 3}, {2048, 4}, {16384, 5}};
    {
        map<int, int> o;
        for (auto& [m, v] : SH) o[m] = v.size();
        log("stab_H orders of the reps: " + cm::mapstr(o));
    }
    for (auto& [m, v] : SH)
        for (auto& g : v)
            cm::check(lat::key(g * n5::Lm(m)) == lat::key(n5::Lm(m)), "stabilizer element does not fix L_m");
    auto apS = [](const CMat& M, Sub s) { return lat::acts(M, s); };
    map<int, core::Rep> data;
    for (int m = 0; m <= MAXM; m++) {
        LMat B = n5::Lm(m), Bi = n5::Lminv(m);
        auto img = core::image(SH[m], m);
        int ker = SH[m].size() / img.size();
        auto ov = core::orbits(n5::subs(), img, apS);
        auto oe = core::orbits(n5::edges(), img, [&](const CMat& M, const pair<Sub, Sub>& e) {
            return make_pair(apS(M, e.first), apS(M, e.second));
        });
        auto ot = core::orbits(n5::tris(), img, [&](const CMat& M, const array<Sub, 3>& t) {
            return array<Sub, 3>{apS(M, t[0]), apS(M, t[1]), apS(M, t[2])};
        });
        log(cm::fmt(
            "rep L_%d: |stab_H| = %zu, image %zu, kernel %d; link orbits: %zu vertices, %zu edges, %zu triangles", m,
            SH[m].size(), img.size(), ker, ov.size(), oe.size(), ot.size()));
        core::Rep R;
        R.stab = SH[m];
        map<int, int> spec;
        for (auto& o : ov) {
            core::OrbitRec rec;
            rec.orbit = o;
            rec.srep = *min_element(o.begin(), o.end(), core::sub_less);
            rec.dim = lat::dim(rec.srep);
            LMat Lam = B * lat::BW(rec.srep, 4);
            rec.stab = se::stab(Lam).size();
            cm::check(O2L.count(rec.stab), "unexpected stabilizer order");
            rec.level = O2L[rec.stab];
            if (rec.level <= MAXM) {
                auto Tr = se::transporters(Lam, n5::Lm(rec.level));
                cm::check((int)Tr.size() == rec.stab, "transporter set is not a coset of the stabilizer");
                sort(Tr.begin(), Tr.end(), [](const LMat& a, const LMat& b) {
                    bool fa = core::fixes_end(a), fb = core::fixes_end(b);
                    if (fa != fb) return fa;
                    return core::canon_less(a, b);
                });  // P_H first, then core::canon_less
                rec.h = Tr[0];
                rec.has_h = true;
                cm::check(lat::key(rec.h * Lam) == lat::key(n5::Lm(rec.level)), "transporter");
                cm::check(lat::link_vertex(n5::Lminv(rec.level) * rec.h * B, rec.image_sub),
                          "image is not a link vertex");
                rec.ntransp = Tr.size();
                for (auto& g : Tr) rec.in_PH += core::fixes_end(g);
            }
            spec[rec.stab] += o.size();
            log(cm::fmt(
                "   orbit size %2zu dim %d: |stab_H(u)| = %5d -> level %d; transporters %s, in P_H %s; lands on dim %s of Link(L_%d)",
                o.size(), rec.dim, rec.stab, rec.level, rec.has_h ? to_string(rec.ntransp).c_str() : "None",
                rec.has_h ? to_string(rec.in_PH).c_str() : "None",
                rec.has_h ? to_string(lat::dim(rec.image_sub)).c_str() : "None", rec.level));
            R.orbits.push_back(rec);
        }
        log(cm::fmt("   spectrum of Link(L_%d): %s", m, cm::mapstr(spec).c_str()));
        data[m] = R;
        core::write("n5_core_links.txt", data);
    }
    log("done");
}
