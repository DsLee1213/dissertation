// (C19) The energy argument (Section 15.3). Appendix A of the dissertation; see README.md.
// far_check: (6,2): the checks of Proposition 15.5 at far points.  For every signature class with spread <= S (see
// signature_check), compare each minimal point with far points of the class (the comment before main gives them); the
// signature, the shifts and classifications of all labels, and conditions (a), (b) must agree.  Usage: far_check S
#include "local_core.h"
// far_check: for every signature class found with spread <= S, take every minimal point p and the far points
// p + m r (r a recession step of the class, m in {20,45}) and p + 20 r1 + 33 r2 (if both steps occur); check that the far point
// has the same signature, the same shift and classification of every (M-orbit, label), and satisfies (a) and (b).
int main(int argc, char** argv) {
    if (argc != 2) {
        fprintf(stderr, "usage: far_check S\n");
        return 1;
    }
    NN = Nform();
    build_subspaces();
    int S = atoi(argv[1]);
    int n = subsMask.size();
    struct Rec {
        vector<int> a0;
        map<pair<uint32_t, int>, pair<vector<int>, int>> data;
        set<vector<int>> pts;
    };
    map<string, Rec> classes;
    auto analyse = [&](const vector<int>& a, map<pair<uint32_t, int>, pair<vector<int>, int>>& out, bool& okAB) {
        MOrbits O = admissible_orbits(a);
        int Ev = energy(a);
        okAB = true;
        for (uint32_t q : O.reps) {
            int M[5][5];
            mask_to_mat(q, M);
            vector<int> En(n);
            for (int s = 0; s < n; s++) {
                vector<int> aw = predict(a, M, subsBasis[s]);
                vector<int> d(5);
                for (int i = 0; i < 5; i++) d[i] = aw[i] - a[i];
                int E = energy(aw);
                En[s] = E;
                out[{q, s}] = {d, (E < Ev ? -1 : (E == Ev ? 0 : 1))};
            }
            LinkCheck c = link_conditions(En, Ev);
            if (!(c.a && c.b)) okAB = false;
        }
    };
    for (int a1 = -1; a1 <= S; a1++)
        for (int a2 = a1 - S; a2 <= a1; a2++)
            for (int a3 = a1 - S; a3 <= a2; a3++)
                for (int a4 = a1 - S; a4 <= a3; a4++) {
                    int a5 = -5 - a1 - a2 - a3 - a4;
                    if (a5 > a4 || a1 - a5 > S) continue;
                    vector<int> a = {a1, a2, a3, a4, a5};
                    if (a3 > -1 || a2 + a4 > -1 || a1 + a5 > -1) continue;
                    if (energy(a) < 6) continue;
                    if (admissible_orbits(a).reps.empty()) continue;
                    string sg = signature(a);
                    Rec& R = classes[sg];
                    if (R.pts.empty()) {
                        R.a0 = a;
                        bool ok;
                        analyse(a, R.data, ok);
                    }
                    R.pts.insert(a);
                }
    vector<vector<int>> steps = {{1, 0, 0, 0, -1}, {1, 1, 0, -1, -1}};
    long farpts = 0, sigbad = 0, databad = 0, abbad = 0;
    for (auto& kv : classes) {
        Rec& R = kv.second;
        vector<char> used(2, 0);
        vector<vector<int>> minimal;
        auto add = [&](const vector<int>& p, const vector<int>& r, int m) {
            vector<int> q(5);
            for (int i = 0; i < 5; i++) q[i] = p[i] + m * r[i];
            return q;
        };
        for (auto& p : R.pts) {
            bool mn = true;
            for (int k = 0; k < 2; k++) {
                if (R.pts.count(add(p, steps[k], -1))) mn = false;
                if (R.pts.count(add(p, steps[k], 1))) used[k] = 1;
            }
            if (mn) minimal.push_back(p);
        }
        for (auto& p : minimal) {
            vector<vector<int>> fars;
            for (int k = 0; k < 2; k++)
                if (used[k])
                    for (int m : {20, 45}) fars.push_back(add(p, steps[k], m));
            if (used[0] && used[1]) fars.push_back(add(add(p, steps[0], 20), steps[1], 33));
            for (auto& f : fars) {
                farpts++;
                if (signature(f) != kv.first) {
                    sigbad++;
                    continue;
                }
                map<pair<uint32_t, int>, pair<vector<int>, int>> d;
                bool ok;
                analyse(f, d, ok);
                if (!ok) abbad++;
                if (d != R.data) databad++;
            }
        }
        printf("  class %s: %zu minimal points, steps %s%s\n", kv.first.c_str(), minimal.size(), used[0] ? "r1 " : "",
               used[1] ? "r2" : "");
    }
    printf("far points %ld: signature changes %ld, shift/classification differences %ld, (a)/(b) failures %ld\n",
           farpts, sigbad, databad, abbad);
    return 0;
}
