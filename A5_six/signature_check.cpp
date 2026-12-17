// (C19) The energy argument (Section 15.3). Appendix A of the dissertation; see README.md.
// signature_check: (6,2): organize the admissible splitting types by their combinatorial signature
//   sigma(a) = (equal consecutive entries, consecutive gaps equal to 1, class of every pair sum a_i+a_j: >=0 / =-1 /
//     <=-2),
// which determines the admissible M (Lemma 15.4), the automorphism action and the threshold pattern of the local
// formula.  For every signature class and every admissible M-orbit (canonical representative = least M in the orbit),
// check at all points of the class with spread <= S that (i) the position-wise shift delta = a_W - a of every label W
// is the same (gap independence), (ii) the classification of W (lower / equal / higher energy) is the same, and (iii)
// conditions (a) and (b) hold. Usage: signature_check S
#include "local_core.h"
int main(int argc, char** argv) {
    if (argc != 2) {
        fprintf(stderr, "usage: signature_check S\n");
        return 1;
    }
    NN = Nform();
    build_subspaces();
    int S = atoi(argv[1]);
    int n = subsMask.size();
    struct Rec {
        vector<int> a0;
        map<pair<uint32_t, int>, pair<vector<int>, int>> data;
        int npts = 0;
        bool okAB = true;
        set<vector<int>> pts;
    };
    map<string, Rec> classes;
    long pts = 0, incons = 0, failAB = 0;
    for (int a1 = -1; a1 <= S; a1++)
        for (int a2 = a1 - S; a2 <= a1; a2++)
            for (int a3 = a1 - S; a3 <= a2; a3++)
                for (int a4 = a1 - S; a4 <= a3; a4++) {
                    int a5 = -5 - a1 - a2 - a3 - a4;
                    if (a5 > a4 || a1 - a5 > S) continue;
                    vector<int> a = {a1, a2, a3, a4, a5};
                    if (a3 > -1 || a2 + a4 > -1 || a1 + a5 > -1) continue;
                    int Ev = energy(a);
                    if (Ev < 6) continue;
                    string sg = signature(a);
                    MOrbits O = admissible_orbits(a);
                    if (O.reps.empty()) continue;
                    pts++;
                    Rec& R = classes[sg];
                    bool first = (R.npts == 0);
                    if (first) R.a0 = a;
                    R.npts++;
                    R.pts.insert(a);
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
                            int cls = (E < Ev ? -1 : (E == Ev ? 0 : 1));
                            auto key = make_pair(q, s);
                            if (first) {
                                R.data[key] = {d, cls};
                            } else {
                                auto it = R.data.find(key);
                                if (it == R.data.end() || it->second.first != d || it->second.second != cls) {
                                    incons++;
                                    if (incons <= 10) {
                                        printf(
                                            "inconsistency in class %s: a0=(%d,%d,%d,%d,%d) a=(%d,%d,%d,%d,%d) M=%07x W=%d\n",
                                            sg.c_str(), R.a0[0], R.a0[1], R.a0[2], R.a0[3], R.a0[4], a[0], a[1], a[2],
                                            a[3], a[4], q, s);
                                    }
                                }
                            }
                        }
                        // conditions (a) and (b)
                        LinkCheck c = link_conditions(En, Ev);
                        if (!(c.a && c.b)) {
                            failAB++;
                            R.okAB = false;
                            printf("condition failure: a=(%d,%d,%d,%d,%d) M=%07x (a) %d (b) %d\n", a[0], a[1], a[2],
                                   a[3], a[4], q, (int)c.a, (int)c.b);
                        }
                    }
                }
    // recession analysis: steps r1 = (1,0,0,0,-1), r2 = (1,1,0,-1,-1) keep a_1+a_5, a_2+a_4, a_3
    vector<vector<int>> steps = {{1, 0, 0, 0, -1}, {1, 1, 0, -1, -1}};
    long slopeFail = 0;
    int incomplete = 0;
    for (auto& kv : classes) {
        Rec& R = kv.second;
        auto add = [&](const vector<int>& p, const vector<int>& r, int sg) {
            vector<int> q(5);
            for (int i = 0; i < 5; i++) q[i] = p[i] + sg * r[i];
            return q;
        };
        int maxMinSpread = -1000;
        vector<char> used(2, 0);
        for (auto& p : R.pts) {
            bool minimal = true;
            for (int k = 0; k < 2; k++) {
                if (R.pts.count(add(p, steps[k], -1))) minimal = false;
                if (R.pts.count(add(p, steps[k], 1))) used[k] = 1;
            }
            if (minimal) maxMinSpread = max(maxMinSpread, p[0] - p[4]);
        }
        bool inc = (maxMinSpread > S - 4);
        if (inc) incomplete++;
        int cf = 0;
        for (auto& d : R.data) {
            const vector<int>& delta = d.second.first;
            int cls = d.second.second;
            for (int k = 0; k < 2; k++) {
                if (!used[k]) continue;
                int sl = 0;
                for (int i = 0; i < 5; i++) sl += 2 * delta[i] * steps[k][i];
                bool ok = (cls < 0 ? sl <= 0 : (cls == 0 ? sl == 0 : sl >= 0));
                if (!ok) cf++;
            }
        }
        slopeFail += cf;
        printf("  class %s: %d points, minimal points up to spread %d%s, steps %s%s, slope incompatibilities %d\n",
               kv.first.c_str(), R.npts, maxMinSpread, inc ? " (NEAR THE BOUND)" : "", used[0] ? "r1 " : "",
               used[1] ? "r2" : "", cf);
    }
    printf("recession check: %d classes with minimal points near the bound, %ld slope incompatibilities\n", incomplete,
           slopeFail);
    int multi = 0;
    for (auto& kv : classes)
        if (kv.second.npts > 1) multi++;
    printf(
        "spread <= %d: %ld admissible types with E >= 6 in %zu signature classes (%d with more than one point); inconsistencies %ld; (a)/(b) failures %ld\n",
        S, pts, classes.size(), multi, incons, failAB);

    return 0;
}
