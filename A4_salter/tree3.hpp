// (C12) Three strands (Example 11.5). Appendix A of the dissertation; see README.md.
// The quotient of the tree of H_3(p) by certified transporters (used by tree3 and tree3_words).
#pragma once
#include "../lib/fp.hpp"
struct Edge3 {
    int from, to;
    bool has;
    fp::M T;
};
struct Tree3 {
    std::vector<fp::M> gens, stab0;
    std::vector<Edge3> edges;
    int types = 0;
};
inline Tree3 tree3_quotient(int maxrep, bool verbose) {
    using namespace fp;
    cm::Timer T0;
    const int m = 2;
    Tree3 Q;
    M I2 = eye(2);
    cm::check(transporter(I2, I2).size() == stab_H(I2).size(), "transporter/stab mismatch");
    if (verbose) {
        printf("n=3 p=%d: transporter consistent with stab_H at [I]\n", p);
        fflush(stdout);
    }
    std::vector<std::pair<M, std::vector<M>>> reps;
    reps.push_back({I2, stab_H(I2)});
    Q.stab0 = reps[0].second;
    for (auto& g : reps[0].second) Q.gens.push_back(g);
    std::deque<int> queue{0};
    auto subs = subspaces(m);
    while (!queue.empty()) {
        int vi = queue.front();
        queue.pop_front();
        M Lam = reps[vi].first;
        for (auto& W : subs) {
            M Lw = mat_mul(Lam, BW(W, m));
            int idx = -1;
            M Tr;
            for (size_t r = 0; r < reps.size() && idx < 0; r++) {
                auto t = transporter(Lw, reps[r].first, 1);
                if (!t.empty()) {
                    idx = r;
                    Tr = t[0];
                }
            }
            if (idx < 0) {
                if ((int)reps.size() >= maxrep) {
                    if (verbose) printf("   rep limit reached\n");
                    queue.clear();
                    break;
                }
                reps.push_back({Lw, stab_H(Lw)});
                idx = reps.size() - 1;
                queue.push_back(idx);
                for (auto& g : reps[idx].second) Q.gens.push_back(g);
                Q.edges.push_back({vi, idx, false, M()});
                if (verbose)
                    printf("   new vertex type #%d: |stab_H| = %zu (from #%d) (%.0fs)\n", idx, reps[idx].second.size(),
                           vi, T0.sec());
            } else {
                Q.edges.push_back({vi, idx, true, Tr});
                Q.gens.push_back(Tr);
            }
        }
    }
    Q.types = reps.size();
    if (verbose) {
        printf("vertex types: %zu; edges recorded: %zu; generators: %zu (%.0fs)\n", reps.size(), Q.edges.size(),
               Q.gens.size(), T0.sec());
        fflush(stdout);
    }
    return Q;
}
