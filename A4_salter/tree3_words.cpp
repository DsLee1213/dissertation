// (C12) Three strands (Example 11.5). Appendix A of the dissertation; see README.md.
// tree3_words: (3,2): the generators of H_3(2) from the quotient computation of tree3, expressed as braid words: a
// breadth-first search over words in s1, s2, S1 = s1^-1, S2 = s2^-1 (fullness of beta_3 modulo 2).
#include "tree3.hpp"
using namespace std;
using namespace fp;
int main(int, char** argv) {
    cm::chdir_data(argv[0]);
    fp::p = 2;
    Tree3 Q = tree3_quotient(30, false);
    vector<M> gs{burau_s(3, 1), burau_s(3, 2)};
    gs.push_back(inverse(gs[0]));
    gs.push_back(inverse(gs[1]));
    vector<string> names{"s1", "s2", "S1", "S2"};
    printf("n=3 p=2: transporter consistent with stab_H at [I]\n");
    vector<string> tkeys;
    for (auto& g : Q.gens) {
        string k = key(norm(g));
        if (find(tkeys.begin(), tkeys.end(), k) == tkeys.end()) tkeys.push_back(k);
    }
    map<string, string> seen{{key(norm(eye(2))), ""}};
    vector<pair<M, string>> fr{{eye(2), ""}};
    int L = 0;
    for (L = 1; L <= 12; L++) {
        vector<pair<M, string>> nf;
        for (auto& [Mx, w] : fr)
            for (int i = 0; i < 4; i++) {
                M X = norm(mat_mul(Mx, gs[i]));
                string kx = key(X);
                if (seen.count(kx)) continue;
                seen[kx] = w + names[i] + " ";
                nf.push_back({X, w + names[i] + " "});
            }
        fr = nf;
        bool all = true;
        for (auto& k : tkeys)
            if (!seen.count(k)) all = false;
        if (all) break;
    }
    printf("word length searched: %d; distinct elements: %zu\n", L, seen.size());
    for (size_t i = 0; i < tkeys.size(); i++)
        printf("generator %zu: %s\n", i, seen.count(tkeys[i]) ? seen[tkeys[i]].c_str() : "NOT FOUND");
}
