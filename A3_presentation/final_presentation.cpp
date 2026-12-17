// (C9) The presentations P_1 and P_0. Appendix A of the dissertation; see README.md.
// final_presentation: reads the relators left by the Tietze moves (cog_tietze_M0.txt, cog_tietze_M1.txt from
// cog_presentation), takes each up to cyclic rotation and inversion (the least rotation of the word or of its inverse,
// with a < b and x^-1 < x), sorts them by length, and writes P_0 and P_1 in the format of data/presentation.txt: each
// relator with its braid word and the scalar t^k I to which the braid word evaluates under beta_5 (checked exactly; the
// exponent sum of the braid word is 4k). If data/presentation.txt exists, the result is compared with it (and written
// to presentation_regen.txt if different).
#include "presentation_format.hpp"
using namespace std;
using namespace f2;
static string canon(const string& w0) {  // free and cyclic reduction, then the least rotation of w or w^-1
    auto inv = [](char c) { return (char)(islower(c) ? toupper(c) : tolower(c)); };
    string w;
    for (char c : w0) {
        if (!w.empty() && w.back() == inv(c))
            w.pop_back();
        else
            w += c;
    }
    size_t a = 0, b = w.size();
    while (b - a >= 2 && w[a] == inv(w[b - 1])) {
        a++;
        b--;
    }
    w = w.substr(a, b - a);
    if (w.empty()) return w;
    auto rank = [](char c) {
        return c == 'A' ? 0 : c == 'a' ? 1 : c == 'B' ? 2 : 3;
    };  // (a,-1) < (a,1) < (b,-1) < (b,1)
    auto less_ = [&](const string& x, const string& y) {
        for (size_t i = 0; i < min(x.size(), y.size()); i++)
            if (x[i] != y[i]) return rank(x[i]) < rank(y[i]);
        return x.size() < y.size();
    };
    string wi;
    for (auto it = w.rbegin(); it != w.rend(); ++it) wi += inv(*it);
    string best;
    bool have = false;
    for (const string& u : {w, wi})
        for (size_t i = 0; i < u.size(); i++) {
            string r = u.substr(i) + u.substr(0, i);
            if (!have || less_(r, best)) {
                best = r;
                have = true;
            }
        }
    return best;
}
int main(int, char** argv) {
    cm::chdir_data(argv[0]);
    auto rank = [](char c) { return c == 'A' ? 0 : c == 'a' ? 1 : c == 'B' ? 2 : 3; };
    vector<string> lines;
    vector<vector<string>> P(2);
    for (int M = 0; M < 2; M++) {
        ifstream in(cm::fmt("cog_tietze_M%d.txt", M));
        cm::check((bool)in, cm::fmt("missing cog_tietze_M%d.txt (run cog_presentation %d first)", M, M));
        size_t k;
        in >> k;
        set<string> S;
        for (size_t i = 0; i < k; i++) {
            string w;
            in >> w;
            string c = canon(w);
            if (!c.empty()) S.insert(c);
        }
        vector<string> rels(S.begin(), S.end());
        sort(rels.begin(), rels.end(), [&](const string& x, const string& y) {
            if (x.size() != y.size()) return x.size() < y.size();
            for (size_t i = 0; i < x.size(); i++)
                if (x[i] != y[i]) return rank(x[i]) < rank(y[i]);
            return false;
        });
        lines.push_back(cm::fmt("=== presentation P_%d = pi_1 of the complex of groups over Q_%d ===", M, M));
        lines.push_back("generators: a = delta = s1 s2 s3 s4 (order 5 mod center),  b = s1^-1  (s_i = sigma_i)");
        lines.push_back(cm::fmt("%zu relators (up to cyclic rotation and inversion):", rels.size()));
        for (auto& w : rels) {
            auto bw = pf::braid_of(w);
            LMat X = pf::burau_word(bw);
            int k2;
            cm::check(f2::is_scalar(X, &k2), "relator is not a scalar matrix");
            int ws = 0;
            for (auto& l : bw) ws += l.second;
            cm::check(ws == 4 * k2, "exponent sum");
            lines.push_back(cm::fmt("   %-60s  = braid  %s   (Burau image t^%d I)", pf::fmt_ab(w).c_str(),
                                    pf::fmt_braid(bw).c_str(), k2));
        }
        lines.push_back("");
        P[M] = rels;
        printf("P_%d: %zu relators after Tietze moves, %zu up to cyclic rotation and inversion; lengths %s\n", M,
               (size_t)k, rels.size(),
               [&] {
                   vector<int> L;
                   for (auto& w : rels) L.push_back(w.size());
                   return cm::vecstr(L).substr(0, 120);
               }()
                   .c_str());
    }
    bool sub = true;
    set<string> S1(P[1].begin(), P[1].end());
    for (auto& w : P[0]) sub &= S1.count(w) > 0;
    printf("every relator of P_0 is a relator of P_1: %s\n", sub ? "True" : "False");
    {
        vector<string> R16;
        ifstream a("relators_P0_R.txt");
        string w;
        while (a >> w) R16.push_back(w);
        bool p0 = R16.size() == 16;
        for (size_t i = 0; p0 && i < 14; i++) p0 = i < P[0].size() && canon(R16[i]) == P[0][i];
        printf(
            "relators_P0_R.txt: lines 1-14 are r_1, ..., r_14 = P_0 in this order: %s ; line 15 (R, length %zu) is a relator of P_1: %s\n",
            p0 ? "True" : "False", R16.size() > 14 ? R16[14].size() : (size_t)0,
            R16.size() > 14 && S1.count(canon(R16[14])) ? "True" : "False");
    }
    string text;
    for (size_t i = 0; i < lines.size(); i++) {
        if (i) text += "\n";
        text += lines[i];
    }
    ifstream old("presentation.txt");
    if (!old) {
        ofstream("presentation.txt") << text;
        printf("wrote presentation.txt\n");
    } else {
        stringstream ss;
        ss << old.rdbuf();
        bool same = ss.str() == text;
        printf("identical to data/presentation.txt: %s\n", same ? "True" : "False");
        if (!same) {
            ofstream("presentation_regen.txt") << text;
            printf("wrote presentation_regen.txt\n");
        }
    }
}
