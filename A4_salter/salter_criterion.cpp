// (C15) The extension criterion. Appendix A of the dissertation; see README.md.
// salter_criterion: the criterion of Lemma 12.2 (salter.hpp) applied to the elements of Cooper and Long that the text uses:
//   salter_criterion 4 3   theta_3 (Cooper and Long's u of order 6, [CL2, Corollary 2.6]) lies in U_4(3); theta_3(1) lies in
//                    S_4 and -theta_3(1) does not, so the multiples of theta_3 in A+ are the t^k theta_3, and none of
//                    them satisfies (E)                                                          (Section 12.4)
//   salter_criterion 4 5   theta_5 (Cooper and Long's beta_2 of order 4 [CL2]) lies in U_4(5), and no multiple c theta_5(1),
//                    c in F_5^x, lies in the image of S_4 at t = 1                                (Section 12.3)
#include "salter.hpp"
using namespace std;
using namespace fp;
static P poly(const string& txt) {  // "2 + t + t^2" -> exponent of t -> coefficient mod p
    P d;
    string s;
    for (char c : txt)
        if (c != ' ') s += c;
    stringstream ss(s);
    string term;
    while (getline(ss, term, '+')) {
        int c, e;
        size_t k = term.find('t');
        if (k != string::npos) {
            c = k ? stoi(term.substr(0, k)) : 1;
            e = k + 1 < term.size() ? stoi(term.substr(k + 2)) : 1;
        } else {
            c = stoi(term);
            e = 0;
        }
        d = add(d, mono(e, c));
    }
    return d;
}
int main(int argc, char** argv) {
    cm::check(argc == 3, "usage: salter_criterion 4 3 | 4 5");
    cm::chdir_data(argv[0]);
    int n = atoi(argv[1]);
    fp::p = atoi(argv[2]);
    int m = n - 1;
    map<pair<int, int>, pair<string, vector<vector<string>>>> CL{
        {{4, 3},
         {"theta_3",
          {{"2 + t + t^2", "2 + t^2", "2 + 2t + 2t^2"},
           {"2 + 2t^2", "2 + t + 2t^2", "2 + t + t^2"},
           {"2 + t", "2 + t", "2 + 2t"}}}},
        {{4, 5},
         {"theta_5",
          {{"4", "1 + 2t + 2t^2", "3 + t"}, {"1 + t", "4 + 2t", "2 + 2t"}, {"1", "4 + 3t + 4t^2", "2 + 2t"}}}}};
    if (!CL.count({n, p})) {
        fprintf(stderr, "usage: salter_criterion 4 3 | 4 5\n");
        return 1;
    }
    auto& [name, rows] = CL[{n, p}];
    M ht = zeros(m, m);
    for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++) ht[i][j] = poly(rows[i][j]);
    M hs = t_to_s(ht), Jred = Jsq(m);
    printf("%s: unitary for the Squier form, h^* J h = J: %s\n", name.c_str(),
           eq(mat_mul(mat_mul(conjT(hs), Jred), hs), Jred) ? "True" : "False");
    auto S = sn_image(n);
    CM v1 = at1(hs);
    vector<int> inS;
    for (int c = 1; c < p; c++)
        if (S.count(cscal(c, v1))) inS.push_back(c);
    printf("%s(1) = %s ; |S_%d-image at t = 1| = %zu ; multipliers c in F_%d^x with c %s(1) in the S_%d-image: %s\n",
           name.c_str(), cmstr(v1).c_str(), n, S.size(), p, name.c_str(), n, cm::vecstr(inS).c_str());
    salter::Criterion C(n);
    vector<pair<string, int>> out, outA;
    auto bump = [](vector<pair<string, int>>& v, const string& k) {
        for (auto& x : v)
            if (x.first == k) {
                x.second++;
                return;
            }
        v.push_back({k, 1});
    };
    for (int c = 1; c < p; c++)
        for (int k = 0; k < 2 * n; k++) {
            M hk = ht;
            for (auto& r : hk)
                for (auto& e : r) e = shift(scal(c, e), k);
            string r = C.extends(hk);
            bump(out, r);
            if (find(inS.begin(), inS.end(), c) != inS.end()) bump(outA, r);
        }
    auto ds = [](const vector<pair<string, int>>& v) {
        string s = "{";
        for (size_t i = 0; i < v.size(); i++) s += (i ? ", '" : "'") + v[i].first + "': " + to_string(v[i].second);
        return s + "}";
    };
    printf("criterion for all multiples c t^k %s, c in F_%d^x, 0 <= k < %d: %s\n", name.c_str(), p, 2 * n,
           ds(out).c_str());
    printf("criterion for the multiples in A+ (c in %s): %s\n", cm::vecstr(inS).c_str(), ds(outA).c_str());
    bool satE = false, in = false;
    for (auto& x : outA)
        if (x.first == "norm fails" || x.first == "A(1) not a permutation" || x.first == "IN") satE = true;
    for (auto& x : out)
        if (x.first == "IN") in = true;
    printf("some multiple in A+ satisfies (E): %s ; some multiple lies in Salter's target: %s\n",
           satE ? "True" : "False", in ? "True" : "False");
}
