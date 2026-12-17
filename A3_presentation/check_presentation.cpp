// (C9) The presentations P_1 and P_0. Appendix A of the dissertation; see README.md.
// check_presentation: independent check of data/presentation.txt.  For every relator line, the braid word is evaluated
// under the Burau representation over F_2[t, t^-1] and must be the scalar t^k I recorded in the line, and the (a,b)-word,
// evaluated with a = beta_5(s1 s2 s3 s4) and b = beta_5(s1)^-1, must agree with the braid word modulo scalars.
#include "../lib/f2.hpp"
using namespace std;
using namespace f2;
static LMat evalbraid(const string& s) {
    LMat M = eye(4);
    stringstream ss(s);
    string tok;
    while (ss >> tok) {
        smatch mo;
        cm::check(regex_match(tok, mo, regex("s(\\d)(\\^(-?\\d+))?")), "braid token " + tok);
        int i = stoi(mo[1]), e = mo[3].matched ? stoi(mo[3]) : 1;
        LMat g = e > 0 ? burau(5, i) : burau_inv(5, i);
        for (int k = 0; k < abs(e); k++) M = M * g;
    }
    return M;
}
static LMat evalab(const string& s) {
    LMat A = norm(word(5, {1, 2, 3, 4})), Ai = norm(word(5, {-4, -3, -2, -1})), B = norm(burau_inv(5, 1)),
         Bi = norm(burau(5, 1)), M = eye(4);
    stringstream ss(s);
    string tok;
    static const regex EXP("\\^(-?\\d+)");
    while (ss >> tok) {
        char base = tok[0];
        int e = 1;
        for (sregex_iterator it(tok.begin() + 1, tok.end(), EXP), end; it != end; ++it) e *= stoi((*it)[1]);
        const LMat& g = base == 'a' ? (e > 0 ? A : Ai) : (e > 0 ? B : Bi);
        for (int k = 0; k < abs(e); k++) M = norm(M * g);
    }
    return M;
}
int main(int, char** argv) {
    cm::chdir_data(argv[0]);
    ifstream in("presentation.txt");
    cm::check((bool)in, "missing presentation.txt");
    string ln, cur;
    int tot = 0, ok = 0, okab = 0;
    vector<pair<string, int>> sec;
    while (getline(in, ln)) {
        if (ln.rfind("===", 0) == 0) {
            smatch mo;
            regex_search(ln, mo, regex("P_(\\d)"));
            sec.push_back({"P_" + string(mo[1]), 0});
            continue;
        }
        size_t p = ln.find("= braid");
        if (p == string::npos) continue;
        string ab = ln.substr(0, p), rest = ln.substr(p + 7);
        size_t q = rest.find("(Burau image");
        string braid = rest.substr(0, q);
        smatch mo;
        bool claimed = regex_search(rest, mo, regex("t\\^(-?\\d+)"));
        LMat X = evalbraid(braid);
        int k;
        bool sc = f2::is_scalar(X, &k);
        tot++;
        sec.back().second++;
        if (sc && claimed && stoi(mo[1]) == k) ok++;
        if (norm(evalab(ab)) == norm(X)) okab++;
    }
    string per;
    for (auto& [s, n] : sec) per += (per.empty() ? "" : ", ") + s + " " + to_string(n);
    printf(
        "relators checked: %d ; braid word is a scalar t^k matching the file: %d ; (a,b)-word agrees with braid word: %d ; per section: %s\n",
        tot, ok, okab, per.c_str());
    cm::check(tot == ok && tot == okab, "presentation.txt");
}
