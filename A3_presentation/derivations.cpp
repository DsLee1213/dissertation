// (C10) Propositions 17.2 and 17.3. Appendix A of the dissertation; see README.md.
// derivations: the derivations in the proof of Proposition 17.3.  The relators r_1..r_14, R, R' are read from
// relators_P0_R.txt (letters a, b and A = a^-1, B = b^-1).  r_3 = r_1 r_2 is checked as an identity of words.  Starting
// from the established set {r_1, r_2, r_4, R, R'}, each remaining relator is reduced to the empty word by substitutions
// in cyclic words: if the cyclic word reads xy and xz is a cyclic permutation of an established relator or of its
// inverse, then xy is replaced by z^-1 y (conjugate modulo that relator).  The search is best-first by length, allows
// the length to grow by at most 0 (then 2) over the starting length, and stops after 200000 words.  A relator, once
// derived, is established; passes are repeated until nothing changes.  Every step of every derivation found is
// re-checked independently, and the established relators used are reported.
#include "../lib/common.hpp"
using namespace std;
static char sw(char c) { return islower(c) ? toupper(c) : tolower(c); }
static string inv(const string& w) {
    string r;
    for (auto it = w.rbegin(); it != w.rend(); ++it) r += sw(*it);
    return r;
}
static string fred(const string& w) {
    string s;
    for (char c : w) {
        if (!s.empty() && s.back() == sw(c))
            s.pop_back();
        else
            s += c;
    }
    return s;
}
static string cred(string w) {
    w = fred(w);
    while (w.size() >= 2 && w[0] == sw(w.back())) w = w.substr(1, w.size() - 2);
    return w;
}
static string canon(const string& w0) {  // least rotation of the cyclically reduced word or of its inverse
    string w = cred(w0);
    if (w.empty()) return w;
    string best = w;
    for (const string& x : {w, inv(w)})
        for (size_t i = 0; i < x.size(); i++) best = min(best, x.substr(i) + x.substr(0, i));
    return best;
}
static set<string> rotations(const string& r) {
    set<string> o;
    for (const string& x : {r, inv(r)})
        for (size_t i = 0; i < x.size(); i++) o.insert(x.substr(i) + x.substr(0, i));
    return o;
}
struct Step {
    size_t i, k;
    string rep, x;
};
struct PathStep {
    string prev;
    Step s;
    string next;
};
static bool derive_path(const string& target, const vector<string>& others, int slack, size_t maxstates,
                        vector<PathStep>& path) {
    map<string, vector<pair<string, string>>> rules;
    for (auto& r : others)
        for (auto& x : rotations(r))
            for (size_t k = 1; k < x.size(); k++) {
                string u = x.substr(0, k), v = x.substr(k);
                if ((int)v.size() <= (int)u.size() + slack) rules[u].push_back({inv(v), x});
            }
    size_t maxu = 0;
    for (auto& [u, _] : rules) maxu = max(maxu, u.size());
    string start = canon(target);
    size_t lim = start.size() + slack;
    unordered_map<string, pair<string, Step>> par;
    par[start] = {"\x01", {}};
    priority_queue<pair<size_t, string>, vector<pair<size_t, string>>, greater<>> pq;
    pq.push({start.size(), start});
    while (!pq.empty() && par.size() < maxstates) {
        string w = pq.top().second;
        pq.pop();
        if (w.empty()) {
            vector<PathStep> rev;
            string cur = w;
            while (par[cur].first != "\x01") {
                auto& [prev, st] = par[cur];
                rev.push_back({prev, st, cur});
                cur = prev;
            }
            path.assign(rev.rbegin(), rev.rend());
            return true;
        }
        size_t n = w.size();
        string ww = w + w;
        for (size_t i = 0; i < n; i++)
            for (size_t k = 1; k <= min(maxu, n); k++) {
                auto it = rules.find(ww.substr(i, k));
                if (it == rules.end()) continue;
                string rest = ww.substr(i + k, n - k);
                for (auto& [rep, x] : it->second) {
                    string nw = canon(rep + rest);
                    if (nw.size() <= lim && !par.count(nw)) {
                        par[nw] = {w, {i, k, rep, x}};
                        pq.push({nw.size(), nw});
                    }
                }
            }
    }
    return false;
}
// independent check of one substitution step
static set<string> cyc_class(string w) {
    w = fred(w);
    while (w.size() > 1 && w[0] == sw(w.back())) w = fred(w.substr(1, w.size() - 2));
    set<string> o;
    if (w.empty()) {
        o.insert("");
        return o;
    }
    for (size_t i = 0; i < w.size(); i++) o.insert(w.substr(i) + w.substr(0, i));
    return o;
}
static bool check_step(const PathStep& p, const vector<string>& relset) {
    string rot = p.prev.substr(p.s.i) + p.prev.substr(0, p.s.i);
    string u = rot.substr(0, p.s.k), rest = rot.substr(p.s.k), v = p.s.x.substr(p.s.k);
    if (p.s.x.substr(0, p.s.k) != u || p.s.rep != inv(v)) return false;
    bool isrot = false;
    for (auto& r : relset)
        if (rotations(r).count(p.s.x)) isrot = true;
    if (!isrot) return false;
    auto c = cyc_class(p.s.rep + rest);
    return cyc_class(p.next) == c || cyc_class(inv(p.next)) == c;
}
int main(int, char** argv) {
    cm::chdir_data(argv[0]);
    vector<string> W;
    {
        ifstream in("relators_P0_R.txt");
        string w;
        while (in >> w) W.push_back(w);
    }
    cm::check(W.size() == 16, "relators_P0_R.txt has 16 relators");
    printf("r_3 = r_1 r_2 as words: %s\n", W[2] == W[0] + W[1] ? "True" : "False");
    set<int> known{0, 1, 3, 14, 15};
    vector<int> todo;
    for (int i = 0; i < 16; i++)
        if (!known.count(i)) todo.push_back(i);
    size_t maxsteps = 0;
    bool prog = true;
    while (!todo.empty() && prog) {
        prog = false;
        for (int i : vector<int>(todo)) {
            vector<string> rel;
            for (int j : known) rel.push_back(W[j]);
            vector<PathStep> path;
            bool ok = derive_path(W[i], rel, 0, 200000, path) || derive_path(W[i], rel, 2, 200000, path);
            if (!ok) continue;
            for (auto& p : path) cm::check(check_step(p, rel), "derivation step");
            auto c0 = cyc_class(path[0].prev);
            cm::check(c0 == cyc_class(W[i]) || c0 == cyc_class(inv(W[i])), "derivation start");
            set<int> used;
            for (auto& p : path)
                for (int j : known)
                    if (rotations(W[j]).count(p.s.x)) used.insert(j + 1);
            printf("relator %d: %zu steps, uses %s\n", i + 1, path.size(), cm::vecstr(used).c_str());
            fflush(stdout);
            maxsteps = max(maxsteps, path.size());
            known.insert(i);
            todo.erase(find(todo.begin(), todo.end(), i));
            prog = true;
        }
    }
    vector<int> und;
    for (int i : todo) und.push_back(i + 1);
    printf("underived: %s ; longest derivation: %zu steps\n", cm::vecstr(und).c_str(), maxsteps);
    cm::check(und.empty(), "all of P_0 derived from r_1, r_2, r_4");
}
