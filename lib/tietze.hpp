// Shared header for the programs of Appendix A of the dissertation; see README.md.
// Tietze elimination for presentations with many generators (Section 17.3, (C9)): any generator that occurs exactly once
// in some relator is eliminated by substituting its definition everywhere (worklist driven, relators indexed by the
// generators they contain).  Each step is a Tietze transformation, so the group is unchanged.  Also: canonical forms of
// relators up to cyclic rotation and inversion.
#pragma once
#include "pi1.hpp"

namespace tz {
using pi1::Word;
using pi1::Letter;
inline Word inverse(const Word& w) { return pi1::inverse(w); }
inline Word freereduce(const Word& w) { return pi1::freereduce(w); }  // free and cyclic reduction

struct Result {
    std::vector<int> alive;
    std::vector<Word> rels;
    std::map<int, Word> defn;
};
inline Result tietze(int ngens, std::vector<Word> rels, size_t maxlen = 4000) {
    std::vector<Word> R;
    for (auto& w : rels) {
        Word x = freereduce(w);
        if (!x.empty()) R.push_back(x);
    }
    std::vector<std::set<int>> occ(ngens);
    for (size_t i = 0; i < R.size(); i++)
        for (auto& l : R[i]) occ[l.first].insert(i);
    std::vector<char> alive(ngens, 1);
    std::map<int, Word> defn;
    std::deque<int> work;
    std::vector<char> inwork(R.size(), 1);
    for (size_t i = 0; i < R.size(); i++) work.push_back(i);
    auto push = [&](int i) {
        if (!inwork[i]) {
            inwork[i] = 1;
            work.push_back(i);
        }
    };
    while (!work.empty()) {
        int i = work.front();
        work.pop_front();
        inwork[i] = 0;
        const Word w = R[i];
        if (w.empty()) continue;
        std::vector<std::pair<int, int>> cnt;  // generators in order of first occurrence, with multiplicities
        for (auto& l : w) {
            bool f = false;
            for (auto& c : cnt)
                if (c.first == l.first) {
                    c.second++;
                    f = true;
                    break;
                }
            if (!f) cnt.push_back({l.first, 1});
        }
        int g = -1;
        size_t best = 0;
        for (auto& c : cnt)
            if (c.second == 1 && (g < 0 || occ[c.first].size() < best)) {
                g = c.first;
                best = occ[c.first].size();
            }
        if (g < 0) continue;
        size_t j = 0;
        while (w[j].first != g) j++;
        int s0 = w[j].second;
        Word rest(w.begin() + j + 1, w.end());
        rest.insert(rest.end(), w.begin(), w.begin() + j);
        Word d = s0 == 1 ? inverse(rest) : rest;  // g^{s0} rest = 1
        if (d.size() > maxlen) continue;
        Word di = inverse(d);
        defn[g] = d;
        alive[g] = 0;
        std::vector<int> ks(occ[g].begin(), occ[g].end());
        for (int k : ks) {
            const Word wk = R[k];
            Word nw;
            for (auto& l : wk) {
                if (l.first == g) {
                    const Word& r = l.second == 1 ? d : di;
                    nw.insert(nw.end(), r.begin(), r.end());
                } else
                    nw.push_back(l);
            }
            nw = freereduce(nw);
            std::set<int> innw;
            for (auto& l : nw) innw.insert(l.first);
            for (auto& l : wk)
                if (l.first != g && !innw.count(l.first)) occ[l.first].erase(k);
            R[k] = nw;
            for (auto& l : nw) occ[l.first].insert(k);
            if (!nw.empty()) push(k);
        }
        occ[g].clear();
    }
    Result res;
    for (int a = 0; a < ngens; a++)
        if (alive[a]) res.alive.push_back(a);
    std::set<Word> seen;
    for (auto& w : R)
        if (!w.empty() && seen.insert(w).second) res.rels.push_back(w);
    res.defn = defn;
    return res;
}
// least rotation of w or of its inverse
inline Word canon_cyc(const Word& w0) {
    Word w = freereduce(w0);
    if (w.empty()) return w;
    Word best;
    bool have = false;
    for (const Word& u : {w, inverse(w)})
        for (size_t i = 0; i < u.size(); i++) {
            Word r(u.begin() + i, u.end());
            r.insert(r.end(), u.begin(), u.begin() + i);
            if (!have || r < best) {
                best = r;
                have = true;
            }
        }
    return best;
}
}  // namespace tz
