// (C9) Shared by final_presentation and check_presentation. Appendix A of the dissertation; see README.md.
// Words in a = beta_5(s1 s2 s3 s4) and b = beta_5(s1)^-1 (letters a, A = a^-1, b, B = b^-1), their braid words via
// beta_5(s_i) = a^(i-1) b^-1 a^(1-i), i.e. a -> s1 s2 s3 s4 and b -> s1^-1, and the format of presentation.txt.
#pragma once
#include "../lib/f2.hpp"
namespace pf {
using namespace f2;
typedef std::vector<std::pair<int, int>> BWord;  // braid word: (i, +-1)
inline BWord braid_of(const std::string& w) {
    BWord out;
    for (char c : w) {
        BWord x;
        if (c == 'a' || c == 'A')
            x = {{1, 1}, {2, 1}, {3, 1}, {4, 1}};
        else
            x = {{1, -1}};
        if (c == 'A' || c == 'B') {
            BWord y;
            for (auto it = x.rbegin(); it != x.rend(); ++it) y.push_back({it->first, -it->second});
            x = y;
        }
        for (auto& l : x) {
            if (!out.empty() && out.back().first == l.first && out.back().second == -l.second)
                out.pop_back();
            else
                out.push_back(l);
        }
    }
    return out;
}
inline LMat burau_word(const BWord& bw) {
    LMat A = eye(4);
    for (auto [i, e] : bw) A = A * (e > 0 ? burau(5, i) : burau_inv(5, i));
    return A;
}
inline std::string fmt_ab(const std::string& w) {  // "a^-1^5 b a^2 ..." as in the file
    std::vector<std::pair<std::string, int>> comp;
    for (char c : w) {
        std::string t = c == 'a' ? "a" : c == 'A' ? "a^-1" : c == 'b' ? "b" : "b^-1";
        if (!comp.empty() && comp.back().first == t)
            comp.back().second++;
        else
            comp.push_back({t, 1});
    }
    std::string s;
    for (auto& [t, n] : comp) {
        if (!s.empty()) s += " ";
        s += n == 1 ? t : t + "^" + std::to_string(n);
    }
    return s;
}
inline std::string fmt_braid(const BWord& bw) {
    std::vector<std::pair<int, int>> comp;
    for (auto [i, e] : bw) {
        if (!comp.empty() && comp.back().first == i && (comp.back().second > 0) == (e > 0))
            comp.back().second += e;
        else
            comp.push_back({i, e});
    }
    std::string s;
    for (auto [i, n] : comp) {
        if (!s.empty()) s += " ";
        s += n == 1 ? "s" + std::to_string(i) : "s" + std::to_string(i) + "^" + std::to_string(n);
    }
    return s;
}
}  // namespace pf
