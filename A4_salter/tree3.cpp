// (C12) Three strands (Example 11.5). Appendix A of the dissertation; see README.md.
// tree3: n = 3: the quotient graph of H_3(p) on the tree of the building, by certified transporters (Lemma 10.7), and the
// generators of Theorem 11.4(i): the stabilizer of [I] and, for each neighbor z, one element carrying z to [I] (the
// inverse of a transporter T_z).  For p = 2 there is one vertex type, so H_3(2) is transitive on vertices (Example 11.5);
// tree3_words writes the generators as braid words.  The last lines classify the generators by Salter's criterion
// (salter.hpp); the text does not use them.      usage: tree3 p [maxrep]
#include "salter.hpp"
#include "tree3.hpp"
using namespace std;
using namespace fp;
int main(int argc, char** argv) {
    cm::chdir_data(argv[0]);
    fp::p = atoi(argv[1]);
    int maxrep = argc > 2 ? atoi(argv[2]) : 40;
    Tree3 Q = tree3_quotient(maxrep, true);
    auto S = sn_image(3);
    salter::Criterion C(3);
    auto cls = [&](const M& g) { return string(1, salter::classify(salter::to_t(g), C, S)); };
    map<string, int> cnt;
    for (auto& g : Q.gens) cnt[cls(g)]++;
    string s = "{";
    bool f = true;
    for (auto& [k, v] : cnt) {
        s += (f ? "'" : ", '") + k + "': " + to_string(v);
        f = false;
    }
    printf("classification of generators: %s}\n", s.c_str());
    auto lst = [&](const vector<string>& v) {
        string r = "[";
        for (size_t i = 0; i < v.size(); i++) r += (i ? ", '" : "'") + v[i] + "'";
        return r + "]";
    };
    vector<string> a, b, c;
    for (auto& g : Q.stab0) a.push_back(cls(g));
    for (auto& e : Q.edges) b.push_back(e.has ? cls(e.T) : "-");
    for (int i : {1, 2}) c.push_back(cls(burau_s(3, i)));
    printf("stabilizer of [I]: %s\nedge transporters: %s\nbraid generators: %s\n", lst(a).c_str(), lst(b).c_str(),
           lst(c).c_str());
}
