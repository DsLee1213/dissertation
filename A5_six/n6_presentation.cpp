// (C18) Proposition 15.1. Appendix A of the dissertation; see README.md.
// n6_presentation: n = 6, p = 2.  For each representative y of the six Hbar-orbits on Link([I]) (I, l1, l2, l3, Pi1, Pi2
// for [I] and L_1(W), W = l_1, l_2, l_3, Pi_1, Pi_2):
//   * the certified stabilizer stab_H(y), its orbits on the 372 neighbors of y, and for one neighbor per orbit its
//     class among the six representatives with a certified transporter, or 'out' if it lies in none of the six orbits;
// then the presentation of the group U~ of Proposition 15.1: generators the elements of the six stabilizers and one
// transporter per stabilizer orbit of neighbors in Y; relations (each verified as a matrix identity modulo homotheties)
// the products in the stabilizers, the tree relations, the reversal relations, the edge-stabilizer relations and one
// triangle relation per stabilizer orbit of link edges between neighbors in Y; and the five braid generators as words.
// Writes n6_coset_input.txt, the input of the coset enumeration coset_enum.  Where a choice is arbitrary (the order of the
// stabilizer elements, which transporter of a coset), the program follows the order of the first, Python implementation
// (lib/pyorder.hpp), so that n6_coset_input.txt is reproduced exactly; any choice gives a valid presentation.
#include "../lib/n6.hpp"
#include "../lib/pyorder.hpp"
#include "../lib/pi1.hpp"
using namespace std;
using namespace f2;
using lat::Sub;
typedef vector<pair<int, int>> Wd;
static Wd winv(const Wd& w) {
    Wd r;
    for (auto it = w.rbegin(); it != w.rend(); ++it) r.push_back({it->first, -it->second});
    return r;
}
static Wd cat(initializer_list<Wd> ws) {
    Wd o;
    for (auto& w : ws) o.insert(o.end(), w.begin(), w.end());
    return o;
}
int main(int, char** argv) {
    cm::chdir_data(argv[0]);
    cm::Timer T;
    const int m = n6::m;
    const int NN = 372;
    auto& subs = n6::subs();
    const auto& REPN = n6::REPN;
    LMat I5 = eye(m);
    map<string, LMat> LR;
    lat::KeyMap<string> RKEY;
    map<string, size_t> SO;
    for (auto& nm : REPN) {
        LR[nm] = n6::rep_lat(nm);
        RKEY[lat::key(LR[nm])] = nm;
    }
    {
        LMat A = LR["l1"];
        cm::check(lat::key(A) == lat::key(scale(A, 1)), "key not homothety invariant");
    }
    for (auto& nm : REPN) SO[nm] = n6::stab(LR[nm]).size();
    printf("representative stabilizer orders:");
    for (auto& nm : REPN) printf(" %s %zu", nm.c_str(), SO[nm]);
    printf("\n");
    fflush(stdout);
    struct Cls {
        string name;
        LMat g;
        size_t so;
    };
    struct Rec {
        vector<LMat> S;
        vector<int> orb;
        vector<LMat> sel;
        vector<int> reps;
        vector<Cls> cls;
        vector<LMat> NB;
        lat::KeyMap<int> keys;
        MatMap<int> GK;
        vector<vector<int>> PERM;
    };
    map<string, Rec> D;
    MatMap<LMat> INV;
    auto minv = [&](const LMat& A) -> LMat {
        LMat k = norm(A);
        auto it = INV.find(k);
        if (it != INV.end()) return it->second;
        return INV[k] = ninv(A);
    };
    for (auto& y : REPN) {
        Rec& R = D[y];
        LMat L = LR[y];
        R.S = py::set_order(n6::stab(L), py::mat_hash);
        R.NB = n6::neighbors(L);
        for (int k = 0; k < NN; k++) R.keys[lat::key(R.NB[k])] = k;
        cm::check(R.keys.size() == (size_t)NN, "372 neighbors");
        R.orb.assign(NN, -1);
        R.sel.assign(NN, LMat());
        for (int k0 = 0; k0 < NN; k0++) {
            if (R.orb[k0] >= 0) continue;
            int oid = R.reps.size();
            R.reps.push_back(k0);
            R.orb[k0] = oid;
            R.sel[k0] = I5;
            vector<int> fr{k0};
            while (!fr.empty()) {
                vector<int> nf;
                for (int k : fr)
                    for (auto& g : R.S) {
                        auto it = R.keys.find(lat::key(g * R.NB[k]));
                        cm::check(it != R.keys.end(), "stabilizer does not permute the link");
                        int kk = it->second;
                        if (R.orb[kk] < 0) {
                            R.orb[kk] = oid;
                            R.sel[kk] = norm(g * R.sel[k]);
                            nf.push_back(kk);
                        }
                    }
                fr = nf;
            }
        }
        for (size_t oid = 0; oid < R.reps.size(); oid++) {
            LMat N = R.NB[R.reps[oid]];
            auto it = RKEY.find(lat::key(N));
            if (it != RKEY.end()) {
                R.cls.push_back({it->second, I5, SO[it->second]});
                continue;
            }
            size_t so = n6::stab(N).size();
            Cls found{"out", LMat(), so};
            for (auto& c : REPN) {
                if (SO[c] != so) continue;
                auto Tr = se::transporters(N, LR[c]);
                if (!Tr.empty()) {
                    LMat g = py::set_order(Tr, py::mat_hash)[0];
                    cm::check(lat::key(g * N) == lat::key(LR[c]), "transporter");
                    found = {c, g, so};
                    break;
                }
            }
            R.cls.push_back(found);
        }
        map<string, int> comp;
        map<size_t, int> outso;
        int iny = 0;
        for (int k = 0; k < NN; k++) comp[R.cls[R.orb[k]].name]++;
        for (auto& c : R.cls) {
            if (c.name == "out")
                outso[c.so]++;
            else
                iny++;
        }
        string cs;
        for (auto& [k, v] : comp) cs += (cs.empty() ? "" : ", ") + k + ": " + to_string(v);
        printf(
            "%s: |stab| = %zu, %zu orbits on the link, %d of them in Y; composition {%s}; 'out' orbits by stabilizer order %s (%.0fs)\n",
            y.c_str(), R.S.size(), R.reps.size(), iny, cs.c_str(), cm::mapstr(outso).c_str(), T.sec());
        fflush(stdout);
    }
    // ---------------------------------------------------------------- the presentation
    vector<LMat> MAT;
    map<tuple<int, string, int>, int> LID;
    auto lid = [&](int kind, const string& y, int i, const LMat& g) {
        auto key = make_tuple(kind, y, i);
        auto it = LID.find(key);
        if (it != LID.end()) return it->second;
        int id = MAT.size();
        LID[key] = id;
        MAT.push_back(g);
        return id;
    };
    for (auto& y : REPN) {
        Rec& R = D[y];
        for (size_t i = 0; i < R.S.size(); i++) {
            R.GK[R.S[i]] = i;
            lid(0, y, i, R.S[i]);
        }
    }
    for (auto& y : REPN) {
        Rec& R = D[y];
        for (size_t o = 0; o < R.cls.size(); o++)
            if (R.cls[o].name != "out") lid(1, y, o, R.cls[o].g);
    }
    for (auto& y : REPN) {
        Rec& R = D[y];
        R.PERM.assign(R.S.size(), vector<int>(NN));
        for (size_t i = 0; i < R.S.size(); i++)
            for (int k = 0; k < NN; k++) R.PERM[i][k] = R.keys.at(lat::key(R.S[i] * R.NB[k]));
    }
    printf("stabilizers modulo homotheties:");
    for (auto& y : REPN) printf(" %s %zu", y.c_str(), D[y].S.size());
    printf("\n");
    auto xword = [&](const string& y, const LMat& g) -> Wd {
        auto it = D[y].GK.find(norm(g));
        cm::check(it != D[y].GK.end(), "not in the stabilizer of " + y);
        return {{LID[make_tuple(0, y, it->second)], 1}};
    };
    struct TW {
        bool ok;
        string c;
        Wd w;
        LMat Tm;
    };
    auto Tword = [&](const string& y, int k) -> TW {
        Rec& R = D[y];
        int o = R.orb[k];
        auto& c = R.cls[o];
        if (c.name == "out") return {false, "", {}, LMat()};
        LMat si = minv(R.sel[k]);
        return {true, c.name, cat({{{LID[make_tuple(1, y, o)], 1}}, xword(y, si)}), norm(c.g * si)};
    };
    vector<LMat> MATI;
    for (auto& x : MAT) MATI.push_back(ninv(x));
    vector<Wd> rels;
    map<string, int> kinds;
    vector<string> korder;
    auto addrel = [&](const Wd& w, const string& label) {
        LMat A = I5;
        for (auto [a, e] : w) A = norm(A * (e == 1 ? MAT[a] : MATI[a]));
        cm::check(A == I5, "relation fails: " + label);
        rels.push_back(w);
        if (!kinds.count(label)) korder.push_back(label);
        kinds[label]++;
    };
    for (auto& y : REPN) {
        Rec& R = D[y];
        size_t n_ = R.S.size();
        vector<LMat> gens;
        auto close = [&](const vector<LMat>& gs) {
            MatSet cl{I5};
            vector<LMat> fr{I5};
            while (!fr.empty()) {
                vector<LMat> nf;
                for (auto& A : fr)
                    for (auto& g : gs) {
                        LMat B = norm(A * g);
                        if (cl.insert(B).second) nf.push_back(B);
                    }
                fr = nf;
            }
            return cl;
        };
        MatSet cl = close(gens);
        for (auto& g : R.S) {
            if (cl.size() == n_) break;
            if (!cl.count(norm(g))) {
                gens.push_back(g);
                cl = close(gens);
            }
        }
        for (auto& a : gens)
            for (size_t i = 0; i < R.S.size(); i++)
                addrel(cat({xword(y, a), {{LID[make_tuple(0, y, (int)i)], 1}}, winv(xword(y, norm(a * R.S[i])))}),
                       "multiplication");
        addrel(xword(y, I5), "identity");
        printf("%s: %zu generators of the stabilizer\n", y.c_str(), gens.size());
    }
    for (auto& y : REPN)
        for (int k = 0; k < NN; k++)
            if (RKEY.count(lat::key(D[y].NB[k]))) {
                auto t = Tword(y, k);
                addrel(cat({t.w, winv(xword(t.c, t.Tm))}), "tree");
            }
    for (auto& y : REPN) {
        Rec& R = D[y];
        for (size_t o = 0; o < R.reps.size(); o++) {
            int k0 = R.reps[o];
            auto t = Tword(y, k0);
            if (!t.ok) continue;
            int j = D[t.c].keys.at(lat::key(t.Tm * LR[y]));
            auto r = Tword(t.c, j);
            cm::check(r.ok && r.c == y, "reversal");
            addrel(cat({r.w, t.w, winv(xword(y, norm(r.Tm * t.Tm)))}), "reversal");
            for (size_t i = 0; i < R.S.size(); i++)
                if (R.PERM[i][k0] == k0)
                    addrel(cat({t.w,
                                {{LID[make_tuple(0, y, (int)i)], 1}},
                                winv(t.w),
                                winv(xword(t.c, norm(t.Tm * R.S[i] * minv(t.Tm))))}),
                           "edge stabilizer");
        }
    }
    string ks;
    for (auto& k : korder) ks += (ks.empty() ? "" : ", ") + k + ": " + to_string(kinds[k]);
    printf("relations so far {%s} (%.0fs)\n", ks.c_str(), T.sec());
    fflush(stdout);
    for (auto& y : REPN) {
        Rec& R = D[y];
        vector<int> low;
        for (int k = 0; k < NN; k++)
            if (R.cls[R.orb[k]].name != "out") low.push_back(k);
        vector<pair<int, int>> E;
        for (int k1 : low)
            for (int k2 : low)
                if (lat::popc(subs[k1]) < lat::popc(subs[k2]) && lat::subset(subs[k1], subs[k2])) E.push_back({k1, k2});
        set<pair<int, int>> seen;
        vector<pair<int, int>> reps;
        for (auto e : E) {
            if (seen.count(e)) continue;
            reps.push_back(e);
            for (size_t i = 0; i < R.S.size(); i++) seen.insert({R.PERM[i][e.first], R.PERM[i][e.second]});
        }
        for (auto [k1, k2] : reps) {
            auto t1 = Tword(y, k1), t2 = Tword(y, k2);
            int j = D[t1.c].keys.at(lat::key(t1.Tm * R.NB[k2]));
            auto t3 = Tword(t1.c, j);
            cm::check(t3.ok && t3.c == t2.c, "triangle");
            addrel(cat({t3.w, t1.w, winv(t2.w), winv(xword(t2.c, norm(t3.Tm * t1.Tm * minv(t2.Tm))))}), "triangle");
        }
        printf("%s: %zu link edges between neighbors in Y, %zu orbits (%.0fs)\n", y.c_str(), E.size(), reps.size(),
               T.sec());
        fflush(stdout);
    }
    vector<Wd> subw;
    vector<size_t> lens;
    for (int i = 1; i < 6; i++) {
        LMat h = burau(6, i);
        auto it = D["I"].keys.find(lat::key(h));
        cm::check(it != D["I"].keys.end(), "beta(sigma_i)[I] is not a neighbor of [I]");
        auto t = Tword("I", it->second);
        cm::check(t.ok && t.c == "I", "braid generator");
        Wd w = cat({winv(t.w), xword("I", norm(t.Tm * h))});
        LMat A = I5;
        for (auto [a, e] : w) A = norm(A * (e == 1 ? MAT[a] : MATI[a]));
        cm::check(A == norm(h), "braid generator word");
        subw.push_back(w);
        lens.push_back(w.size());
    }
    printf("braid generators as words, lengths %s\n", cm::vecstr(lens).c_str());
    string out = cm::fmt("%zu %zu %zu\n", MAT.size(), rels.size(), subw.size());
    auto enc = [&](const Wd& w) {
        string s = to_string(w.size());
        for (auto [a, e] : w) s += " " + to_string((a + 1) * e);
        return s + "\n";
    };
    for (auto& w : rels) out += enc(w);
    for (auto& w : subw) out += enc(w);
    ks.clear();
    for (auto& k : korder) ks += (ks.empty() ? "" : ", ") + k + ": " + to_string(kinds[k]);
    printf("letters %zu, relations %zu {%s}, subgroup generators %zu (%.0fs)\n", MAT.size(), rels.size(), ks.c_str(),
           subw.size(), T.sec());
    ifstream old("n6_coset_input.txt");
    if (!old) {
        ofstream("n6_coset_input.txt") << out;
        printf("wrote n6_coset_input.txt\n");
    } else {
        stringstream ss;
        ss << old.rdbuf();
        bool same = ss.str() == out;
        printf("identical to data/n6_coset_input.txt: %s\n", same ? "True" : "False");
        if (!same) {
            ofstream("n6_coset_input_regen.txt") << out;
            printf("wrote n6_coset_input_regen.txt\n");
        }
    }
}
