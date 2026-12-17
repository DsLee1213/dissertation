// (C9) The presentations P_1 and P_0. Appendix A of the dissertation; see README.md.
// cog_presentation: the complex of groups G(Q_M) associated with the action of Hbar on X_M (Section 17.3) and its
// fundamental group, presented as in Bridson-Haefliger III.C.3.7.  Since a simplex stabilizer may permute the vertices
// of the simplex, the action is taken on the barycentric subdivision: the scwol has as vertices the Hbar-orbits of
// flags sigma_0 < ... < sigma_r of simplices of X_M and as edges the orbits of pairs (flag, proper subflag).
//   lifts:      a flag whose smallest simplex is a vertex is lifted rooted at its representative L_m; any other flag F
//               is lifted as the subflag of the lift of F+ = (L_m < F);
//   local groups: stab(F) = P_F u t_s^-1 P_F, where P_F fixes the root and t_s moves a vertex s of sigma_0 to it;
//   theta_e:    for each edge (F, F') an element carrying F' (rooted at the root of F) to the lift of its class;
//   tree:       F -> (its root) for rooted flags, F+ -> F for the others, and one connecting edge per level;
//   relations:  the multiplication tables of the vertex groups stab(L_m) on chosen generators, the relations of the
//               root-moving elements, k_e g k_e^-1 = theta_e g theta_e^-1 (g in the local group), and k_{e2} k_{e1} =
//               theta_{e2} theta_{e1} theta_{e3}^-1 k_{e3} for composable pairs.
// Every relator is checked in the matrix group, the presentation is reduced by Tietze moves (lib/tietze.hpp) to two
// generators, which are identified with a = beta_5(s1 s2 s3 s4) and b = beta_5(s1)^-1, and the relators are written to
// cog_tietze_M<M>.txt (read by final_presentation).  The local data are read from n5_core_links.txt (written by
// n5_core_links); the flag orbits are formed as in n5_core_quotient.      usage: cog_presentation [M]
#include "../A2_four_five/n5_core.hpp"
#include "../lib/tietze.hpp"
#include "../lib/pyorder.hpp"
using namespace std;
using namespace f2;
using lat::Sub;
using lat::CMat;

typedef uint64_t Simp;  // link simplex: count << 48 | sorted vertex masks, 16 bits each
static Simp mk(vector<Sub> v) {
    sort(v.begin(), v.end());
    Simp c = (Simp)v.size() << 48;
    for (size_t i = 0; i < v.size(); i++) c |= v[i] << (16 * i);
    return c;
}
static vector<Sub> verts(Simp c) {
    vector<Sub> v;
    int k = c >> 48;
    for (int i = 0; i < k; i++) v.push_back((c >> (16 * i)) & 0xFFFF);
    return v;
}
static int card(Simp c) { return c >> 48; }
static bool psub(Simp a, Simp b) {
    if (card(a) >= card(b)) return false;
    auto vb = verts(b);
    for (Sub x : verts(a))
        if (find(vb.begin(), vb.end(), x) == vb.end()) return false;
    return true;
}
typedef vector<Simp> Chain;
typedef vector<vector<vector<int>>> PyKey;  // a chain as nested sorted tuples of the elements of its subspaces
static vector<int> subkey(Sub s) { return lat::elems(s); }
static vector<vector<int>> simpkey(Simp S) {
    vector<vector<int>> k;
    for (Sub s : verts(S)) k.push_back(subkey(s));
    sort(k.begin(), k.end());
    return k;
}
static PyKey chainkey(const Chain& ch) {
    PyKey k;
    for (Simp S : ch) k.push_back(simpkey(S));
    return k;
}
// The vertices of a simplex are visited in the order of a Python frozenset into which they are inserted in canonical
// order, and the elements of stab(L_0) = <C> and stab(L_1) = <kappa> in the order of a Python set filled with the powers
// g, g^2, ..., copied and rebuilt element by element (lib/pyorder.hpp).  These orders only select among valid choices
// (re-rooting and root-moving elements); with them the program reproduces the printed presentation word for word.
static vector<Sub> ordered(Simp S) {
    auto v = verts(S);
    sort(v.begin(), v.end(), [](Sub a, Sub b) { return subkey(a) < subkey(b); });
    return py::set_order(v, py::sub_hash);
}
static vector<LMat> py_cyclic_order(const LMat& g0) {
    vector<LMat> pw{norm(g0)};
    while (true) {
        LMat x = norm(pw.back() * pw[0]);
        if (x == pw[0]) break;
        pw.push_back(x);
    }
    py::Set A;
    for (auto& x : pw) A.add(py::mat_hash(x));  // closure: S = {g}, then g^2, g^3, ...
    vector<int> o = A.order();
    if (A.used * 5 >= 7 * 3) {
        py::Set B;
        B.hs = A.hs;
        B.resize(A.used * 2);
        vector<int> t(B.mask + 1, -1);
        for (int k : o) B.insert_clean(t, B.mask, k);
        B.slot = t;
        B.used = A.used;
        o = B.order();
    }  // set(Z)
    py::Set C;
    for (int k : o) C.add(A.hs[k]);  // pickled in this order and rebuilt
    vector<LMat> out;
    for (int k : C.order()) out.push_back(pw[o[k]]);
    return out;
}

int M;
map<int, core::Rep> DATA;
LMat I4;
MatMap<LMat> INV;
const LMat& ginv(const LMat& g) {
    auto it = INV.find(g);
    if (it != INV.end()) return it->second;
    return INV[g] = ninv(g);
}
static LMat mul2(const LMat& a, const LMat& b) { return norm(a * b); }
static LMat conjg(const LMat& h, const LMat& g) { return mul2(mul2(h, g), ginv(h)); }
map<int, vector<LMat>> STAB;
map<int, MatMap<CMat>> RESIMG;
map<int, vector<CMat>> IMG;
map<pair<int, Sub>, const core::OrbitRec*> VREC;
map<pair<int, Sub>, int> LEVEL;
map<pair<int, Sub>, LMat> GS;
static Simp act(const CMat& A, Simp S) {
    vector<Sub> v;
    for (Sub x : verts(S)) v.push_back(lat::acts(A, x));
    return mk(v);
}
static Chain actc(const CMat& A, const Chain& ch) {
    Chain c;
    for (Simp S : ch) c.push_back(act(A, S));
    return c;
}

// rooted chain orbits under stab(L_m)
struct CInfo {
    int m;
    Chain rep;
    PyKey key;
};
map<pair<int, Chain>, int> CREP;
vector<CInfo> CI;
int chain_id(int m, const Chain& ch) {
    auto it = CREP.find({m, ch});
    if (it != CREP.end()) return it->second;
    set<Chain> orb;
    for (auto& A : IMG[m]) orb.insert(actc(A, ch));
    const Chain* best = nullptr;
    PyKey bk;
    for (auto& c : orb) {
        PyKey k = chainkey(c);
        if (!best || k < bk) {
            best = &c;
            bk = k;
        }
    }
    int id = CI.size();
    CI.push_back({m, *best, bk});
    for (auto& c : orb) CREP[{m, c}] = id;
    return id;
}
static bool idless(int a, int b) {
    if (CI[a].m != CI[b].m) return CI[a].m < CI[b].m;
    return CI[a].key < CI[b].key;
}
static Sub transport_sub(const LMat& h, int m, const Sub* x, int mp) {
    LMat Lam = x ? n5::Lm(m) * lat::BW(*x, 4) : n5::Lm(m);
    Sub t;
    cm::check(lat::link_vertex(n5::Lminv(mp) * h * Lam, t), "transport is not a link vertex");
    return t;
}
static LMat root_mover(int m, Sub s) {
    return mul2(VREC[{m, s}]->h, ginv(GS[{m, s}]));
}  // carries the vertex s of Link(L_m) to L_level
pair<int, Chain> reroot(int m, const Chain& ch, Sub s) {
    int mp = VREC[{m, s}]->level;
    LMat h = root_mover(m, s);
    Sub root = transport_sub(h, m, nullptr, mp);
    map<Sub, Sub> cache;
    auto im = [&](Sub x) {
        auto it = cache.find(x);
        if (it != cache.end()) return it->second;
        return cache[x] = transport_sub(h, m, &x, mp);
    };
    Chain out;
    for (Simp S : ch) {
        vector<Sub> v{root};
        for (Sub x : verts(S))
            if (x != s) v.push_back(im(x));
        out.push_back(mk(v));
    }
    return {mp, out};
}
struct Member {
    int cid, m;
    Chain ch;
    LMat h;
};
vector<Member> rooted_members(int m, const Chain& ch) {
    vector<Member> out{{chain_id(m, ch), m, ch, I4}};
    set<int> seen{out[0].cid};
    for (Sub s : ordered(ch[0])) {
        LMat h = root_mover(m, s);
        auto rr = reroot(m, ch, s);
        int cid = chain_id(rr.first, rr.second);
        if (seen.insert(cid).second) out.push_back({cid, rr.first, rr.second, h});
    }
    return out;
}
vector<Simp> SIMS;
vector<vector<Simp>> LS(4);
vector<Chain> all_chains(int r) {
    vector<Chain> out;
    Chain cur;
    function<void()> rec = [&]() {
        if ((int)cur.size() == r + 1) {
            out.push_back(cur);
            return;
        }
        for (Simp S : SIMS)
            if (psub(cur.back(), S)) {
                cur.push_back(S);
                rec();
                cur.pop_back();
            }
    };
    for (Simp S : SIMS) {
        cur = {S};
        rec();
    }
    return out;
}
// flag classes
struct Cls {
    int len;
    vector<Member> members;
    int plus = -1;
    int m;
    Chain lift;
    vector<LMat> P;
    vector<pair<Sub, LMat>> tmov;
    MatSet Pset;
};
vector<int> CLS_ORDER;
map<int, Cls> CLS;
map<int, int> MEMBER_OF;
// words in the vertex groups
map<int, vector<LMat>> GENS;
map<int, MatMap<tz::Word>> WORD;
map<int, vector<LMat>> WORD_ORDER;

cm::Timer TM;
void log(const string& s) {
    printf("[%5.0fs] %s\n", TM.sec(), s.c_str());
    fflush(stdout);
}
static string pyrepr(const LMat& g) {  // the order of Python's repr, used only to break ties between generators
    string s = "(";
    for (int i = 0; i < g.r; i++) {
        s += i ? ", (" : "(";
        for (int j = 0; j < g.c; j++) {
            s += j ? ", " : "";
            auto e = g(i, j).exps();
            if (e.empty())
                s += "frozenset()";
            else {
                s += "frozenset({";
                for (size_t k = 0; k < e.size(); k++) s += (k ? ", " : "") + to_string(e[k]);
                s += "})";
            }
        }
        s += ")";
    }
    return s + ")";
}

int main(int argc, char** argv) {
    cm::chdir_data(argv[0]);
    M = argc > 1 ? atoi(argv[1]) : 1;
    I4 = eye(4);
    DATA = core::read("n5_core_links.txt");
    cm::check(DATA.rbegin()->first >= M, "n5_core_links.txt does not reach level M");
    for (auto& [m0, d] : DATA) {
        int m = m0;
        if (m > M + 1) continue;
        LMat B = n5::Lm(m), Bi = n5::Lminv(m);
        for (auto& g : d.stab) {
            STAB[m].push_back(norm(g));
            RESIMG[m][norm(g)] = n5::resimg(g, B, Bi);
        }
        if (m <= 1) {
            vector<LMat> o = py_cyclic_order(m == 0 ? word(5, {1, 2, 3, 4}) : n5::kappa());
            MatSet a(STAB[m].begin(), STAB[m].end()), b(o.begin(), o.end());
            cm::check(a == b, "cyclic stabilizer");
            STAB[m] = o;
        }
        auto img = core::image(d.stab, m);
        IMG[m] = vector<CMat>(img.begin(), img.end());
        for (auto& rec : d.orbits)
            for (Sub s : rec.orbit) {
                VREC[make_pair(m, s)] = &rec;
                LEVEL[make_pair(m, s)] = rec.level;
            }
        for (auto& rec : d.orbits)
            for (auto& g : STAB[m]) {
                Sub s = lat::acts(RESIMG[m][g], rec.srep);
                if (!GS.count(make_pair(m, s))) GS[make_pair(m, s)] = g;
            }
    }
    LS[0] = {mk({})};
    for (Sub s : n5::subs()) LS[1].push_back(mk({s}));
    for (auto& e : n5::edges()) LS[2].push_back(mk({e.first, e.second}));
    for (auto& t : n5::tris()) LS[3].push_back(mk({t[0], t[1], t[2]}));
    for (auto& v : LS) SIMS.insert(SIMS.end(), v.begin(), v.end());

    // vertex groups: generators (fewest monomials first) and words by breadth-first search
    for (int m = 0; m <= M; m++) {
        vector<LMat> S = STAB[m];
        stable_sort(S.begin(), S.end(), [](const LMat& a, const LMat& b) {
            int x = a.size_terms(), y = b.size_terms();
            if (x != y) return x < y;
            return pyrepr(a) < pyrepr(b);
        });
        vector<LMat> gens;
        MatSet cur{I4};
        for (auto& g : S) {
            if (cur.count(g)) continue;
            gens.push_back(g);
            cur.clear();
            b2::closure(gens, cur);
            if (cur.size() == S.size()) break;
        }
        MatMap<tz::Word>& W = WORD[m];
        W[I4] = {};
        WORD_ORDER[m] = {I4};
        vector<LMat> fr{I4};
        while (!fr.empty()) {
            vector<LMat> nw;
            for (auto& x : fr)
                for (size_t i = 0; i < gens.size(); i++) {
                    LMat y = mul2(x, gens[i]);
                    if (!W.count(y)) {
                        W[y] = W[x];
                        W[y].push_back({(int)i, 1});
                        WORD_ORDER[m].push_back(y);
                        nw.push_back(y);
                    }
                }
            fr = nw;
        }
        cm::check(W.size() == S.size(), "words for the vertex group");
        GENS[m] = gens;
        log(cm::fmt("stab_H(L_%d): order %zu, %zu generators", m, S.size(), gens.size()));
    }
    // classes of flags
    for (int r = 0; r < 4; r++)
        for (int m = 0; m <= M; m++)
            for (auto& ch : all_chains(r)) {
                bool ok = true;
                for (Sub s : verts(ch.back()))
                    if (LEVEL[{m, s}] > M) {
                        ok = false;
                        break;
                    }
                if (!ok) continue;
                int cid = chain_id(m, ch);
                if (MEMBER_OF.count(cid)) continue;
                auto mem = rooted_members(m, ch);
                int ck = mem[0].cid;
                for (auto& x : mem)
                    if (idless(x.cid, ck)) ck = x.cid;
                for (auto& x : mem) MEMBER_OF[x.cid] = ck;
                Cls c;
                c.len = r + 1;
                c.members = mem;
                CLS[ck] = c;
                CLS_ORDER.push_back(ck);
            }
    {
        map<int, int> cnt;
        for (int ck : CLS_ORDER) cnt[CLS[ck].len]++;
        log("flag orbits by length: " + cm::mapstr(cnt));
    }
    for (int ck : CLS_ORDER) {
        Cls& c = CLS[ck];
        c.m = CI[ck].m;
        if (card(CI[ck].rep[0]) == 0) c.lift = CI[ck].rep;
    }
    for (int ck : CLS_ORDER) {
        Cls& c = CLS[ck];
        if (!c.lift.empty()) continue;
        Chain pl{mk({})};
        pl.insert(pl.end(), CI[ck].rep.begin(), CI[ck].rep.end());
        int cp = chain_id(c.m, pl);
        cm::check(CI[cp].m == c.m && MEMBER_OF.count(cp) && MEMBER_OF[cp] == cp, "the class of F+");
        c.lift = Chain(CI[cp].rep.begin() + 1, CI[cp].rep.end());
        c.plus = cp;
    }
    // local groups
    int nmov = 0;
    for (int ck : CLS_ORDER) {
        Cls& c = CLS[ck];
        int m = c.m;
        for (auto& g : STAB[m]) {
            bool ok = true;
            for (Simp S : c.lift) ok &= act(RESIMG[m][g], S) == S;
            if (ok) {
                c.P.push_back(g);
                c.Pset.insert(g);
            }
        }
        int own = chain_id(m, c.lift);
        for (Sub s : ordered(c.lift[0])) {
            auto rr = reroot(m, c.lift, s);
            if (rr.first != m || chain_id(m, rr.second) != own) continue;
            LMat h = root_mover(m, s);
            for (auto& g : STAB[m])
                if (actc(RESIMG[m][g], rr.second) == c.lift) {
                    c.tmov.push_back({s, mul2(g, h)});
                    break;
                }
        }
        nmov += !c.tmov.empty();
    }
    log(cm::fmt("local groups computed; classes with root-moving elements: %d", nmov));
    auto transport = [&](int m, const Chain& sub) -> pair<int, LMat> {
        int ck = MEMBER_OF.at(chain_id(m, sub));
        Cls& c = CLS[ck];
        int mL = c.m;
        vector<LMat> order{I4};
        for (auto& g : STAB[mL])
            if (g != I4) order.push_back(g);
        for (auto& x : rooted_members(m, sub)) {
            if (x.m != mL) continue;
            for (auto& g : order)
                if (actc(RESIMG[mL][g], x.ch) == c.lift) return {ck, mul2(g, x.h)};
        }
        cm::fail("no transport");
    };
    // edges (F, F') with F' a proper subflag, given by the positions it keeps
    struct Edge {
        int ck;
        vector<int> pos;
        int ck2;
        LMat t;
    };
    vector<Edge> E;
    map<pair<int, vector<int>>, int> EID;
    map<int, vector<int>> SUBE;
    for (int ck : CLS_ORDER) {
        Cls& c = CLS[ck];
        int L = c.lift.size();
        for (int r = 1; r < L; r++) {
            vector<int> sel(L, 0);
            fill(sel.begin(), sel.begin() + r, 1);
            do {
                vector<int> pos;
                Chain sub;
                for (int i = 0; i < L; i++)
                    if (sel[i]) {
                        pos.push_back(i);
                        sub.push_back(c.lift[i]);
                    }
                auto [ck2, t] = transport(c.m, sub);
                EID[{ck, pos}] = E.size();
                SUBE[ck].push_back(E.size());
                E.push_back({ck, pos, ck2, t});
            } while (prev_permutation(sel.begin(), sel.end()));
        }
    }
    log(cm::fmt("scwol: %zu vertices, %zu edges", CLS_ORDER.size(), E.size()));
    // maximal tree
    set<int> tree;
    for (int ck : CLS_ORDER) {
        Cls& c = CLS[ck];
        if (c.plus < 0) {
            if (c.lift.size() > 1) tree.insert(EID.at({ck, {0}}));
        } else {
            int Lp = CLS[c.plus].lift.size();
            vector<int> pos;
            for (int i = 1; i < Lp; i++) pos.push_back(i);
            int e = EID.at({c.plus, pos});
            cm::check(E[e].ck2 == ck && E[e].t == I4, "tree edge F+ -> F");
            tree.insert(e);
        }
    }
    map<int, LMat> gamma{{0, I4}};
    for (int m = 1; m <= M; m++) {
        const core::OrbitRec* rec = nullptr;
        for (auto& o : DATA[m - 1].orbits)
            if (o.level == m) {
                rec = &o;
                break;
            }
        Sub sm = rec->srep;
        int Ec = MEMBER_OF.at(chain_id(m - 1, {mk({sm})})), D1 = MEMBER_OF.at(chain_id(m - 1, {mk({}), mk({sm})}));
        Sub sp = transport_sub(root_mover(m - 1, sm), m - 1, nullptr, m);
        int D2 = MEMBER_OF.at(chain_id(m, {mk({}), mk({sp})})), Ep = CLS[Ec].plus;
        cm::check(Ep == D1 || Ep == D2, "E+ is one of the two flags (vertex < edge)");
        int D = Ep == D1 ? D2 : D1;
        int e = EID.at({D, {1}});
        cm::check(E[e].ck2 == Ec, "connecting edge");
        tree.insert(e);
        int rD = CLS[D].m, rE = CLS[Ec].m;
        if (rD == m && rE == m - 1)
            gamma[m] = mul2(gamma[m - 1], E[e].t);
        else if (rD == m - 1 && rE == m)
            gamma[m] = mul2(gamma[m - 1], ginv(E[e].t));
        else
            cm::fail("unexpected roots");
    }
    cm::check(tree.size() == CLS_ORDER.size() - 1, "maximal tree");
    log(cm::fmt("tree edges %zu, non-tree edges %zu", tree.size(), E.size() - tree.size()));

    // symbols
    vector<LMat> MAT;
    vector<string> NAME;
    auto newsym = [&](const LMat& x, const string& nm) {
        MAT.push_back(x);
        NAME.push_back(nm);
        return (int)MAT.size() - 1;
    };
    map<int, vector<int>> vsym;
    for (int m = 0; m <= M; m++)
        for (size_t i = 0; i < GENS[m].size(); i++)
            vsym[m].push_back(newsym(conjg(gamma[m], GENS[m][i]), cm::fmt("v%d_%zu", m, i)));
    map<pair<int, Sub>, int> tsym;
    for (int ck : CLS_ORDER)
        for (auto& [s, t] : CLS[ck].tmov) tsym[{ck, s}] = newsym(conjg(gamma[CLS[ck].m], t), "t");
    vector<int> ksym(E.size(), -1);
    for (size_t e = 0; e < E.size(); e++)
        if (!tree.count(e))
            ksym[e] = newsym(mul2(mul2(gamma[CLS[E[e].ck2].m], E[e].t), ginv(gamma[CLS[E[e].ck].m])), "k");
    auto vword = [&](int m, const tz::Word& w) {
        tz::Word o;
        for (auto [i, s] : w) o.push_back({vsym[m][i], s});
        return o;
    };
    auto word_local = [&](int ck, const LMat& x) -> tz::Word {
        Cls& c = CLS[ck];
        int m = c.m;
        auto it = WORD[m].find(x);
        if (it != WORD[m].end() && c.Pset.count(x)) return vword(m, it->second);
        for (auto& [s, t] : c.tmov) {
            LMat p = mul2(t, x);
            auto jt = WORD[m].find(p);
            if (jt != WORD[m].end() && c.Pset.count(p)) {
                tz::Word o{{tsym[{ck, s}], -1}};
                auto v = vword(m, jt->second);
                o.insert(o.end(), v.begin(), v.end());
                return o;
            }
        }
        cm::fail("element not in the local group");
    };
    auto local_elements = [&](int ck) {
        Cls& c = CLS[ck];
        vector<LMat> out = c.P;
        for (auto& [s, t] : c.tmov) {
            LMat ti = ginv(t);
            for (auto& p : c.P) out.push_back(mul2(ti, p));
        }
        return out;
    };
    auto cat = [](initializer_list<tz::Word> ws) {
        tz::Word o;
        for (auto& w : ws) o.insert(o.end(), w.begin(), w.end());
        return tz::freereduce(o);
    };
    vector<tz::Word> rels;
    for (int m = 0; m <= M; m++)
        for (auto& x : WORD_ORDER[m])
            for (size_t i = 0; i < GENS[m].size(); i++) {
                LMat y = mul2(x, GENS[m][i]);
                rels.push_back(cat({vword(m, WORD[m][x]), {{vsym[m][i], 1}}, tz::inverse(vword(m, WORD[m][y]))}));
            }
    for (int ck : CLS_ORDER) {
        Cls& c = CLS[ck];
        if (c.tmov.empty()) continue;
        auto els = local_elements(ck);
        for (auto& [s, t] : c.tmov)
            for (auto& x : els) {
                LMat y = mul2(ginv(t), x);
                rels.push_back(cat({{{tsym[{ck, s}], -1}}, word_local(ck, x), tz::inverse(word_local(ck, y))}));
            }
    }
    auto kw = [&](int e) { return ksym[e] < 0 ? tz::Word{} : tz::Word{{ksym[e], 1}}; };
    for (size_t e = 0; e < E.size(); e++)
        for (auto& g : local_elements(E[e].ck)) {
            if (g == I4) continue;
            LMat psi = conjg(E[e].t, g);
            rels.push_back(
                cat({kw(e), word_local(E[e].ck, g), tz::inverse(kw(e)), tz::inverse(word_local(E[e].ck2, psi))}));
        }
    for (size_t e1 = 0; e1 < E.size(); e1++)
        for (int e2 : SUBE[E[e1].ck2]) {
            vector<int> posC;
            for (int i : E[e2].pos) posC.push_back(E[e1].pos[i]);
            int e3 = EID.at({E[e1].ck, posC});
            cm::check(E[e3].ck2 == E[e2].ck2, "composable pair");
            LMat g = mul2(mul2(E[e2].t, E[e1].t), ginv(E[e3].t));
            rels.push_back(cat({kw(e2), kw(e1), tz::inverse(kw(e3)), tz::inverse(word_local(E[e2].ck2, g))}));
        }
    log(cm::fmt("raw presentation: %zu symbols, %zu relators", MAT.size(), rels.size()));
    vector<LMat> MATI;
    for (auto& x : MAT) MATI.push_back(ginv(x));
    int bad = 0;
    for (auto& w : rels) {
        LMat x = I4;
        for (auto [a, s] : w) x = mul2(x, s == 1 ? MAT[a] : MATI[a]);
        bad += x != I4;
    }
    log(cm::fmt("relators not satisfied by the matrices: %d", bad));
    cm::check(bad == 0, "relators");
    auto res = tz::tietze(MAT.size(), rels);
    log(cm::fmt("after Tietze elimination: %zu generators, %zu relators", res.alive.size(), res.rels.size()));
    set<string> nm;
    for (int a : res.alive) nm.insert(NAME[a]);
    string s = "[";
    for (auto& x : nm) s += (s.size() > 1 ? ", '" : "'") + x + "'";
    log("surviving generators: " + s + "]");
    cm::check(res.alive.size() == 2, "two generators remain");
    LMat delta = norm(word(5, {1, 2, 3, 4})), s1i = norm(word(5, {-1}));
    cm::check(MAT[res.alive[0]] == delta && MAT[res.alive[1]] == s1i,
              "the remaining generators are a = s1 s2 s3 s4 and b = s1^-1 modulo scalars");
    log("the remaining generators are a = s1 s2 s3 s4 and b = s1^-1 (modulo scalars)");
    FILE* f = fopen(cm::fmt("cog_tietze_M%d.txt", M).c_str(), "w");
    fprintf(f, "%zu\n", res.rels.size());
    for (auto& w : res.rels) {
        for (auto [a, sg] : w) fprintf(f, "%c", a == res.alive[0] ? (sg > 0 ? 'a' : 'A') : (sg > 0 ? 'b' : 'B'));
        fprintf(f, "\n");
    }
    fclose(f);
    log(cm::fmt("wrote cog_tietze_M%d.txt", M));
}
