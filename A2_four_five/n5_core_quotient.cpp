// (C7) The quotient near the core. Appendix A of the dissertation; see README.md.
// n5_core_quotient: from n5_core_links.txt (certified local data at the representatives L_0..L_M, written by
// n5_core_links) build
//   * the H-orbits of simplices of Delta whose vertices all have level <= M: rooted orbits are stab_H(L_m)-orbits of
//     flags of simplices of Link(L_m), glued along the certified transporters (re-rooting at every vertex);
//   * setwise stabilizer orders and the orbifold Euler characteristic, with the bookkeeping check sum_sigma
//     |V(sigma)|/|stab sigma| = N_k sum_m 1/|stab L_m|;
//   * the quotient Delta'/H of the barycentric subdivision (H acts without inversions) and a presentation of pi_1(Q_M)
//     from a spanning tree, simplified by Tietze moves.            usage: n5_core_quotient [M]
#include "n5_core.hpp"
#include "../lib/pi1.hpp"
using namespace std;
using namespace f2;
using lat::Sub;
using lat::CMat;
using cm::Q;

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
typedef vector<Simp> Chain;       // S_0 c S_1 c ... (S_0 may be empty)
typedef array<uint64_t, 4> CKey;  // (m << 8 | length, codes)
static CKey ckey(int m, const Chain& ch) {
    CKey k{(uint64_t)m << 8 | ch.size(), 0, 0, 0};
    for (size_t i = 0; i < ch.size(); i++) k[i + 1] = ch[i];
    return k;
}

map<int, core::Rep> DATA;
int MAXM;
map<int, vector<CMat>> IMG;
map<int, int> KER, STAB;
map<pair<int, Sub>, int> LEVEL;
map<pair<int, Sub>, const core::OrbitRec*> VREC;
map<pair<int, Sub>, LMat> GSINV;
map<CKey, int> CREP;
vector<int> CSTAB;
vector<pair<int, Chain>> CHAIN;  // rooted chain orbits: id -> stabilizer, representative
static Simp act(const CMat& M, Simp c) {
    vector<Sub> v;
    for (Sub x : verts(c)) v.push_back(lat::acts(M, x));
    return mk(v);
}
int chain_id(int m, const Chain& ch) {
    CKey k = ckey(m, ch);
    auto it = CREP.find(k);
    if (it != CREP.end()) return it->second;
    set<CKey> orb;
    for (auto& M : IMG[m]) {
        Chain c2;
        for (Simp S : ch) c2.push_back(act(M, S));
        orb.insert(ckey(m, c2));
    }
    int id = CSTAB.size();
    CSTAB.push_back(IMG[m].size() / orb.size());
    const CKey& r = *orb.begin();
    Chain rc;
    for (size_t i = 0; i < ch.size(); i++) rc.push_back(r[i + 1]);
    CHAIN.push_back({m, rc});
    for (auto& c : orb) CREP[c] = id;
    return id;
}
static Sub transport_sub(const LMat& h, int m, const Sub* x, int mp) {
    LMat Lam = x ? n5::Lm(m) * lat::BW(*x, 4) : n5::Lm(m);
    Sub t;
    cm::check(lat::link_vertex(n5::Lminv(mp) * h * Lam, t), "transport is not a link vertex");
    return t;
}
// the same chain of Delta-simplices, re-rooted at the representative of the vertex s of S_0
pair<int, Chain> reroot(int m, const Chain& ch, Sub s) {
    auto rec = VREC[{m, s}];
    int mp = rec->level;
    cm::check(rec->has_h, "no transporter recorded");
    LMat h = norm(rec->h * GSINV[{m, s}]);
    cm::check(lat::key(h * n5::Lm(m) * lat::BW(s, 4)) == lat::key(n5::Lm(mp)), "re-rooting transporter");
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
struct UF {
    vector<int> p;
    int find(int a) {
        while ((int)p.size() <= a) p.push_back(p.size());
        while (p[a] != a) {
            p[a] = p[p[a]];
            a = p[a];
        }
        return a;
    }
    void unite(int a, int b) {
        a = find(a);
        b = find(b);
        if (a != b) p[max(a, b)] = min(a, b);
    }
};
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
struct Info {
    int m;
    Chain chain;
    int stab;
    vector<int> members;
};
cm::Timer TM;
void log(const string& s) {
    printf("[%5.0fs] %s\n", TM.sec(), s.c_str());
    fflush(stdout);
}
map<int, vector<Chain>> CHAINS;

vector<pair<int, Info>> build_r(int M, int r) {
    UF uf;
    vector<int> ids;
    set<int> idset;
    for (int m = 0; m <= min(M, MAXM); m++)
        for (auto& ch : CHAINS[r]) {
            bool ok = true;
            for (Sub s : verts(ch.back()))
                if (LEVEL[{m, s}] > M) {
                    ok = false;
                    break;
                }
            if (!ok) continue;
            int id = chain_id(m, ch);
            if (idset.insert(id).second) ids.push_back(id);
            uf.find(id);
        }
    for (int id : ids) {
        auto [m, ch] = CHAIN[id];
        for (Sub s : verts(ch[0])) {
            auto rr = reroot(m, ch, s);
            int id2 = chain_id(rr.first, rr.second);
            cm::check(idset.count(id2), "re-rooted chain outside the truncation");
            uf.unite(id, id2);
        }
    }
    map<int, vector<int>> classes;
    for (int id : ids) classes[uf.find(id)].push_back(id);
    vector<pair<int, Info>> info;
    for (auto& [root, mem] : classes) {
        auto [m, ch] = CHAIN[root];
        int same = 1;
        for (Sub s : verts(ch[0])) {
            auto rr = reroot(m, ch, s);
            if (chain_id(rr.first, rr.second) == root) same++;
        }
        info.push_back({root, Info{m, ch, KER[m] * CSTAB[root] * same, mem}});
    }
    log(cm::fmt("   level <= %d: chains of length %d: %zu rooted orbits -> %zu unrooted", M, r + 1, ids.size(),
                info.size()));
    return info;
}

void report(int M) {
    log(cm::fmt("=== truncation level M = %d ===", M));
    vector<vector<pair<int, Info>>> R;
    for (int r = 0; r < 3; r++) R.push_back(build_r(M, r));
    auto& simp = R[0];
    for (int k = 0; k < 4; k++) {
        int cnt = 0;
        Q mass;
        for (auto& [id, v] : simp)
            if (card(v.chain[0]) == k) {
                cnt++;
                mass = mass + Q(1, v.stab);
            }
        log(cm::fmt("   %d-simplex orbits: %d, sum 1/|stab| = %s", k, cnt, mass.str().c_str()));
    }
    Q chi;
    long chit = 0;
    for (auto& [id, v] : simp) {
        int k = card(v.chain[0]);
        chi = chi + Q(k % 2 ? -1 : 1, v.stab);
        chit += k % 2 ? -1 : 1;
    }
    log(cm::fmt("   orbifold Euler characteristic of Q_%d: %s ;  topological chi(Q_%d) = %ld", M, chi.str().c_str(), M,
                chit));
    for (int k = 0; k < 4; k++) {
        Q lhs, rhs;
        for (auto& [id, v] : simp)
            if (card(v.chain[0]) == k) lhs = lhs + Q(1 + k, v.stab);
        for (int m = 0; m <= min(M, MAXM); m++) {
            int nl = 0;
            for (Simp S : LS[k]) {
                bool ok = true;
                for (Sub s : verts(S)) ok &= LEVEL[{m, s}] <= M;
                nl += ok;
            }
            rhs = rhs + Q(nl, STAB[m]);
        }
        log(cm::fmt("   check k=%d: sum_sigma |V(sigma)|/|stab sigma| = %s  vs  N_k * sum_m 1/|stab L_m| = %s  %s", k,
                    lhs.str().c_str(), rhs.str().c_str(), lhs == rhs ? "OK" : "MISMATCH"));
        cm::check(lhs == rhs, "orbit bookkeeping");
    }
    // pi_1 of Q_M from the barycentric subdivision: vertices = simplex orbits, edges = orbits of pairs, faces = triples
    map<pair<int, int>, int> cls;  // (r, rooted id) -> index of its unrooted class in R[r]
    for (int r = 0; r < 3; r++)
        for (size_t i = 0; i < R[r].size(); i++)
            for (int mem : R[r][i].second.members) cls[{r, mem}] = i;
    auto sub_cls = [&](int r, int m, const Chain& ch, vector<int> idx) {
        Chain c;
        for (int i : idx) c.push_back(ch[i]);
        return cls.at({r, chain_id(m, c)});
    };
    int nV = simp.size(), nE = R[1].size();
    vector<pair<int, int>> ends;
    for (auto& [id, v] : R[1]) ends.push_back({sub_cls(0, v.m, v.chain, {0}), sub_cls(0, v.m, v.chain, {1})});
    vector<array<int, 3>> faces;
    for (auto& [id, v] : R[2])
        faces.push_back(
            {sub_cls(1, v.m, v.chain, {0, 1}), sub_cls(1, v.m, v.chain, {1, 2}), sub_cls(1, v.m, v.chain, {0, 2})});
    log(cm::fmt("   Delta'/H restricted to level <= %d: %d vertices, %d edges, %zu triangles; chi = %ld", M, nV, nE,
                faces.size(), (long)nV - nE + (long)faces.size()));
    vector<vector<pair<int, int>>> adj(nV);
    for (int i = 0; i < nE; i++) {
        adj[ends[i].first].push_back({ends[i].second, i});
        adj[ends[i].second].push_back({ends[i].first, i});
    }
    vector<char> seen(nV, 0), tree(nE, 0);
    seen[0] = 1;
    vector<int> fr{0};
    int reached = 1;
    while (!fr.empty()) {
        vector<int> nw;
        for (int a : fr)
            for (auto [b, i] : adj[a])
                if (!seen[b]) {
                    seen[b] = 1;
                    tree[i] = 1;
                    nw.push_back(b);
                    reached++;
                }
        fr = nw;
    }
    cm::check(reached == nV, "quotient not connected");
    vector<int> gidx(nE, -1);
    int ng = 0;
    for (int i = 0; i < nE; i++)
        if (!tree[i]) gidx[i] = ng++;
    vector<pi1::Word> rels;
    for (auto& f : faces) {
        pi1::Word w;
        int sg[3] = {1, 1, -1};
        for (int j = 0; j < 3; j++)
            if (gidx[f[j]] >= 0) w.push_back({gidx[f[j]], sg[j]});
        rels.push_back(w);
    }
    log(cm::fmt("   presentation of pi_1(Q_%d): %d generators, %zu relators", M, ng, rels.size()));
    auto res = pi1::simplify_presentation(ng, rels);
    log(cm::fmt("   Tietze simplification: %d generators, %zu relators remain%s", res.ngens, res.rels.size(),
                res.ngens == 0 ? cm::fmt("  => pi_1(Q_%d) = 1", M).c_str() : ""));
    if (res.ngens)
        log(cm::fmt("   H_1(Q_%d; Z) = Z^%d + %s", M, res.h1_free,
                    res.h1_tors.empty() ? "0" : pi1::torstr(res.h1_tors).c_str()));
}

int main(int argc, char** argv) {
    cm::chdir_data(argv[0]);
    DATA = core::read("n5_core_links.txt");
    MAXM = DATA.rbegin()->first;
    int MSHOW = argc > 1 ? atoi(argv[1]) : MAXM;
    for (auto& [m0, d] : DATA) {
        int m = m0;
        LMat B = n5::Lm(m), Bi = n5::Lminv(m);
        auto img = core::image(d.stab, m);
        IMG[m] = vector<CMat>(img.begin(), img.end());
        KER[m] = d.stab.size() / img.size();
        STAB[m] = d.stab.size();
        for (auto& rec : d.orbits)
            for (Sub s : rec.orbit) {
                VREC[make_pair(m, s)] = &rec;
                LEVEL[make_pair(m, s)] = rec.level;
            }
        for (auto& rec : d.orbits)
            for (auto& g : d.stab) {
                Sub s = lat::acts(n5::resimg(g, B, Bi), rec.srep);
                if (!GSINV.count(make_pair(m, s))) GSINV[make_pair(m, s)] = ninv(g);
            }
        for (Sub s : n5::subs()) cm::check(GSINV.count(make_pair(m, s)), "orbit representative transport");
    }
    LS[0] = {mk({})};
    for (Sub s : n5::subs()) LS[1].push_back(mk({s}));
    for (auto& e : n5::edges()) LS[2].push_back(mk({e.first, e.second}));
    for (auto& t : n5::tris()) LS[3].push_back(mk({t[0], t[1], t[2]}));
    for (auto& v : LS) SIMS.insert(SIMS.end(), v.begin(), v.end());
    for (int r = 0; r < 3; r++) CHAINS[r] = all_chains(r);
    for (int M = 0; M <= MSHOW; M++) report(M);
}
