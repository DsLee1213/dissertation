// (C19) The energy argument (Section 15.3). Appendix A of the dissertation; see README.md.
// energy_core.h: (6,2): conditions (a), (b) and (b') of Chapter 11 for the energy of the splitting type, included by
// energy_check, local_core.h, energy_closure and detours.
// Vertices of the building of PGL_5(F_2((u))), u = t^-1, are lattices B O^5 (B a 5x5 matrix over F_2[t,t^-1], columns =
// basis).  E_B(k) = { y : deg_t y <= k, val_t(J_B y) >= 0 }, J_B = B^* N B, N the invariant Hermitian form; d(k) =
// dim E_B(k) and d(k)-d(k-1) = #{i : a_i >= -k} give the splitting type a_1 >= ... >= a_5 (sum -5).  Energy
// E = sum (a_i+1)^2; E <= 4 exactly for the three types of Y.  For a vertex v with E(v) > 4 we test
//   (a)  the neighbors of smaller energy form a nonempty connected subgraph of Link(v) (incidence of subspaces);
//   (b)  every neighbor of equal energy is incident with a neighbor of smaller energy;
//   (b') every such edge has a two-step detour through a neighbor of equal energy.
// Lattice files (n6_reps.txt): a count, then for each lattice a name and 25 entries "k e1 .. ek" (t-exponents), row
// by row.
#include <bits/stdc++.h>
using namespace std;
const int NB = 1024, OFF = 512;
typedef bitset<NB> P;
static inline void setb(P& a, int e) {
    if (e + OFF < 0 || e + OFF >= NB) {
        fprintf(stderr, "exponent overflow %d\n", e);
        exit(3);
    }
    a.flip(e + OFF);
}
P pmul(const P& a, const P& b) {
    P r;
    if (a.none() || b.none()) return r;
    int alo = a._Find_first();
    for (int i = alo; i < NB; i = a._Find_next(i)) {
        int sh = i - OFF;
        if (sh >= 0)
            r ^= (b << sh);
        else
            r ^= (b >> (-sh));
    }
    return r;
}
P pconj(const P& a) {
    P r;
    for (int i = a._Find_first(); i < NB; i = a._Find_next(i)) setb(r, -(i - OFF));
    return r;
}
int pdeg(const P& a) {
    int d = -100000;
    for (int i = a._Find_first(); i < NB; i = a._Find_next(i)) d = i - OFF;
    return d;
}
int pval(const P& a) {
    int i = a._Find_first();
    return i < NB ? i - OFF : 100000;
}
P mono(int e) {
    P r;
    setb(r, e);
    return r;
}
typedef array<P, 25> M5;
M5 mmul(const M5& A, const M5& B) {
    M5 C;
    for (int i = 0; i < 5; i++)
        for (int j = 0; j < 5; j++) {
            P s;
            for (int k = 0; k < 5; k++) s ^= pmul(A[i * 5 + k], B[k * 5 + j]);
            C[i * 5 + j] = s;
        }
    return C;
}
M5 cT(const M5& A) {
    M5 C;
    for (int i = 0; i < 5; i++)
        for (int j = 0; j < 5; j++) C[i * 5 + j] = pconj(A[j * 5 + i]);
    return C;
}
M5 Nform() {
    M5 N;
    for (int i = 0; i < 5; i++) {
        setb(N[i * 5 + i], -1);
        setb(N[i * 5 + i], 1);
        if (i + 1 < 5) {
            setb(N[(i + 1) * 5 + i], 0);
            setb(N[(i + 1) * 5 + i], 1);
            setb(N[i * 5 + i + 1], -1);
            setb(N[i * 5 + i + 1], 0);
        }
    }
    return N;
}
M5 NN;
// ---------------------------------------------------------------- subspaces of F_2^5
vector<uint32_t> subsMask;
vector<vector<int>> subsBasis;
vector<int> subsDim;
vector<vector<char>> INC;
vector<M5> BWm;
void build_subspaces() {
    set<uint32_t> seen;
    for (int d = 1; d <= 4; d++) {
        // enumerate subspaces as closures of d-subsets of nonzero vectors, dedup by member mask
        vector<int> vecs;
        for (int v = 1; v < 32; v++) vecs.push_back(v);
        function<void(int, vector<int>&)> rec = [&](int start, vector<int>& cur) {
            if ((int)cur.size() == d) {
                uint32_t mem = 1u;  // bit v set if v in span; bit 0 = zero vector
                vector<int> span = {0};
                for (int b : cur) {
                    vector<int> ns = span;
                    for (int x : span) ns.push_back(x ^ b);
                    span = ns;
                }
                set<int> ss(span.begin(), span.end());
                if ((int)ss.size() != (1 << d)) return;
                mem = 0;
                for (int x : ss) mem |= 1u << x;
                if (seen.count(mem)) return;
                seen.insert(mem);
                subsMask.push_back(mem);
                subsBasis.push_back(cur);
                subsDim.push_back(d);
                return;
            }
            for (int i = start; i < (int)vecs.size(); i++) {
                cur.push_back(vecs[i]);
                rec(i + 1, cur);
                cur.pop_back();
            }
        };
        vector<int> cur;
        rec(0, cur);
    }
    int n = subsMask.size();
    INC.assign(n, vector<char>(n, 0));
    for (int a = 0; a < n; a++)
        for (int b = 0; b < n; b++)
            if (a != b) {
                uint32_t A = subsMask[a], B = subsMask[b];
                if (subsDim[a] < subsDim[b] && (A & B) == A) INC[a][b] = INC[b][a] = 1;
            }
    // BW: columns = basis of W (constant vectors) and u * (standard vectors completing it); u = t^-1
    for (int s = 0; s < n; s++) {
        M5 B;
        int col = 0;
        vector<int> basis = subsBasis[s];
        for (int b : basis) {
            for (int i = 0; i < 5; i++)
                if (b >> i & 1) setb(B[i * 5 + col], 0);
            col++;
        }
        vector<int> cur = basis;  // greedy completion by standard vectors
        for (int e = 0; e < 5 && col < 5; e++) {
            int v = 1 << e;  // v independent of current span?
            vector<int> span = {0};
            for (int b : cur) {
                vector<int> ns = span;
                for (int x : span) ns.push_back(x ^ b);
                span = ns;
            }
            bool in = false;
            for (int x : span)
                if (x == v) in = true;
            if (in) continue;
            cur.push_back(v);
            setb(B[e * 5 + col], -1);
            col++;
        }
        if (col != 5) {
            fprintf(stderr, "BW construction failed\n");
            exit(4);
        }
        BWm.push_back(B);
    }
    fprintf(stderr, "subspaces: %d\n", n);
}
// ---------------------------------------------------------------- splitting type
struct BitRow {
    vector<uint64_t> w;
};
vector<int> stype_win(const M5& J, int L, int K, bool& ok) {
    int ne = K - L + 1, nun = 5 * ne, nw = (nun + 63) / 64;
    int jmin = 100000;
    for (auto& x : J)
        if (x.any()) jmin = min(jmin, pval(x));
    int fmin = L + jmin;
    if (fmin > -1) {
        ok = false;
        return {};
    }
    int nf = -fmin;  // f in [fmin,-1]
    vector<vector<uint64_t>> rows(5 * nf, vector<uint64_t>(nw, 0));
    for (int i = 0; i < 5; i++)
        for (int j = 0; j < 5; j++) {
            const P& x = J[i * 5 + j];
            for (int b = x._Find_first(); b < NB; b = x._Find_next(b)) {
                int d = b - OFF;
                int elo = max(L, fmin - d), ehi = min(K, -1 - d);
                for (int e = elo; e <= ehi; e++) {
                    int f = d + e;
                    int col = (e - L) * 5 + j;
                    rows[i * nf + (f - fmin)][col >> 6] ^= 1ULL << (col & 63);
                }
            }
        }
    // drop zero rows
    vector<vector<uint64_t>> R;
    R.reserve(rows.size());
    for (auto& r : rows) {
        bool z = true;
        for (auto w : r)
            if (w) {
                z = false;
                break;
            }
        if (!z) R.push_back(std::move(r));
    }
    vector<char> piv(nun, 0);
    int r = 0, nr = R.size();
    for (int c = 0; c < nun && r < nr; c++) {
        int w = c >> 6;
        uint64_t bit = 1ULL << (c & 63);
        int p = -1;
        for (int i = r; i < nr; i++)
            if (R[i][w] & bit) {
                p = i;
                break;
            }
        if (p < 0) continue;
        swap(R[r], R[p]);
        for (int i = r + 1; i < nr; i++)
            if (R[i][w] & bit)
                for (int q = w; q < nw; q++) R[i][q] ^= R[r][q];
        piv[c] = 1;
        r++;
    }
    // (forward elimination suffices: the pivot set of the row echelon form equals that of the reduced form)
    vector<int> dk(ne, 0);
    int cnt = 0;
    for (int e = L; e <= K; e++) {
        for (int j = 0; j < 5; j++)
            if (!piv[(e - L) * 5 + j]) cnt++;
        dk[e - L] = cnt;
    }
    auto d = [&](int k) { return k < L ? 0 : dk[k - L]; };
    vector<int> a;
    int prev = 0;
    for (int k = L; k <= K; k++) {
        int c = d(k) - d(k - 1);
        for (int q = 0; q < c - prev; q++) a.push_back(-k);
        prev = c;
    }
    int sum = 0;
    for (int x : a) sum += x;
    ok = ((int)a.size() == 5 && sum == -5 && d(K) - d(K - 1) == 5);
    sort(a.rbegin(), a.rend());
    return a;
}
vector<int> stype(const M5& B) {
    M5 J = mmul(mmul(cT(B), NN), B);
    int jmax = -100000;
    for (auto& x : J)
        if (x.any()) jmax = max(jmax, pdeg(x));
    int K = 6, extra = 8;
    for (int attempt = 0; attempt < 8; attempt++) {
        int L = -(max(jmax, 0)) - K - extra;
        bool ok;
        vector<int> a = stype_win(J, L, K, ok);
        if (ok) return a;
        K += 6;
        extra *= 2;
    }
    fprintf(stderr, "splitting type failed\n");
    exit(5);
}
int energy(const vector<int>& a) {
    int s = 0;
    for (int x : a) s += (x + 1) * (x + 1);
    return s;
}
// ---------------------------------------------------------------- Hermite normal form over F_2[[u]], u = t^-1, modulo u^D
// convert t-exponent polynomial to u-exponent (e_u = -e_t) and back
P t2u(const P& a) { return pconj(a); }
P u2t(const P& a) { return pconj(a); }
P ptrunc(const P& a, int D) {
    P r = a;
    for (int i = r._Find_first(); i < NB; i = r._Find_next(i))
        if (i - OFF >= D) r.reset(i);
    return r;
}
P pinv_series(const P& a, int D) {  // a = 1 + ... (val 0): the inverse modulo u^D, coefficient by coefficient
    P inv;
    vector<int> ac(D, 0), ic(D, 0);
    for (int i = a._Find_first(); i < NB; i = a._Find_next(i)) {
        int e = i - OFF;
        if (e >= 0 && e < D) ac[e] = 1;
    }
    ic[0] = 1;
    for (int n = 1; n < D; n++) {
        int s = 0;
        for (int k = 1; k <= n; k++) s ^= ac[k] & ic[n - k];
        ic[n] = s;
    }
    for (int n = 0; n < D; n++)
        if (ic[n]) setb(inv, n);
    return inv;
}
int detval_u(const M5& Bt) {  // u-valuation of det (det is a monomial t^e; val_u = -e), by Laplace expansion
    int perm[5] = {0, 1, 2, 3, 4};
    P tot;
    do {
        P term = mono(0);
        for (int i = 0; i < 5 && term.any(); i++) term = pmul(term, Bt[i * 5 + perm[i]]);
        tot ^= term;
    } while (next_permutation(perm, perm + 5));
    if (tot.count() != 1) {
        fprintf(stderr, "determinant not a monomial\n");
        exit(7);
    }
    return -pval(tot);
}
M5 hnf(const M5& Bt, int Du) {  // Du = u-valuation of det Bt
    M5 B;
    for (int q = 0; q < 25; q++) B[q] = t2u(Bt[q]);
    int v = 100000;
    for (auto& x : B)
        if (x.any()) v = min(v, pval(x));
    for (auto& x : B) {
        if (v > 0)
            x >>= v;
        else if (v < 0)
            x <<= (-v);
    }
    int D = Du - 5 * v;
    if (D < 0) {
        fprintf(stderr, "hnf: negative index\n");
        exit(6);
    }
    int T = D + 1;
    M5 H = B;
    for (auto& x : H) x = ptrunc(x, T);
    for (int i = 0; i < 5; i++) {
        int bj = -1, bv = 100000;
        for (int j = i; j < 5; j++) {
            int pv = pval(H[i * 5 + j]);
            if (pv < bv) {
                bv = pv;
                bj = j;
            }
        }
        if (bj < 0 ||
            bv >=
                T) {  // row i vanishes mod u^T in the remaining columns: the pivot is u^D-type; use the column u^D e_i
            bv = D;
            bj = i;
            P col[5];
            for (int r = 0; r < 5; r++) col[r].reset();
            setb(col[i], D);
            // replace column i by u^D e_i after moving the old column i out (it is a combination of the others mod u^T)
            for (int r = 0; r < 5; r++) H[r * 5 + i] = col[r];
        } else if (bj != i)
            for (int r = 0; r < 5; r++) swap(H[r * 5 + i], H[r * 5 + bj]);
        P unit = H[i * 5 + i] >> bv;
        P uinv = pinv_series(unit, T);
        for (int r = 0; r < 5; r++) H[r * 5 + i] = ptrunc(pmul(H[r * 5 + i], uinv), T);
        for (int j = i + 1; j < 5; j++) {
            if (H[i * 5 + j].none()) continue;
            P q = H[i * 5 + j] >> bv;
            for (int r = 0; r < 5; r++) H[r * 5 + j] = ptrunc(H[r * 5 + j] ^ pmul(q, H[r * 5 + i]), T);
        }
    }
    for (int j = 0; j < 5; j++)
        for (int r = j + 1; r < 5; r++) {
            int dr = pval(H[r * 5 + r]);
            P x = H[r * 5 + j];
            P high = x;
            for (int b = high._Find_first(); b < NB; b = high._Find_next(b))
                if (b - OFF < dr) high.reset(b);
            if (high.none()) continue;
            P q = high >> dr;
            for (int rr = 0; rr < 5; rr++) H[rr * 5 + j] = ptrunc(H[rr * 5 + j] ^ pmul(q, H[rr * 5 + r]), T);
        }
    M5 Ht;
    for (int q = 0; q < 25; q++) Ht[q] = u2t(H[q]);
    return Ht;
}
string keyof(const M5& H) {
    string s;
    for (auto& x : H) {
        for (int b = x._Find_first(); b < NB; b = x._Find_next(b)) s += to_string(b - OFF) + ",";
        s += ";";
    }
    return s;
}
// ---------------------------------------------------------------- the check
struct Res {
    vector<int> t;
    int E;
    bool a, b, bp;
    int ndown, nhor, nbad;
};
bool nodetour = false;
int hdet(const M5& H) {
    int d = 0;
    for (int i = 0; i < 5; i++) d += -pdeg(H[i * 5 + i]);
    return d;
}  // u-valuation of det of an HNF (diagonal u^{d_i})
Res check(const M5& v, vector<M5>* nbrs = nullptr, vector<int>* nE = nullptr) {
    Res R;
    R.t = stype(v);
    R.E = energy(R.t);
    int n = subsMask.size();
    vector<int> En(n);
    vector<M5> NBm(n);
    int Dv = hdet(v);
    for (int s = 0; s < n; s++) {
        NBm[s] = hnf(mmul(v, BWm[s]), Dv + 5 - subsDim[s]);
        En[s] = energy(stype(NBm[s]));
    }
    if (nbrs) *nbrs = NBm;
    if (nE) *nE = En;
    if (R.E <= 4) {
        R.a = R.b = R.bp = true;
        R.ndown = R.nhor = R.nbad = 0;
        return R;
    }
    vector<int> down, hor;
    for (int s = 0; s < n; s++) {
        if (En[s] < R.E)
            down.push_back(s);
        else if (En[s] == R.E)
            hor.push_back(s);
    }
    R.ndown = down.size();
    R.nhor = hor.size();
    vector<char> seen(n, 0);
    if (!down.empty()) {
        vector<int> st = {down[0]};
        seen[down[0]] = 1;
        vector<char> isd(n, 0);
        for (int s : down) isd[s] = 1;
        while (!st.empty()) {
            int x = st.back();
            st.pop_back();
            for (int y = 0; y < n; y++)
                if (isd[y] && !seen[y] && INC[x][y]) {
                    seen[y] = 1;
                    st.push_back(y);
                }
        }
    }
    int cnt = 0;
    for (int s : down)
        if (seen[s]) cnt++;
    R.a = !down.empty() && cnt == (int)down.size();
    R.b = true;
    R.bp = true;
    R.nbad = 0;
    for (int h : hor) {
        bool ok = false;
        for (int s : down)
            if (INC[h][s]) {
                ok = true;
                break;
            }
        if (ok) continue;
        R.b = false;
        R.nbad++;
        if (nodetour) {
            R.bp = false;
            continue;
        }
        // (b'): a two-step detour v - w' - w with w' horizontal, (v,w') and (w',w) each with a common lower neighbor
        vector<M5> nbw;
        vector<int> Ew;
        nodetour = true;
        check(NBm[h], &nbw, &Ew);
        nodetour = false;
        map<string, int> posw;
        for (int s2 = 0; s2 < n; s2++) posw[keyof(nbw[s2])] = s2;
        bool found = false;
        for (int h2 : hor) {
            if (h2 == h || !INC[h][h2]) continue;
            bool c1 = false;
            for (int s2 : down)
                if (INC[h2][s2]) {
                    c1 = true;
                    break;
                }
            if (!c1) continue;
            auto it = posw.find(keyof(NBm[h2]));
            if (it == posw.end()) continue;
            int p2 = it->second;
            for (int s2 = 0; s2 < n; s2++)
                if (Ew[s2] < R.E && INC[p2][s2]) {
                    found = true;
                    break;
                }
            if (found) break;
        }
        if (!found) R.bp = false;
    }
    return R;
}
M5 readLat(FILE* f, std::string* name = nullptr) {
    char nm[64];
    if (fscanf(f, "%63s", nm) != 1) exit(2);
    if (name) *name = nm;
    M5 B;
    for (int q = 0; q < 25; q++) {
        int k;
        if (fscanf(f, "%d", &k) != 1) exit(2);
        for (int i = 0; i < k; i++) {
            int e;
            if (fscanf(f, "%d", &e) != 1) exit(2);
            setb(B[q], e);
        }
    }
    return B;
}
void printType(const vector<int>& t) {
    printf("(");
    for (size_t i = 0; i < t.size(); i++) printf("%d%s", t[i], i + 1 < t.size() ? "," : "");
    printf(")");
}
