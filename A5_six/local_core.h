// (C19) The energy argument (Section 15.3). Appendix A of the dissertation; see README.md.
// local_core.h: (6,2): the local model (a, M) of a vertex (Lemma 15.4), included by admissible_M, signature_check and
// far_check.  A Birkhoff frame of E_v (sections phi_i of E_v(-a_i) with independent top coefficients) gives the
// splitting type a, the matrix T of the fiber basis eps_i = top coefficients of phi_i in the lattice basis (fiber at
// infinity = Lambda/u Lambda), and the residue pairing M_ij = [t^{a_i}] (Phi^* J Phi)_ij between the fibers at infinity
// and at 0.  For a label W (in lattice-basis coordinates) put W_eps = T^{-1} W and W' = ann_M(W_eps); then
//   d_W(k) = sum_{a_i+k>=0} (a_i+k)
//            + dim{(tau,pi): tau in W_eps, pi in W', supports in {a_i+k>=-1}, tau_i = pi_i if a_i+k = -1}.
#include "energy_core.h"
struct Frame {
    vector<int> a;
    int T[5][5];
    int M[5][5];
    bool ok;
};
// full nullspace computation for the section problem, returning echelon basis vectors (as Laurent vectors)
Frame frame(const M5& B) {
    Frame Fr;
    Fr.ok = false;
    M5 J = mmul(mmul(cT(B), NN), B);
    vector<int> a = stype(B);
    Fr.a = a;
    int jmax = -100000, jmin = 100000;
    for (auto& x : J)
        if (x.any()) {
            jmax = max(jmax, pdeg(x));
            jmin = min(jmin, pval(x));
        }
    int K = -a[4] + 2, L = -(max(jmax, 0)) - K - 40;
    int ne = K - L + 1, nun = 5 * ne, nw = (nun + 63) / 64;
    int fmin = L + jmin;
    int nf = -fmin;
    vector<vector<uint64_t>> rows(5 * max(nf, 1), vector<uint64_t>(nw, 0));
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
    // full reduction
    int nr = rows.size();
    vector<int> pivcol;
    vector<int> pivrow_of(nun, -1);
    int r = 0;
    for (int c = 0; c < nun && r < nr; c++) {
        int w = c >> 6;
        uint64_t bit = 1ULL << (c & 63);
        int p = -1;
        for (int i = r; i < nr; i++)
            if (rows[i][w] & bit) {
                p = i;
                break;
            }
        if (p < 0) continue;
        swap(rows[r], rows[p]);
        for (int i = 0; i < nr; i++)
            if (i != r && (rows[i][w] & bit))
                for (int q = 0; q < nw; q++) rows[i][q] ^= rows[r][q];
        pivrow_of[c] = r;
        r++;
    }
    // echelon nullspace vectors for free columns; the frame: for each value of a (multiplicity), the free columns at exponent -a
    vector<vector<int>> phis;
    vector<int> phideg;     // phi as list of (col) set bits
    vector<int> chosenTop;  // reduced basis (5-bit masks) of the top vectors chosen so far
    for (int c = 0; c < nun && phis.size() < 5; c++) {
        if (pivrow_of[c] >= 0) continue;
        int e = c / 5 + L;
        vector<int> sup = {c};
        for (int p = 0; p < c; p++)
            if (pivrow_of[p] >= 0) {
                int rr = pivrow_of[p];
                if (rows[rr][c >> 6] >> (c & 63) & 1) sup.push_back(p);
            }
        int top = 0;
        for (int col : sup)
            if (col / 5 + L == e) top ^= 1 << (col % 5);
        int x = top;
        for (int y : chosenTop) {
            int hb = 31 - __builtin_clz(y);
            if (x >> hb & 1) x ^= y;
        }
        if (!x)
            continue;  // chosenTop is kept fully reduced with distinct leading bits, sorted by decreasing leading bit
        {
            vector<int> gens = chosenTop;
            gens.push_back(top);
            chosenTop.clear();
            for (int g : gens) {
                int z = g;
                for (int y : chosenTop) {
                    int hb = 31 - __builtin_clz(y);
                    if (z >> hb & 1) z ^= y;
                }
                if (z) {
                    for (int& y : chosenTop) {
                        int hb = 31 - __builtin_clz(z);
                        if (y >> hb & 1) y ^= z;
                    }
                    chosenTop.push_back(z);
                    sort(chosenTop.rbegin(), chosenTop.rend());
                }
            }
        }
        phis.push_back(sup);
        phideg.push_back(e);
    }
    if (phis.size() != 5) return Fr;
    // order the frame like a (descending a = ascending degree)
    vector<int> ord(5);
    iota(ord.begin(), ord.end(), 0);
    sort(ord.begin(), ord.end(), [&](int x, int y) { return phideg[x] < phideg[y]; });
    // Phi as matrix of Laurent polynomials (5x5: column i = phi_i)
    M5 Phi;
    for (int q = 0; q < 25; q++) Phi[q].reset();
    for (int ci = 0; ci < 5; ci++) {
        auto& sup = phis[ord[ci]];
        for (int c : sup) {
            int e = c / 5 + L, j = c % 5;
            setb(Phi[j * 5 + ci], e);
        }
    }
    for (int ci = 0; ci < 5; ci++) {
        int dgi = phideg[ord[ci]];
        if (-dgi != a[ci]) return Fr;
        for (int j = 0; j < 5; j++) Fr.T[j][ci] = Phi[j * 5 + ci][dgi + OFF] ? 1 : 0;
    }
    M5 G = mmul(mmul(cT(Phi), J), Phi);
    for (int i = 0; i < 5; i++)
        for (int j = 0; j < 5; j++) {
            if (G[i * 5 + j].any() && pval(G[i * 5 + j]) < a[i]) { return Fr; }
            Fr.M[i][j] = G[i * 5 + j][a[i] + OFF] ? 1 : 0;
        }
    Fr.ok = true;
    return Fr;
}
int rankF2small(vector<uint32_t> v) {
    int r = 0;
    for (int bit = 31; bit >= 0; bit--) {
        int p = -1;
        for (size_t i = r; i < v.size(); i++)
            if (v[i] >> bit & 1) {
                p = i;
                break;
            }
        if (p < 0) continue;
        swap(v[r], v[p]);
        for (size_t i = 0; i < v.size(); i++)
            if ((int)i != r && (v[i] >> bit & 1)) v[i] ^= v[r];
        r++;
    }
    return r;
}
// subspace utilities on F_2^5 (vectors as 5-bit masks)
vector<int> spanBasis(const vector<int>& gens) {
    vector<int> b;
    for (int g : gens) {
        int x = g;
        for (int y : b) {
            if ((x ^ y) < x) x ^= y;
        }  // naive: reduce by highest bits
        for (int y : b) {
            int hb = 31 - __builtin_clz(y);
            if (x >> hb & 1) x ^= y;
        }
        if (x) {
            b.push_back(x);
            sort(b.rbegin(), b.rend());
        }
    }
    return b;
}
int dot5(int x, int y) { return __builtin_popcount(x & y) & 1; }
vector<int> perpOf(const vector<int>& basis) {
    vector<int> res;
    for (int v = 1; v < 32; v++) {
        bool ok = true;
        for (int b : basis)
            if (dot5(b, v)) {
                ok = false;
                break;
            }
        if (ok) res.push_back(v);
    }
    return spanBasis(res);
}
int applyM(const int M[5][5], int v) {
    int r = 0;
    for (int i = 0; i < 5; i++) {
        int s = 0;
        for (int j = 0; j < 5; j++)
            if (M[i][j] && (v >> j & 1)) s ^= 1;
        if (s) r |= 1 << i;
    }
    return r;
}
bool inv5(const int M[5][5], int Mi[5][5]) {
    int A[5][10];
    for (int i = 0; i < 5; i++) {
        for (int j = 0; j < 5; j++) {
            A[i][j] = M[i][j];
            A[i][5 + j] = (i == j);
        }
    }
    for (int c = 0; c < 5; c++) {
        int p = -1;
        for (int r = c; r < 5; r++)
            if (A[r][c]) {
                p = r;
                break;
            }
        if (p < 0) return false;
        for (int j = 0; j < 10; j++) swap(A[c][j], A[p][j]);
        for (int r = 0; r < 5; r++)
            if (r != c && A[r][c])
                for (int j = 0; j < 10; j++) A[r][j] ^= A[c][j];
    }
    for (int i = 0; i < 5; i++)
        for (int j = 0; j < 5; j++) Mi[i][j] = A[i][5 + j];
    return true;
}
vector<int> predict(const vector<int>& a, const int M[5][5], const vector<int>& Weps) {
    // W' = ann_M(W) = (M^T W)^perp
    int MT[5][5];
    for (int i = 0; i < 5; i++)
        for (int j = 0; j < 5; j++) MT[i][j] = M[j][i];
    vector<int> MW;
    for (int w : Weps) MW.push_back(applyM(MT, w));
    vector<int> Wp = perpOf(spanBasis(MW));
    vector<int> Wperp = perpOf(Weps);
    vector<int> Wpperp = perpOf(Wp);
    int kmin = -a[0] - 3, kmax = -a[4] + 3;
    map<int, int> d;
    for (int k = kmin - 1; k <= kmax; k++) {
        int base = 0;
        uint32_t allowed = 0, coupled = 0;
        for (int i = 0; i < 5; i++) {
            if (a[i] + k >= 0) {
                base += a[i] + k;
                allowed |= 1u << i;
            } else if (a[i] + k == -1) {
                allowed |= 1u << i;
                coupled |= 1u << i;
            }
        }
        // unknowns: tau (bits 0..4), pi (bits 5..9); constraints as 10-bit masks
        vector<uint32_t> cons;
        for (int i = 0; i < 5; i++)
            if (!(allowed >> i & 1)) {
                cons.push_back(1u << i);
                cons.push_back(1u << (5 + i));
            }
        for (int i = 0; i < 5; i++)
            if (coupled >> i & 1) cons.push_back((1u << i) | (1u << (5 + i)));
        for (int c : Wperp) cons.push_back((uint32_t)c);        // tau in W_eps
        for (int c : Wpperp) cons.push_back((uint32_t)c << 5);  // pi in W'
        int dim = 10 - rankF2small(cons);
        d[k] = base + dim;
    }
    vector<int> res;
    int prev = 0;
    for (int k = kmin; k <= kmax; k++) {
        int c = d[k] - d[k - 1];
        for (int q = 0; q < c - prev; q++) res.push_back(-k);
        prev = c;
    }
    sort(res.rbegin(), res.rend());
    return res;
}

// ---------------------------------------------------------------- admissible M and their orbits (shared by admissible_M,
// signature_check and far_check)
// The admissible M for the type a (Lemma 15.4(i)): M invertible, M_ij = 0 if a_i+a_j >= 0 and M_ij = M_ji if
// a_i+a_j = -1.  (The Gram matrix G = F^* N F of a Birkhoff frame F has G_ij with exponents in [a_i, -a_j] and is
// divisible by 1+t, since N is, and G/(1+t) is t-Hermitian.)  M is stored as a 25-bit mask, row-major.  The orbits are
// those of M -> A^T M C, where (A, C) are the values at infinity and at 0 of an automorphism of O(a_1)+...+O(a_5):
// entry (i,j) allowed when a_i >= a_j, equal in A and C when a_i = a_j, independent when a_i > a_j; the action is
// generated by elementary matrices.  Each orbit is represented by its least mask.
struct MOrbits {
    size_t nadmissible = 0;
    vector<uint32_t> reps;
};
inline void mask_to_mat(uint32_t q, int M[5][5]) {
    for (int i = 0; i < 5; i++)
        for (int j = 0; j < 5; j++) M[i][j] = q >> (i * 5 + j) & 1;
}
inline int rank5(uint32_t q) {
    int rows[5];
    for (int i = 0; i < 5; i++) rows[i] = (q >> (5 * i)) & 31;
    int r = 0;
    for (int bit = 4; bit >= 0; bit--) {
        int p = -1;
        for (int i = r; i < 5; i++)
            if (rows[i] >> bit & 1) {
                p = i;
                break;
            }
        if (p < 0) continue;
        swap(rows[r], rows[p]);
        for (int i = 0; i < 5; i++)
            if (i != r && (rows[i] >> bit & 1)) rows[i] ^= rows[r];
        r++;
    }
    return r;
}
inline uint32_t mulT(uint32_t Aq, uint32_t q, uint32_t Cq) {  // A^T M C
    int A[5][5], M[5][5], C[5][5];
    mask_to_mat(Aq, A);
    mask_to_mat(q, M);
    mask_to_mat(Cq, C);
    uint32_t out = 0;
    for (int i = 0; i < 5; i++)
        for (int l = 0; l < 5; l++) {
            int s = 0;
            for (int j = 0; j < 5; j++)
                if (A[j][i])
                    for (int k = 0; k < 5; k++)
                        if (M[j][k] && C[k][l]) s ^= 1;
            if (s) out |= 1u << (i * 5 + l);
        }
    return out;
}
inline MOrbits admissible_orbits(const vector<int>& a) {
    vector<int> freepos;
    vector<pair<int, int>> sym;
    for (int i = 0; i < 5; i++)
        for (int j = 0; j < 5; j++) {
            if (a[i] + a[j] >= 0) continue;
            if (a[i] + a[j] == -1) {
                if (i < j) sym.push_back({i, j});
                continue;
            }
            freepos.push_back(i * 5 + j);
        }
    int nb = freepos.size() + sym.size();
    if (nb > 26) {
        fprintf(stderr, "too many free entries: %d\n", nb);
        exit(1);
    }
    auto toM = [&](uint32_t x) {
        uint32_t q = 0;
        int b = 0;
        for (int p : freepos) {
            if (x >> b & 1) q |= 1u << p;
            b++;
        }
        for (auto& pr : sym) {
            if (x >> b & 1) {
                q |= 1u << (pr.first * 5 + pr.second);
                q |= 1u << (pr.second * 5 + pr.first);
            }
            b++;
        }
        return q;
    };
    vector<uint32_t> Ms;
    unordered_map<uint32_t, uint32_t> idx;
    for (uint32_t x = 0; x < (1u << nb); x++) {
        uint32_t q = toM(x);
        if (rank5(q) == 5) {
            idx[q] = Ms.size();
            Ms.push_back(q);
        }
    }
    vector<uint32_t> par(Ms.size());
    iota(par.begin(), par.end(), 0);
    auto fnd = [&](uint32_t x) {
        while (par[x] != x) {
            par[x] = par[par[x]];
            x = par[x];
        }
        return x;
    };
    uint32_t I = 0;
    for (int i = 0; i < 5; i++) I |= 1u << (i * 5 + i);
    vector<pair<uint32_t, uint32_t>> gens;
    for (int i = 0; i < 5; i++)
        for (int j = 0; j < 5; j++) {
            if (i == j) continue;
            uint32_t E = I | (1u << (i * 5 + j));
            if (a[i] == a[j])
                gens.push_back({E, E});
            else if (a[i] > a[j]) {
                gens.push_back({E, I});
                gens.push_back({I, E});
            }
        }
    for (uint32_t k = 0; k < Ms.size(); k++)
        for (auto& g : gens) {
            auto it = idx.find(mulT(g.first, Ms[k], g.second));
            if (it == idx.end()) {
                fprintf(stderr, "the action leaves the admissible set\n");
                exit(2);
            }
            uint32_t r1 = fnd(k), r2 = fnd(it->second);
            if (r1 != r2) par[max(r1, r2)] = min(r1, r2);
        }
    map<uint32_t, uint32_t> best;
    for (uint32_t k = 0; k < Ms.size(); k++) {
        uint32_t r = fnd(k);
        if (!best.count(r) || Ms[k] < best[r]) best[r] = Ms[k];
    }
    MOrbits R;
    R.nadmissible = Ms.size();
    for (auto& kv : best) R.reps.push_back(kv.second);
    sort(R.reps.begin(), R.reps.end());
    return R;
}
// conditions (a) and (b) of Chapter 11 at a vertex of energy Ev whose 372 neighbors have the energies En
struct LinkCheck {
    int ndown = 0, nhor = 0;
    bool a = false, b = true;
};
inline LinkCheck link_conditions(const vector<int>& En, int Ev) {
    int n = En.size();
    LinkCheck c;
    vector<int> down, hor;
    for (int s = 0; s < n; s++) {
        if (En[s] < Ev)
            down.push_back(s);
        else if (En[s] == Ev)
            hor.push_back(s);
    }
    c.ndown = down.size();
    c.nhor = hor.size();
    vector<char> isd(n, 0), seen(n, 0);
    for (int s : down) isd[s] = 1;
    int cnt = 0;
    if (!down.empty()) {
        vector<int> st = {down[0]};
        seen[down[0]] = 1;
        while (!st.empty()) {
            int x = st.back();
            st.pop_back();
            cnt++;
            for (int y = 0; y < n; y++)
                if (isd[y] && !seen[y] && INC[x][y]) {
                    seen[y] = 1;
                    st.push_back(y);
                }
        }
    }
    c.a = !down.empty() && cnt == (int)down.size();
    for (int h : hor) {
        bool ok = false;
        for (int s : down)
            if (INC[h][s]) {
                ok = true;
                break;
            }
        if (!ok) {
            c.b = false;
            break;
        }
    }
    return c;
}
// the signature of a type a: each consecutive gap 0 ('='), 1 ('1') or >= 2 ('>'), and each pair sum a_i + a_j (i <= j)
// >= 0 ('P'), = -1 ('M') or <= -2 ('N')
inline string signature(const vector<int>& a) {
    string s;
    for (int i = 0; i < 4; i++) {
        int g = a[i] - a[i + 1];
        s += (g == 0 ? '=' : (g == 1 ? '1' : '>'));
    }
    s += '|';
    for (int i = 0; i < 5; i++)
        for (int j = i; j < 5; j++) {
            int v = a[i] + a[j];
            s += (v >= 0 ? 'P' : (v == -1 ? 'M' : 'N'));
        }
    return s;
}
