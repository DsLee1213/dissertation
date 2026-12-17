# Programs for *The Burau Representation Modulo 2 and Salter's Question*

This repository contains the programs behind the computations (C1)–(C21) of Appendix A of the Ph.D. dissertation
of Donsung Lee, *The Burau Representation Modulo 2 and Salter's Question* (Seoul National University, Department of
Mathematical Sciences). All of them belong to Part 3 of the dissertation (the image modulo 2). Appendix A describes
each computation and how its result is checked. This file says where the programs are and how to run them.

The programs were written with the assistance of Claude (Anthropic), as stated in the Sources paragraph of Chapter 1
of the dissertation.

All programs are written in C++17 and use no libraries beyond the standard library. All arithmetic is exact, over
F_p and Z (with overflow checks, and arbitrary precision where entries can grow). Floating-point numbers appear only in
timings, time budgets and the printed ratios of (C16); no result depends on them. A statement is *certified* if it comes from a complete enumeration of a finite set
that is proved to contain all candidates. Searches over braid words are used only positively: a word that is found is
a certificate, and a failed search proves nothing.

## Notation

The comments use the notation of the text with plain-text names. `H = H_n(p)` is the unitary group 𝒰_n(p) of the
Squier form and `Hbar = H/<tI>`. `G` is the braid image B_{n,p} (Part 3 uses the letters H and G in this sense
locally). `[I]` is the identity vertex of the building, `L_c` and `L_c(W)` are the cusp vertices, and `u = t^-1`.
Lemma, section and figure numbers refer to the dissertation. Lemma numbers marked "Cooper-Long" refer to D. Cooper and
D. D. Long, *A presentation for the image of Burau(4) ⊗ Z_2*, Invent. Math. 127 (1997).

## Layout

| Folder | Appendix A | Computations | Chapters |
|---|---|---|---|
| `A1_tools/` | A.1 General tools | (C1)–(C3) | 10 |
| `A2_four_five/` | A.2 Four and five strands | (C4)–(C7) | 13, 14 |
| `A3_presentation/` | A.3 The presentation | (C8)–(C11) | 17 |
| `A4_salter/` | A.4 Salter's target | (C12)–(C16) | 11, 12 |
| `A5_six/` | A.5 Six strands | (C17)–(C20) | 15 |
| `A6_identities/` | A.6 Explicit identities | (C21) | 12–14, 16, 17 |
| `lib/` | shared headers used by the programs above | | |
| `data/` | stored inputs; the programs read and write their files here | | |
| `verify/` | the verification suite and the reference output | | |

## Programs by computation

Each program begins with a comment naming its label and describing what it computes.

| Label | Programs | Result |
|---|---|---|
| (C1) | `A1_tools/stabenum.cpp` (command-line front end), `stab_mod2.cpp`, `n5_stab_Lc.cpp`, `stab_modp.cpp`; the enumeration itself is `lib/stabenum.hpp` (every p), used for odd p through `lib/fp.hpp` | Lemma 10.7 |
| (C2) | `lib/f2.hpp`, `lib/fp.hpp`, `lib/lattice.hpp` | arithmetic, vertex keys |
| (C3) | `A1_tools/n5_braid_orbits.cpp`, `n5_L1_words.cpp`, `n5_L1_mitm.cpp` (`lib/braid2.hpp`) | braid words |
| (C4) | `A2_four_five/n4.hpp`, `n4_link.cpp`, `n4_cusp_stabilizers.cpp`, `n4_braid_words.cpp`, `n4_cusp_forms.cpp`, `n4_covering.cpp` | Chapter 13, Lemma 13.2 |
| (C5) | `A2_four_five/n5_core_links.cpp` (`n5_core.hpp`), with `n5_braid_orbits.cpp` of (C3) and `n5_stab_Lc.cpp` of (C1) | (14.1), Lemma 14.1 |
| (C6) | `A2_four_five/n5_covering.cpp` | Lemma 14.2; κ fixes every L_c |
| (C7) | `A2_four_five/n5_core_links.cpp`, `n5_core_quotient.cpp` | Chapter 17, Figure 14.2 |
| (C8) | `A3_presentation/cusp_links.cpp` | Section 17.3 |
| (C9) | `A3_presentation/cog_presentation.cpp`, `final_presentation.cpp`, `check_presentation.cpp` (`presentation_format.hpp`, `lib/tietze.hpp`) | the presentations P_1, P_0 |
| (C10) | `A3_presentation/region.cpp`, `region_pi1.cpp`, `region_tietze.cpp`, `run_region.cpp`, `star_W.cpp`; `downlink_loop.cpp`, `derivations.cpp` | Propositions 17.2, 17.3 |
| (C11) | `A3_presentation/abelian_invariants.cpp` | Proposition 17.3 |
| (C12) | `A4_salter/tree3.cpp` (`tree3.hpp`), `tree3_words.cpp` | Example 11.5 |
| (C13) | `A4_salter/const_formula.cpp`, `const_enum.cpp` | Proposition 12.4 |
| (C14) | `A4_salter/extend7.cpp` | Lemma 12.5 |
| (C15) | `A4_salter/salter_criterion.cpp`, `salter_neighbors.cpp` (`salter.hpp`) | Lemma 12.2; ϑ_3 and ϑ_5 in Sections 12.3, 12.4 |
| (C16) | `A4_salter/index2_dets.cpp`, `index2_table.cpp` | Table 12.3 |
| (C17) | `A5_six/n6_link.cpp` (`lib/n6.hpp`) | Section 15.1, Figure 15.1 |
| (C18) | `A5_six/n6_presentation.cpp`, `coset_enum.cpp` | Proposition 15.1 |
| (C19) | `A5_six/splitting_type_check.cpp`, `energy_check.cpp`, `admissible_M.cpp`, `signature_check.cpp`, `far_check.cpp`, `energy_closure.cpp`, `detours.cpp` (headers `energy_core.h`, `local_core.h`) | Proposition 15.5, Theorem 15.10 |
| (C20) | `A5_six/n6_sectors.cpp` | Figure 15.2 only |
| (C21) | `A6_identities/direct_checks.cpp` | the identities that the text calls direct computations |

Shared headers in `lib/`: `common.hpp` (working directory, timing, exact rationals), `f2.hpp` (Laurent polynomials and
matrices over F_2, Burau matrices, Squier's form), `fp.hpp` (the same over F_p), `lattice.hpp` (vertex keys, subspaces,
neighbor lattices), `stabenum.hpp` (the enumeration of Lemma 10.7), `braid2.hpp` (closures, breadth-first search over
braid words), `n5.hpp` and `n6.hpp` (five and six strands), `pi1.hpp` (free groups, Tietze simplification, Smith normal
form), `bigint.hpp` (arbitrary-precision integers for the Smith normal form), `tietze.hpp` (Tietze elimination for large
presentations), `pyorder.hpp` (see the note on (C9) below).

Names in the programs follow the text: for n = 4 the elements x, Y = yxy, a_{c-1} = Y^c x Y^-c and their residues x^,
a^ (Lemma 13.2); for n = 5 the vector b, the vertices L_c, the elements τ, κ, b_2, b_3, n_{ξ,ζ} and the height ht
(Chapter 14); for n = 6 the representatives `I`, `l1`, `l2`, `l3`, `Pi1`, `Pi2` of [I], L_1(ℓ_1), L_1(ℓ_2), L_1(ℓ_3),
L_1(Π_1), L_1(Π_2), the local models (a, M) of Lemma 15.4, and the labels L_c(W) and 𝖵_1, …, 𝖵_8 of Figure 15.2.

## Requirements

A C++17 compiler: the programs build without warnings under g++ 13 and clang 18 with `-Wall -Wextra`
(`CXX=clang++ ./build.sh` selects clang). `A3_presentation/region.cpp` needs an x86-64 processor with carry-less
multiplication (PCLMUL). Every program runs in less than 1 GB of memory. The sources are formatted with clang-format
(`.clang-format` in the repository root).

## Building and running

    ./build.sh                       # compiles every .cpp file next to its source

Every program can be started from any directory: it finds the repository from the location of its executable and
reads and writes its files in `data/`. For example

    A4_salter/index2_dets 3 14
    A2_four_five/n5_core_links 3

Some programs read files written by others: `n5_stab_Lc` writes `n5_stab_L<c>.txt`, read by `n5_core_links` and
`n5_covering`; `n5_core_links` writes `n5_core_links.txt`, read by `n5_core_quotient` and `cog_presentation`;
`cog_presentation 0` and `cog_presentation 1` write `cog_tietze_M0.txt` and `cog_tietze_M1.txt`, read by
`final_presentation`; `n4_cusp_stabilizers` writes `n4_stab_Lc.txt`, read by `n4_cusp_forms` and `n4_covering`;
`n5_L1_words` writes `n5_L1_transporters.txt`, completed by `n5_L1_mitm`; and `run_region [DIR]` writes the files of
the complex Y in `data/DIR` (default `data/region`), read by `star_W [DIR]`. The verification suite runs the programs in
an order that respects these dependencies.

Stored inputs are kept in `data/`:

- `relators_P0_R.txt` and `relators_F.txt`: the relators of Chapter 17 (r_1, …, r_14, R and R′; the five relators of
  Theorem F);
- `presentation.txt`: the presentations P_0 and P_1 of (C9); `final_presentation` writes them again and compares;
- `region_input.txt`: the generator data of the region computation of (C10), one tagged line per element (the tags are
  explained in its header and in `A3_presentation/region.cpp`);
- `n6_coset_input.txt`: the input of the coset enumeration of (C18); `n6_presentation` writes it again and compares;
- `n6_reps.txt`: the vertex representatives of (C19), each with its name: the six representatives of Section 15.1, the
  orbits L_2(W) and 𝖵_1, 𝖵_2, 𝖵_3 of Figure 15.2, and the two orbits `E6_96`, `E6_256` of type (0,0,-1,-1,-3) (energy 6,
  stabilizers of orders 96 and 256); `n6_sectors` checks the names.

Every other file in `data/` is written by the programs.

## Verification suite

`verify/suite` (built by `./build.sh`) reruns the programs and compares each output with the reference output in
`verify/reference/` (timings are ignored) and with the values quoted in the text:

    verify/suite quick        # everything except n6_presentation and energy_closure (about 5 minutes)
    verify/suite long         # n6_presentation (C18) and energy_closure (C19) (about 15 minutes)
    verify/suite all
    verify/suite recompare    # re-evaluate the saved logs in data/verify_logs/
    verify/suite quick --only C15 | --from NAME | --names NAME1,NAME2

Logs are written to `data/verify_logs/`, and the verdicts are appended to `data/verify_summary.txt`.

## Notes

- (C5) `n5_core_links` takes, for each orbit of link vertices, the first transporter in the order: elements of P_H
  first, then fewer monomials, then smaller exponent sum, then the exponent lists.
- (C7) Because a simplex stabilizer may permute the vertices of the simplex, the quotient is computed on the
  barycentric subdivision (flags of simplices), as in Section 17.3.
- (C9) `cog_presentation` builds the complex of groups over Q_M on the scwol of flags and its fundamental group as in
  Bridson–Haefliger III.C.3.7, checks every relator as a matrix identity, and eliminates generators by Tietze moves
  until the generators C = a and one transporter, equal to b = β_5(σ_1)^-1 modulo scalars, remain. Several choices in
  this construction are arbitrary (which vertex of a simplex is visited first, which element of a cyclic stabilizer is
  met first). `cog_presentation` makes them in the order of the hash tables of the first, Python implementation
  (`lib/pyorder.hpp` emulates CPython's set layout), so that `final_presentation` reproduces `presentation.txt` word for
  word; any other choice gives an equally valid presentation with different words. `downlink_loop` (C10) and
  `n6_presentation` (C18) do the same for the loop γ (hence R′) and for `n6_coset_input.txt`.
- (C9) `check_presentation` checks every relator of `presentation.txt` against its braid word and Burau scalar.
  (C21) checks that R and R′ evaluate to I and t^10 I.
- (C10) `run_region` prints π_1(Y) = F_1022 = π_1(Y ∪ W); `star_W` checks that W is simply connected and that Y ∩ W is
  connected.
- (C11) `abelian_invariants` computes the Smith normal form of the Reidemeister–Schreier relation matrix exactly over
  Z: unit pivots in 64-bit arithmetic, then the Hermite and Smith normal forms of the remaining block with
  arbitrary-precision integers. This gives the complete abelianization, not only its p-primary parts.
- (C15) `salter_criterion 4 3` and `salter_criterion 4 5` test the elements ϑ_3 and ϑ_5 (`theta_3`, `theta_5` in the
  programs) of Cooper and Long (D. Cooper and D. D. Long, *On the Burau representation modulo a small prime*, Geom.
  Topol. Monogr. 1 (1998)): unitarity, the value at t = 1, and Salter's criterion for all their homothety multiples.
- (C16) `index2_table` implements Theorems 12.11 and 12.14 and reproduces every entry of Table 12.3 (3 ≤ n ≤ 14).
- (C18) After rerunning `n6_presentation`, regenerate the coset table with
  `cd data && ../A5_six/coset_enum n6_coset_input.txt 3000000 dump > n6_coset_table.txt` (the verification suite does
  this).
- (C19) `admissible_M a1 a2 a3 a4 a5` lists, for one splitting type, the orbits of admissible M and conditions (a), (b);
  for (0,0,-1,-1,-3) it finds the two orbits of Proposition 15.5, one of which fails (b).
- (C20) `n6_sectors` supports only Figure 15.2; no proof uses it.

## License

MIT; see `LICENSE`.
