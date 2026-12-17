// Verification suite for the computations (C1)-(C21) of Appendix A of the dissertation
// "The Burau Representation Modulo 2 and Salter's Question" (D. Lee).  It runs the programs behind the computational
// claims (built by ./build.sh) and compares their output with the reference output in verify/reference/ (timings are
// ignored) and with the values quoted in the text.
// usage: verify/suite [quick|long|all|recompare] [--only LABEL] [--from NAME] [--names NAME1,NAME2,...]
//        (the default is quick: every entry except n6_presentation and energy_closure)
//        logs in data/verify_logs/, verdicts appended to data/verify_summary.txt
#include "../lib/common.hpp"
#include <filesystem>
using namespace std;
struct Entry {
    string label, phase, name;
    int timeout;
    string cmd;
    bool ref;
    vector<string> expect;
};
static const vector<Entry> S = {
    // label, phase, name, timeout (s), command (from the repository root), compare with verify/reference/NAME.log, expected regexes.
    // The entries run in this order; an entry may read files written by an earlier one in data/ (n4_stab_Lc.txt,
    // n5_stab_L<c>.txt, n5_core_links.txt, cog_tietze_M<c>.txt, n5_L1_transporters.txt, region/).
    {"C1", "quick", "stab_mod2_5_I", 600, "A1_tools/stab_mod2 5 I", true, {}},
    {"C1", "quick", "stab_mod2_5_123", 900, "A1_tools/stab_mod2 5 1,2,3", true, {}},
    {"C1", "quick", "stab_modp_4_3", 600, "A1_tools/stab_modp 4 3", true, {}},
    {"C1",
     "quick",
     "n5_stab_Lc",
     900,
     "A1_tools/n5_stab_Lc 2 3 4",
     true,
     {"\\|stab_H\\| = 32 ", "\\|stab_H\\| = 256 ", "\\|stab_H\\| = 2048 "}},
    {"C3", "quick", "n5_braid_orbits", 1800, "A1_tools/n5_braid_orbits", true, {}},
    {"C3",
     "quick",
     "n5_L1_words",
     900,
     "A1_tools/n5_L1_words",
     true,
     {"depth 8: transporters L_1 -> level-1 neighbors of L_1: 26/40"}},
    {"C3", "quick", "n5_L1_mitm", 900, "A1_tools/n5_L1_mitm", true, {"transporters now: 40/40"}},
    {"C4", "quick", "n4_link", 900, "A2_four_five/n4_link", true, {}},
    {"C4", "quick", "n4_cusp_stabilizers", 900, "A2_four_five/n4_cusp_stabilizers", true, {}},
    {"C4", "quick", "n4_braid_words", 900, "A2_four_five/n4_braid_words", true, {}},
    {"C4",
     "quick",
     "n4_cusp_forms",
     900,
     "A2_four_five/n4_cusp_forms",
     true,
     {"c=4: \\|<x, a_0..a_3>\\| = 1024 ; \\|stab_H\\(L_4\\)\\| = 1024 ; equal: True"}},
    {"C4",
     "quick",
     "n4_covering",
     900,
     "A2_four_five/n4_covering",
     true,
     {"labels: 2 upward, 8 downward, 4 horizontal; l_0 = <eps1>, W_0 = <eps1, eps2>",
      "c=12: residues x\\^ \\(\\(1, 0, 0\\), \\(0, 1, 1\\), \\(0, 0, 1\\)\\), a\\^ \\(\\(1, 1, 1\\), \\(0, 1, 0\\), \\(0, 0, 1\\)\\) ; \\|Theta\\| = 8 ; labels up \\[<eps1>, <eps1, eps2>\\] down \\[<eps2, eps3>, <eps2\\+eps3>\\] hor \\[<eps1, eps2\\+eps3>, <eps2>\\]"}},
    {"C5",
     "quick",
     "n5_core_links",
     2400,
     "A2_four_five/n5_core_links 3",
     true,
     {"stab_H orders of the reps: \\{0: 5, 1: 4, 2: 32, 3: 256, 4: 2048\\}"}},
    {"C6",
     "quick",
     "n5_covering",
     900,
     "A2_four_five/n5_covering",
     true,
     {"kappa: k = 0, deg_t r = 1, X in GL_3\\(O\\): True", "order 32, equal to Theta: True",
      "Theta \\(c >= 4\\): downward 40/40, horizontal 20/20, upward 5/5", "Lemma 14.2: all checks passed"}},
    {"C7", "quick", "n5_core_quotient", 2400, "A2_four_five/n5_core_quotient 3", true, {"pi_1\\(Q_1\\) = 1"}},
    {"C8",
     "quick",
     "cusp_links",
     600,
     "A3_presentation/cusp_links",
     true,
     {"40 downward, 20 horizontal \\(6 points, 8 lines, 6 planes\\), 5 upward", "=> simply connected",
      "12 edges, down-link nonempty and connected for all: True",
      "8 edges, link connected after stage \\(2\\) for all: True"}},
    {"C9",
     "quick",
     "cog_presentation_0",
     1800,
     "A3_presentation/cog_presentation 0",
     true,
     {"after Tietze elimination: 2 generators, 20 relators"}},
    {"C9",
     "quick",
     "cog_presentation_1",
     1800,
     "A3_presentation/cog_presentation 1",
     true,
     {"after Tietze elimination: 2 generators, 121 relators"}},
    {"C9",
     "quick",
     "final_presentation",
     900,
     "A3_presentation/final_presentation",
     true,
     {"14 up to cyclic rotation and inversion", "82 up to cyclic rotation and inversion",
      "every relator of P_0 is a relator of P_1: True", "identical to data/presentation.txt: True"}},
    {"C9",
     "quick",
     "check_presentation",
     900,
     "A3_presentation/check_presentation",
     true,
     {"relators checked: 96 ; braid word is a scalar t\\^k matching the file: 96 ; \\(a,b\\)-word agrees with braid word: 96"}},
    {"C10",
     "quick",
     "derivations",
     600,
     "A3_presentation/derivations",
     true,
     {"r_3 = r_1 r_2 as words: True", "underived: \\[\\] ; longest derivation: 5 steps"}},
    {"C10",
     "quick",
     "downlink_loop",
     1800,
     "A3_presentation/downlink_loop",
     true,
     {"20 group points, 40 edges, 20 triangles; connected: True; Euler characteristic 0", "infinite cyclic",
      "shortest nontrivial loop gamma: 9 vertices \\(8 edges\\)", "R' length 57 ; .*: t\\^10 I",
      "equals R' in relators_P0_R.txt \\(line 16\\) and relators_F.txt \\(line 5\\): True",
      "region_input.txt: C = beta_5\\(s1 s2 s3 s4\\): True ; KAPPA = kappa: True ; the 40 steps: True ; the loop gamma \\(GAMMA, 9 group points\\): True"}},
    {"C10",
     "quick",
     "run_region",
     3600,
     "A3_presentation/run_region",
     true,
     {"level-one vertices: 41 \\(L_1 and its level-one neighbors\\), 157 with their partners",
      "Y: 202432 group points; 1256 translates of the loop of R \\(30 edges each\\), 157 translates of gamma \\(8 edges\\)",
      "Y: 1343896 edges", "\\[Y\\] generators 1141465, triangles 2233636",
      "pi_1\\(Y\\) after Tietze moves: 1022 generators, 0 relators  => free group F_1022",
      "pi_1\\(Y u W\\) after Tietze moves: 1022 generators, 0 relators  => free group F_1022"}},
    {"C10",
     "quick",
     "star_W",
     1800,
     "A3_presentation/star_W",
     true,
     {"W: 525 vertices, 2348 edges, 2332 triangles; connected True; pi_1: 0 generators, 0 relators",
      "Y n W: 484 vertices, 1356 edges, components 1"}},
    {"C11",
     "quick",
     "abelian_invariants",
     600,
     "A3_presentation/abelian_invariants",
     true,
     {"all five +free rank 0; invariant factors \\[2, 2, 2, 2, 2, 2, 2, 2, 20\\]",
      "drop r +free rank 0; .*dim mod 2: 10,",
      "drop R +free rank 0; invariant factors \\[2, 2, 2, 2, 4, 4, 4, 4, 20\\]"}},
    {"C12", "quick", "tree3_2", 900, "A4_salter/tree3 2", true, {}},
    {"C12", "quick", "tree3_words", 900, "A4_salter/tree3_words", true, {}},
    {"C13", "quick", "const_formula", 600, "A4_salter/const_formula", true, {}},
    {"C13", "quick", "const_enum_6_3", 600, "A4_salter/const_enum 6 3", true, {"constant isometries: 36 ;"}},
    {"C14", "quick", "extend7", 900, "A4_salter/extend7", true, {}},
    {"C15",
     "quick",
     "salter_criterion_4_3",
     600,
     "A4_salter/salter_criterion 4 3",
     true,
     {"theta_3: unitary for the Squier form, h\\^\\* J h = J: True", "with c theta_3\\(1\\) in the S_4-image: \\[\\d",
      "some multiple in A\\+ satisfies \\(E\\): False ; some multiple lies in Salter's target: False"}},
    {"C15",
     "quick",
     "salter_criterion_4_5",
     600,
     "A4_salter/salter_criterion 4 5",
     true,
     {"theta_5: unitary for the Squier form, h\\^\\* J h = J: True", "with c theta_5\\(1\\) in the S_4-image: \\[\\]",
      "some multiple lies in Salter's target: False"}},
    {"C15", "quick", "salter_neighbors_4_3", 600, "A4_salter/salter_neighbors 4 3", true, {}},
    {"C16",
     "quick",
     "index2_dets",
     600,
     "A4_salter/index2_dets 3 14",
     true,
     {"= 27 / 9 = 3\\.0000", "= 20 / 10 = 2\\.0000", "= 33 / 11 = 3\\.0000", "= 24 / 12 = 2\\.0000",
      "= 65 / 13 = 5\\.0000", "= 56 / 14 = 4\\.0000"}},
    {"C16",
     "quick",
     "index2_table",
     300,
     "A4_salter/index2_table",
     true,
     {"n =  6 .* index 2$", "n =  7 .* index 8$", "n =  9 .* index 2880$", "n = 14 .* index 19097840517120$"}},
    {"C17",
     "quick",
     "n6_link",
     900,
     "A5_six/n6_link",
     true,
     {"372 in 76 <C>-orbits", "2015 edges between consecutive dimensions, 2635 others; 339 pairs", "unclassified: 0"}},
    {"C18",
     "long",
     "n6_presentation",
     3600,
     "A5_six/n6_presentation",
     true,
     {"letters 784, relations 5846 \\{multiplication: 1340, identity: 6, tree: 14, reversal: 330, edge stabilizer: 1342, triangle: 2814\\}",
      "identical to data/n6_coset_input.txt: True"}},
    {"C18",
     "quick",
     "coset_enum",
     600,
     "cd data && ../A5_six/coset_enum n6_coset_input.txt 3000000 dump > n6_coset_table.txt && head -1 n6_coset_table.txt",
     true,
     {"index 2 \\(cosets defined 15\\); verification failures 0"}},
    {"C19",
     "quick",
     "splitting_type_check",
     900,
     "A5_six/splitting_type_check",
     true,
     {"splitting types compared: 5968, agreeing 5968; neighbor spectra agreeing: 16 of 16"}},
    {"C19",
     "quick",
     "energy_check",
     900,
     "A5_six/energy_check",
     true,
     {"E6_96 +type \\(0,0,-1,-1,-3\\) E=6: down \\d+, horizontal 118; \\(a\\) yes, \\(b\\) NO, \\(b'\\) yes"}},
    {"C19",
     "quick",
     "admissible_M",
     900,
     "A5_six/admissible_M 0 0 -1 -1 -3",
     true,
     {"a=\\(0,0,-1,-1,-3\\) E=6: \\d+ admissible M, 2 orbits; failures \\(a\\) 0, \\(b\\) 1"}},
    {"C19",
     "quick",
     "signature_check_32",
     3600,
     "A5_six/signature_check 32",
     true,
     {"735 admissible types with E >= 6 in 45 signature classes", "inconsistencies 0; \\(a\\)/\\(b\\) failures 1"}},
    {"C19",
     "quick",
     "far_check_32",
     600,
     "A5_six/far_check 32",
     true,
     {"far points 78: signature changes 0, shift/classification differences 0, \\(a\\)/\\(b\\) failures 0"}},
    {"C19",
     "long",
     "energy_closure",
     3600,
     "A5_six/energy_closure",
     true,
     {"new orbits of energy <= 6: 0", "E6_96: type \\(0,0,-1,-1,-3\\) E=6 \\(a\\) yes \\(b\\) NO \\(b'\\) yes"}},
    {"C19",
     "quick",
     "detours",
     900,
     "A5_six/detours E6_96",
     true,
     {"horizontal neighbors 118, without a common lower neighbor 2", "two-step detours: 52"}},
    {"C20",
     "quick",
     "n6_sectors",
     1800,
     "A5_six/n6_sectors",
     true,
     {"<C>-orbits of flags: 4;", "23 Hbar-orbits",
      "V7 = \\(1,2\\) of l1<Pi1 = .*same orbit True, distinct from the labels before it True",
      "the 15 wall vertices L_c\\(W\\) lie in 15 distinct orbits: True",
      "sector a = .*, the flag <e1\\+e2\\+e5> < Pi1; sector b = .*, the flag <e1\\+e4\\+e5> < Pi1"}},
    {"C21",
     "quick",
     "direct_checks",
     600,
     "A6_identities/direct_checks",
     true,
     {"OK  Ch\\.13", "OK  Ch\\.14", "OK  Ch\\.17", "OK  Ch\\.12: h lies", "OK  Ch\\.12: h_0", "OK  Ch\\.16"}},
};
static vector<string> normlines(const string& t0) {
    string t = regex_replace(t0, regex("\\[\\s*\\d+s\\]"), "");
    t = regex_replace(t, regex("\\(\\s*\\d+(\\.\\d+)?\\s*s\\)"), "");
    t = regex_replace(t, regex("\\b\\d+(\\.\\d+)?s\\b"), "");
    vector<string> out;
    stringstream ss(t);
    string l;
    while (getline(ss, l)) {
        l = regex_replace(l, regex("\\s+"), " ");
        size_t a = l.find_first_not_of(' '), b = l.find_last_not_of(' ');
        if (a == string::npos) continue;
        out.push_back(l.substr(a, b - a + 1));
    }
    return out;
}
static string compare(const string& nw, const string& rf) {
    auto a = normlines(rf), b = normlines(nw);
    if (a == b) return "identical to reference";
    size_t k = 0;
    while (k < a.size() && k < b.size() && a[k] == b[k]) k++;
    if (k == a.size()) return cm::fmt("reference reproduced (%zu further lines)", b.size() - a.size());
    if (k == b.size()) return cm::fmt("DIFF: output stops early (%zu of %zu lines)", b.size(), a.size());
    return cm::fmt("DIFF at line %zu: ref '%s' / new '%s'", k + 1, a[k].substr(0, 90).c_str(),
                   b[k].substr(0, 90).c_str());
}
static string slurp(const string& fn) {
    ifstream in(fn);
    stringstream ss;
    ss << in.rdbuf();
    return ss.str();
}
static vector<string> verdicts(const Entry& e, const string& txt, const string& refdir) {
    vector<string> res;
    if (e.ref) {
        string rp = refdir + "/" + e.name + ".log";
        res.push_back(filesystem::exists(rp) ? compare(txt, slurp(rp)) : "no reference log");
    }
    for (auto& x : e.expect)
        res.push_back("expected '" + x +
                      "': " + (regex_search(txt, regex(x, regex::multiline)) ? "found" : "NOT FOUND"));
    return res;
}
int main(int argc, char** argv) {
    char buf[4096];
    ssize_t k = readlink("/proc/self/exe", buf, sizeof buf - 1);
    string root = string(buf, k);
    root = root.substr(0, root.find_last_of('/'));
    root = root.substr(0, root.find_last_of('/'));
    cm::check(chdir(root.c_str()) == 0, "cannot change to the repository root");
    string REF = root + "/verify/reference", LOG = root + "/data/verify_logs";
    filesystem::create_directories(LOG);
    string phase = argc > 1 ? argv[1] : "quick", only, start;
    set<string> names;
    for (int i = 2; i + 1 < argc; i++) {
        string a = argv[i];
        if (a == "--only") only = argv[i + 1];
        if (a == "--from") start = argv[i + 1];
        if (a == "--names") {
            stringstream ss(argv[i + 1]);
            string x;
            while (getline(ss, x, ',')) names.insert(x);
        }
    }
    auto bad = [](const vector<string>& r) {
        for (auto& x : r)
            if (x.find("DIFF") != string::npos || x.find("NOT FOUND") != string::npos ||
                x.find("no reference") != string::npos)
                return true;
        return false;
    };
    auto join = [](const vector<string>& r) {
        string s;
        for (auto& x : r) s += (s.empty() ? "" : " ; ") + x;
        return s;
    };
    if (phase == "recompare") {  // recompute the verdicts from the saved logs, without rerunning anything
        for (auto& e : S) {
            string lp = LOG + "/" + e.name + ".log";
            if (!filesystem::exists(lp)) continue;
            auto r = verdicts(e, slurp(lp), REF);
            printf("%-5s %-22s %-6s %s\n", e.label.c_str(), e.name.c_str(), bad(r) ? "CHECK" : "PASS", join(r).c_str());
        }
        return 0;
    }
    FILE* summary = fopen((root + "/data/verify_summary.txt").c_str(), "a");
    bool started = start.empty();
    int npass = 0, ncheck = 0;
    for (auto& e : S) {
        if (phase != "all" && e.phase != phase) continue;
        if (!only.empty() && e.label != only) continue;
        if (!names.empty() && !names.count(e.name)) continue;
        if (!started) {
            if (e.name != start) continue;
            started = true;
        }
        cm::Timer T;
        string cmd = "timeout " + to_string(e.timeout) + " bash -c '" + e.cmd + "' 2>&1";
        FILE* p = popen(cmd.c_str(), "r");
        string txt;
        char b2[65536];
        size_t n;
        while ((n = fread(b2, 1, sizeof b2, p)) > 0) txt.append(b2, n);
        int st = pclose(p);
        int rc = WIFEXITED(st) ? WEXITSTATUS(st) : -1;
        string rcs = rc == 124 ? "timeout" : to_string(rc);
        ofstream(LOG + "/" + e.name + ".log") << txt;
        auto r = verdicts(e, txt, REF);
        bool ok = rc == 0 && !bad(r);
        (ok ? npass : ncheck)++;
        string line = cm::fmt("%-5s %-22s %-7s rc=%-7s %6.0fs  %s", e.label.c_str(), e.name.c_str(),
                              ok ? "PASS" : "CHECK", rcs.c_str(), T.sec(), join(r).c_str());
        printf("%s\n", line.c_str());
        fflush(stdout);
        fprintf(summary, "%s\n", line.c_str());
        fflush(summary);
    }
    printf("%d passed, %d to check\n", npass, ncheck);
    fclose(summary);
    return ncheck ? 1 : 0;
}
