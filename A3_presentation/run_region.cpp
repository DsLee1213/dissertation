// (C10) Propositions 17.2 and 17.3. Appendix A of the dissertation; see README.md.
// run_region: the computation of the proof of Proposition 17.2 in sequence: region (the complex Y and the level-one part
// of W), then for Y and for Y u W region_pi1 (collapse a spanning tree and the relators of length <= 2) and region_tietze
// (Tietze moves).  Both give the free group F_1022.  The files are written into DIR (default region, relative to data/);
// star_W reads them afterwards.      usage: run_region [DIR]
#include "../lib/common.hpp"
using namespace std;
// run a command; print its output lines that contain one of the markers
static void run(const string& cmd, const vector<string>& markers) {
    FILE* p = popen((cmd + " 2>/dev/null").c_str(), "r");
    cm::check(p, "cannot run " + cmd);
    char buf[4096];
    while (fgets(buf, sizeof buf, p)) {
        string s(buf);
        for (auto& m : markers)
            if (s.find(m) != string::npos) {
                fputs(s.c_str(), stdout);
                break;
            }
    }
    cm::check(pclose(p) == 0, "failed: " + cmd);
    fflush(stdout);
}
int main(int argc, char** argv) {
    cm::chdir_data(argv[0]);
    string d = argc > 1 ? argv[1] : "region";
    char buf[4096];
    ssize_t k = readlink("/proc/self/exe", buf, sizeof buf - 1);
    string B = string(buf, k);
    B = B.substr(0, B.find_last_of('/'));
    filesystem::create_directories(d);
    for (auto& f : filesystem::directory_iterator(d)) filesystem::remove(f.path());
    run(B + "/region " + d, {"level-one vertices", "Y:", "W:"});
    for (string v : {"Y", "YW"}) {
        run(B + "/region_pi1 " + d + " " + v, {"generators"});
        run(B + "/region_tietze " + d + "/pres_" + v + ".txt " + d + "/pres_" + v + "_tietze.txt 30", {});
        ifstream in(d + "/pres_" + v + "_tietze.txt");
        int ng = -1;
        size_t nr = 0;
        in >> ng >> nr;
        printf("pi_1(%s) after Tietze moves: %d generators, %zu relators%s\n", v == "Y" ? "Y" : "Y u W", ng, nr,
               nr == 0 ? cm::fmt("  => free group F_%d", ng).c_str() : "");
        fflush(stdout);
    }
}
