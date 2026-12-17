// Shared header for the programs of Appendix A of the dissertation; see README.md.
// Common utilities: working directory, timing, failure handling, small helpers.
#pragma once
#include <bits/stdc++.h>
#include <unistd.h>
#include <sys/stat.h>

namespace cm {

// Every program reads and writes its files in data/ of the repository: find the repository root from the location of
// the executable (the first ancestor directory containing both lib/ and data/) and change into data/.
inline void chdir_data(const char* argv0) {
    char buf[4096];
    ssize_t k = readlink("/proc/self/exe", buf, sizeof buf - 1);
    std::string p = k > 0 ? std::string(buf, k) : std::string(argv0);
    for (int up = 0; up < 6; up++) {
        size_t s = p.find_last_of('/');
        if (s == std::string::npos) break;
        p = p.substr(0, s);
        struct stat st;
        if (stat((p + "/lib").c_str(), &st) == 0 && stat((p + "/data").c_str(), &st) == 0) {
            if (chdir((p + "/data").c_str()) != 0) {
                perror("chdir");
                exit(1);
            }
            return;
        }
    }
    fprintf(stderr, "cannot locate the data/ folder of the repository\n");
    exit(1);
}

[[noreturn]] inline void fail(const std::string& msg) {
    fprintf(stderr, "FAILED: %s\n", msg.c_str());
    fflush(stdout);
    exit(2);
}
inline void check(bool ok, const std::string& msg) {
    if (!ok) fail(msg);
}

struct Timer {
    std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
    double sec() const { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); }
};

inline std::string fmt(const char* f, ...) {
    char buf[8192];
    va_list ap;
    va_start(ap, f);
    vsnprintf(buf, sizeof buf, f, ap);
    va_end(ap);
    return buf;
}

// "{a: b, c: d}" for a map of integers, in increasing key order
template <class M> std::string mapstr(const M& m) {
    std::string s = "{";
    bool first = true;
    for (auto& kv : m) {
        if (!first) s += ", ";
        first = false;
        s += std::to_string(kv.first) + ": " + std::to_string(kv.second);
    }
    return s + "}";
}
template <class V> std::string vecstr(const V& v) {
    std::string s = "[";
    bool first = true;
    for (auto& x : v) {
        if (!first) s += ", ";
        first = false;
        s += std::to_string(x);
    }
    return s + "]";
}

inline int64_t gcd64(int64_t a, int64_t b) {
    a = a < 0 ? -a : a;
    b = b < 0 ? -b : b;
    while (b) {
        int64_t t = a % b;
        a = b;
        b = t;
    }
    return a;
}

// exact rational numbers with overflow checks (used for orbifold Euler characteristics and Euler weights)
struct Q {
    int64_t n = 0, d = 1;
    Q() {}
    Q(int64_t a, int64_t b = 1) : n(a), d(b) { norm(); }
    void norm() {
        check(d != 0, "zero denominator");
        if (d < 0) {
            n = -n;
            d = -d;
        }
        int64_t g = gcd64(n, d);
        if (g > 1) {
            n /= g;
            d /= g;
        }
    }
    static int64_t mulc(int64_t a, int64_t b) {
        int64_t r;
        check(!__builtin_mul_overflow(a, b, &r), "rational overflow");
        return r;
    }
    static int64_t addc(int64_t a, int64_t b) {
        int64_t r;
        check(!__builtin_add_overflow(a, b, &r), "rational overflow");
        return r;
    }
    Q operator+(const Q& o) const {
        int64_t g = gcd64(d, o.d);
        return Q(addc(mulc(n, o.d / g), mulc(o.n, d / g)), mulc(d / g, o.d));
    }
    Q operator-() const { return Q(-n, d); }
    Q operator-(const Q& o) const { return *this + (-o); }
    Q operator*(const Q& o) const { return Q(mulc(n, o.n), mulc(d, o.d)); }
    bool operator==(const Q& o) const { return n == o.n && d == o.d; }
    std::string str() const { return d == 1 ? std::to_string(n) : std::to_string(n) + "/" + std::to_string(d); }
};

}  // namespace cm
