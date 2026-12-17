// Shared header for the programs of Appendix A of the dissertation; see README.md.
// A small arbitrary-precision signed integer (sign and magnitude in base 2^32), used where exact integer elimination
// may produce large intermediate entries (the Hermite and Smith normal forms of lib/pi1.hpp).
#pragma once
#include "common.hpp"

struct BigInt {
    bool neg = false;
    std::vector<uint32_t> mag;  // little endian, no leading zero limbs; zero = empty
    BigInt() {}
    BigInt(int64_t v) {
        neg = v < 0;
        uint64_t u = neg ? (uint64_t)(-(v + 1)) + 1 : (uint64_t)v;
        while (u) {
            mag.push_back((uint32_t)u);
            u >>= 32;
        }
    }
    bool zero() const { return mag.empty(); }
    void trim() {
        while (!mag.empty() && !mag.back()) mag.pop_back();
        if (mag.empty()) neg = false;
    }
    static int cmpmag(const std::vector<uint32_t>& a, const std::vector<uint32_t>& b) {
        if (a.size() != b.size()) return a.size() < b.size() ? -1 : 1;
        for (size_t i = a.size(); i-- > 0;)
            if (a[i] != b[i]) return a[i] < b[i] ? -1 : 1;
        return 0;
    }
    static std::vector<uint32_t> addmag(const std::vector<uint32_t>& a, const std::vector<uint32_t>& b) {
        std::vector<uint32_t> r(std::max(a.size(), b.size()) + 1, 0);
        uint64_t c = 0;
        for (size_t i = 0; i < r.size(); i++) {
            uint64_t s = c + (i < a.size() ? a[i] : 0) + (i < b.size() ? b[i] : 0);
            r[i] = (uint32_t)s;
            c = s >> 32;
        }
        while (!r.empty() && !r.back()) r.pop_back();
        return r;
    }
    static std::vector<uint32_t> submag(const std::vector<uint32_t>& a, const std::vector<uint32_t>& b) {  // |a| >= |b|
        std::vector<uint32_t> r(a.size());
        int64_t br = 0;
        for (size_t i = 0; i < a.size(); i++) {
            int64_t s = (int64_t)a[i] - br - (i < b.size() ? b[i] : 0);
            br = s < 0;
            if (s < 0) s += (int64_t)1 << 32;
            r[i] = (uint32_t)s;
        }
        while (!r.empty() && !r.back()) r.pop_back();
        return r;
    }
    friend BigInt operator-(BigInt a) {
        if (!a.zero()) a.neg = !a.neg;
        return a;
    }
    friend BigInt operator+(const BigInt& a, const BigInt& b) {
        BigInt r;
        if (a.neg == b.neg) {
            r.mag = addmag(a.mag, b.mag);
            r.neg = a.neg;
        } else {
            int c = cmpmag(a.mag, b.mag);
            if (c == 0) return BigInt();
            if (c > 0) {
                r.mag = submag(a.mag, b.mag);
                r.neg = a.neg;
            } else {
                r.mag = submag(b.mag, a.mag);
                r.neg = b.neg;
            }
        }
        r.trim();
        return r;
    }
    friend BigInt operator-(const BigInt& a, const BigInt& b) { return a + (-b); }
    friend BigInt operator*(const BigInt& a, const BigInt& b) {
        if (a.zero() || b.zero()) return BigInt();
        BigInt r;
        r.mag.assign(a.mag.size() + b.mag.size(), 0);
        for (size_t i = 0; i < a.mag.size(); i++) {
            uint64_t c = 0;
            for (size_t j = 0; j < b.mag.size() || c; j++) {
                uint64_t cur = r.mag[i + j] + c + (j < b.mag.size() ? (uint64_t)a.mag[i] * b.mag[j] : 0);
                r.mag[i + j] = (uint32_t)cur;
                c = cur >> 32;
            }
        }
        r.neg = a.neg != b.neg;
        r.trim();
        return r;
    }
    // truncated division (quotient rounded toward zero), by binary long division
    static void divmod(const BigInt& a, const BigInt& b, BigInt& q, BigInt& r) {
        cm::check(!b.zero(), "BigInt division by zero");
        BigInt A = a, B = b;
        A.neg = B.neg = false;
        q = BigInt();
        r = BigInt();
        if (cmpmag(A.mag, B.mag) < 0) {
            r = a;
            return;
        }
        size_t bits = A.mag.size() * 32;
        std::vector<uint32_t> Q(A.mag.size(), 0);
        BigInt R;
        for (size_t i = bits; i-- > 0;) {
            // R = 2R + bit
            uint32_t carry = (A.mag[i / 32] >> (i % 32)) & 1;
            for (auto& x : R.mag) {
                uint32_t nc = x >> 31;
                x = (x << 1) | carry;
                carry = nc;
            }
            if (carry) R.mag.push_back(carry);
            if (cmpmag(R.mag, B.mag) >= 0) {
                R.mag = submag(R.mag, B.mag);
                Q[i / 32] |= (uint32_t)1 << (i % 32);
            }
        }
        q.mag = Q;
        q.neg = a.neg != b.neg;
        q.trim();
        r = R;
        r.neg = a.neg;
        r.trim();
    }
    friend BigInt operator/(const BigInt& a, const BigInt& b) {
        BigInt q, r;
        divmod(a, b, q, r);
        return q;
    }
    friend BigInt operator%(const BigInt& a, const BigInt& b) {
        BigInt q, r;
        divmod(a, b, q, r);
        return r;
    }
    friend bool operator==(const BigInt& a, const BigInt& b) { return a.neg == b.neg && a.mag == b.mag; }
    friend bool operator!=(const BigInt& a, const BigInt& b) { return !(a == b); }
    friend bool operator<(const BigInt& a, const BigInt& b) {
        if (a.neg != b.neg) return a.neg;
        int c = cmpmag(a.mag, b.mag);
        return a.neg ? c > 0 : c < 0;
    }
    friend bool operator>(const BigInt& a, const BigInt& b) { return b < a; }
    friend bool operator<=(const BigInt& a, const BigInt& b) { return !(b < a); }
    BigInt abs() const {
        BigInt r = *this;
        r.neg = false;
        return r;
    }
    bool fits64() const { return mag.size() < 2 || (mag.size() == 2 && !(mag[1] >> 31)); }
    int64_t to64() const {
        cm::check(fits64(), "BigInt does not fit in 64 bits");
        uint64_t u = 0;
        for (size_t i = mag.size(); i-- > 0;) u = (u << 32) | mag[i];
        return neg ? -(int64_t)u : (int64_t)u;
    }
};
