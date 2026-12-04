/**
 * Author: Lilinta
 * License: CC0
 * Description: Bignum
 * Status: stress-tested
 */
const int BASE = 1000000000;
constexpr int get_base_digits(int base) {
    return base <= 1 ? 0 : 1 + get_base_digits(base / 10);
}
const int BASE_DIGITS = get_base_digits(BASE);
struct Digits : vector<ll> {
    Digits() {}
    bool operator< (const Digits &b) const {
        const Digits &a = *this;
        if (sz(a) != sz(b)) return sz(a) < sz(b);
        RFOR(i, sz(a)-1, 0) {
            if (a[i] != b[i]) return a[i] < b[i];
        }
        return false;
    }
    bool operator== (const Digits &b) const {
        const Digits &a = *this;
        if (sz(a) != sz(b)) return false;
        RFOR(i, sz(a)-1, 0) {
            if (a[i] != b[i]) return false;
        }
        return true;
    }
    bool operator> (const Digits &b) const {
        const Digits &a = *this;
        if (sz(a) != sz(b)) return sz(a) > sz(b);
        RFOR(i, sz(a)-1, 0) {
            if (a[i] != b[i]) return a[i] > b[i];
        }
        return false;
    }
    bool operator!= (const Digits &b) const {
        const Digits &a = *this;
        return !(a == b);
    }
    bool operator<= (const Digits &b) const {
        const Digits &a = *this;
        return !(a > b);
    }
    bool operator>= (const Digits &b) const {
        const Digits &a = *this;
        return !(a < b);
    }
    void normalize() {
        Digits &d = *this;
        while (!d.empty() && d.back() == 0) {
            d.pop_back();
        }
    }
    Digits operator+ (const Digits &b) const {
        const Digits &a = *this;
        Digits res;
        ll r = 0;
        FOR(i, 0, max(sz(a), sz(b))-1) {
            ll s = (i >= sz(a) ? 0 : a[i]) + (i >= sz(b) ? 0 : b[i]) + r;
            res.PB(s % BASE);
            r = (s - res.back()) / BASE;
        }
        while (r > 0) {
            res.PB(r % BASE);
            r /= BASE;
        }
        res.normalize();
        return res;
    }
    Digits operator- (const Digits &b) const {
        const Digits &a = *this;
        Digits res;
        ll r = 0;
        FOR(i, 0, max(sz(a), sz(b))-1) {
            ll s = (i >= sz(a) ? 0 : a[i]) - (i >= sz(b) ? 0 : b[i]) - r;
            res.PB((s % BASE + BASE) % BASE);
            r = (res.back() - s) / BASE;
        }
        res.normalize();
        return res;
    }
    friend Digits mul(const Digits &a, ll d, int p) {
        Digits res;
        FOR(_, 1, p) res.PB(0);
        ll r = 0;
        FOR(i, 0, sz(a)-1) {
            ll s = a[i] * d + r;
            res.PB(s % BASE);
            r = (s - res.back()) / BASE;
        }
        while (r > 0) {
            res.PB(r % BASE);
            r /= BASE;
        }
        res.normalize();
        return res;
    }
    Digits operator* (const Digits &b) const {
        const Digits &a = *this;
        Digits res;
        FOR(i, 0, sz(b)-1) {
            res = res + mul(a, b[i], i);
        }
        return res;
    }
};

struct Bignum {
    Digits d;
    bool neg;
    Bignum() : d(), neg(0) {}
    Bignum(const Digits &_d, const bool &_neg) : d(_d), neg(_neg) {
        if (d.empty()) neg = 0;
    }
    Bignum(ll x) {
        neg = x < 0;
        ull ux = neg ? -(ull)x : (ull)x;
        while (ux > 0) {
            d.PB(ux % BASE);
            ux /= BASE;
        }
        d.normalize();
        if (d.empty()) neg = 0;
    }
    Bignum(string s) {
        if (s.empty()) {
            neg = 0;
            return;
        }
        int start = 0;
        if (s[0] == '-') {
            neg = 1;
            start = 1;
        } else {
            neg = 0;
            if (s[0] == '+') start = 1;
        }
        for (int i = sz(s)-1; i >= start; i -= BASE_DIGITS) {
            ll val = 0;
            int l = max(start, i - BASE_DIGITS + 1);
            FOR(j, l, i) {
                val = val * 10 + (s[j] - '0');
            }
            d.PB(val);
        }
        d.normalize();
        if (d.empty()) neg = 0;
    }
    int size() const {
        return sz(d);
    }
    ll& operator[] (int i) {
        return d[i];
    }
    const ll& operator[] (int i) const {
        return d[i];
    }
    friend ostream& operator<< (ostream &out, const Bignum &x) {
        if (sz(x) == 0) {
            out << 0;
            return out;
        }
        if (x.neg) out << '-';
        out << x[sz(x)-1];
        char old_fill = out.fill('0');
        RFOR(i, sz(x)-2, 0) {
            out << setw(BASE_DIGITS) << x[i];
        }
        out.fill(old_fill);
        return out;
    }
    Bignum operator+ (const Bignum &b) const {
        const Bignum &a = *this;
        if (a.neg == b.neg) {
            return Bignum(a.d+b.d, a.neg);
        } else {
            if (a.d >= b.d) {
                return Bignum(a.d-b.d, a.neg);
            } else {
                return Bignum(b.d-a.d, b.neg);
            }
        }
    }
    Bignum operator- (const Bignum &b) const {
        const Bignum &a = *this;
        return a+Bignum(b.d, !b.neg);
    }
    Bignum operator* (const Bignum &b) const {
        const Bignum &a = *this;
        return Bignum(a.d*b.d, a.neg != b.neg);
    }
};