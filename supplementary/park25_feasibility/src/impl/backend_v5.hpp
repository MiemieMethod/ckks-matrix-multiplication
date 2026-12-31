// Local derivative of pinned vendor/g15_r3_final/backend_v4.cpp. Historical main excluded.
#pragma once
// Unified v4: Optimal Pure-Dense PPMM Kernels (Cand E slab_e, Cand B slab_b, Cand D stair_d)
// and Equal First-Class OpenMP Multi-Thread Scaling (T in {1,2,4,8}) for LHJ26 & Folded-CCMM.
// Server representation: bit-reversed negacyclic NTT, Montgomery residues, pinned libflint 3.6.0.
// Client-only secret/encoding routines are never called by Evaluator or PPMM.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
#include <dlfcn.h>
#include <unistd.h>
#include <sys/wait.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#ifdef __linux__
#include <sched.h>
#include <sys/resource.h>
#endif

namespace unified {
using U = std::uint64_t;
using Wide = __uint128_t;
using S = std::int64_t;
using Real = long double;
using Complex = std::complex<Real>;
using Clock = std::chrono::steady_clock;
struct ExtraMeters {
    double recon=0,encode_coeff=0,encrypt_coeff=0,decrypt_poly=0,outer=0,inner=0,cmt=0,subring=0,tail=0,keygen=0;
};
inline thread_local ExtraMeters extra;
struct ExtraTimer {
    Clock::time_point t=Clock::now();
    double* field;
    explicit ExtraTimer(double& slot):field(&slot){}
    void end(){if(field){auto stop=Clock::now();*field+=std::chrono::duration<double>(stop-t).count();field=nullptr;}}
    ~ExtraTimer(){end();}
};
using Vec = std::vector<U>;
constexpr Real pi = 3.141592653589793238462643383279502884L;

void require(bool ok, const std::string& message) {
    if (!ok) { throw std::runtime_error(message); }
}
double elapsed(Clock::time_point t) { return std::chrono::duration<double>(Clock::now() - t).count(); }
U mulmod(U a, U b, U q) { return static_cast<U>((static_cast<Wide>(a) * b) % q); }
U powmod(U a, U e, U q) {
    U r = 1;
    while (e != 0) {
        if ((e & 1U) != 0) { r = mulmod(r, a, q); }
        a = mulmod(a, a, q);
        e >>= 1U;
    }
    return r;
}
bool prime(U q) {
    if (q < 2) { return false; }
    for (U p : {2ULL,3ULL,5ULL,7ULL,11ULL,13ULL,17ULL,19ULL,23ULL,29ULL,31ULL,37ULL}) {
        if (q % p == 0) { return q == p; }
    }
    U x = q - 1; unsigned s = 0;
    while ((x & 1U) == 0) { x >>= 1U; ++s; }
    for (U a : {2ULL,325ULL,9375ULL,28178ULL,450775ULL,9780504ULL,1795265022ULL}) {
        if (a % q == 0) { continue; }
        U v = powmod(a % q, x, q);
        if (v == 1 || v == q - 1) { continue; }
        bool pass = false;
        for (unsigned j = 1; j < s; ++j) {
            v = mulmod(v, v, q);
            if (v == q - 1) { pass = true; break; }
        }
        if (!pass) { return false; }
    }
    return true;
}
U find_prime(unsigned bits, std::size_t n, const std::set<U>& used) {
    require(bits >= 20 && bits <= 60, "prime bits must be in [20,60]");
    // At N=8192 include the GL W-axis (17) in the splitting condition.
    const U step = 2 * static_cast<U>(n) * (n==8192 ? 17 : 1), bound = U{1} << bits;
    U q = ((bound - 2) / step) * step + 1;
    for (; q > bound / 2; q -= step) {
        if (used.count(q) == 0 && prime(q)) { return q; }
    }
    throw std::runtime_error("no requested NTT prime");
}
bool power2(std::size_t x) { return x != 0 && (x & (x - 1)) == 0; }
std::size_t log2_exact(std::size_t x) {
    require(power2(x), "expected power of two");
    std::size_t r = 0;
    for (; x > 1; x >>= 1U) { ++r; }
    return r;
}
U mix(U z) {
    z = (z ^ (z >> 30U)) * UINT64_C(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27U)) * UINT64_C(0x94d049bb133111eb);
    return z ^ (z >> 31U);
}
struct Rng {
    U state;
    U next() { state += UINT64_C(0x9e3779b97f4a7c15); return mix(state); }
    U uniform(U q) {
        const U threshold = (U{0} - q) % q;
        for (;;) { U x = next(); if (x >= threshold) { return x % q; } }
    }
    Real unit() { return (static_cast<Real>(next() >> 11U) + 0.5L) / 9007199254740992.0L; }
    S error() {
        return static_cast<S>(std::llround(3.2L * std::sqrt(-2 * std::log(unit())) * std::cos(2 * pi * unit())));
    }
};
U signed_mod(S a, U q) {
    if (a >= 0) { return static_cast<U>(a) % q; }
    const U magnitude = static_cast<U>(-(a + 1)) + 1;
    const U r = magnitude % q;
    return r == 0 ? 0 : q - r;
}

struct Mont {
    U q, q2, inv, r2, R, barrett_mu, r_shoup;
    explicit Mont(U modulus) : q(modulus), q2(2 * modulus), inv(1), r2(0), R(0), barrett_mu(0), r_shoup(0) {
        require(q < (U{1} << 62U) && (q & 1U) != 0, "Montgomery modulus out of range");
        for (unsigned j = 0; j < 6; ++j) { inv *= 2 - q * inv; }
        inv = U{0} - inv;
        R = static_cast<U>((static_cast<Wide>(1) << 64U) % q);
        r2 = mulmod(R, R, q);
        barrett_mu = static_cast<U>((static_cast<Wide>(1) << 64U) / q);
        r_shoup = static_cast<U>((static_cast<Wide>(R) << 64U) / q);
    }
    U barrett(U x) const {
        const U qhat = static_cast<U>((static_cast<Wide>(x) * barrett_mu) >> 64U);
        U r = x - qhat * q;
        if (r >= q) { r -= q; }
        return r;
    }
    U reduce(Wide t) const {
        const U m = static_cast<U>(t) * inv;
        U v = static_cast<U>((t + static_cast<Wide>(m) * q) >> 64U);
        if (v >= q) { v -= q; }
        return v;
    }
    U mul(U a, U b) const { return reduce(static_cast<Wide>(a) * b); }
    U in(U a) const { return reduce(static_cast<Wide>(a) * r2); }
    U out(U a) const { return reduce(a); }
    U add(U a, U b) const { const U v = a + b; return v >= q ? v - q : v; }
    U sub(U a, U b) const { return a >= b ? a - b : q - (b - a); }
};

struct Counters {
    U ntt_calls = 0, intt_calls = 0, flint_gemm_calls = 0;
    U ks_count = 0, rescale_count = 0, nominal_flint_mults = 0;
    void add(const Counters& o) {
        ntt_calls += o.ntt_calls;
        intt_calls += o.intt_calls;
        flint_gemm_calls += o.flint_gemm_calls;
        ks_count += o.ks_count;
        rescale_count += o.rescale_count;
        nominal_flint_mults += o.nominal_flint_mults;
    }
    bool operator==(const Counters& x) const {
        return std::tie(ntt_calls, intt_calls, flint_gemm_calls, ks_count, rescale_count, nominal_flint_mults) ==
               std::tie(x.ntt_calls, x.intt_calls, x.flint_gemm_calls, x.ks_count, x.rescale_count, x.nominal_flint_mults);
    }
};
thread_local Counters tl_hw;
// Precision-only audit observer. Enabled by the driver only during server work.
// One thread is required by this isolated harness; no target behavior in the hook.
using AuditHook = std::function<void(const char*, U, std::size_t)>;
inline AuditHook precision_hook;
inline void precision_event(const char* kind, U g=0, std::size_t ell=0) {
    if (precision_hook) precision_hook(kind, g, ell);
}

struct PhaseTimings {
    double flint_gemm_s = 0, ppmm_pack_s = 0, ks_nontrace_s = 0;
    double trace_ks_s = 0, trace_addraw_s = 0, rescale_s = 0, other_s = 0;
    double flint_cpu_s = 0, pack_cpu_s = 0;
    double sum_exclusive() const {
        return flint_gemm_s + ppmm_pack_s + ks_nontrace_s + trace_ks_s + trace_addraw_s + rescale_s + other_s;
    }
};

std::size_t bitrev(std::size_t x, std::size_t bits) {
    std::size_t y = 0;
    for (std::size_t i = 0; i < bits; ++i) { y = 2 * y + (x & 1U); x >>= 1U; }
    return y;
}
std::vector<U> pick_primes_below(unsigned bits, std::size_t n, std::size_t count, std::set<U>& used) {
    std::vector<U> result;
    while (result.size() < count) { U q = find_prime(bits, n, used); used.insert(q); result.push_back(q); }
    return result;
}

inline thread_local bool lazy_keys=false, mont_tile=false, read_column=false;
inline thread_local U raw_digit_calls=0, actual_tiles=0;
struct Ntt {
    std::size_t n, e;
    Mont m;
    U psi, inv_n_std, inv_n_shoup;
    std::vector<std::size_t> br;
    std::vector<Vec> roots_std, roots_shoup, invroots_std, invroots_shoup;
    Ntt(std::size_t degree, U q, U prescribed_psi = 0)
        : n(degree), e(log2_exact(n)), m(q), psi(prescribed_psi),
          inv_n_std(powmod(n, q - 2, q)), inv_n_shoup(0), br(n) {
        require((q - 1) % (2 * n) == 0 && prime(q), "invalid NTT parameters");
        inv_n_std = mulmod(inv_n_std, powmod(m.R, q - 2, q), q);
        inv_n_shoup = static_cast<U>((static_cast<Wide>(inv_n_std) << 64U) / q);
        for (U a = 2; psi == 0; ++a) {
            U x = powmod(a, (q - 1) / (2 * n), q);
            if (powmod(x, n, q) == q - 1) { psi = x; }
        }
        require(powmod(psi, n, q) == q - 1, "invalid primitive root");
        for (std::size_t p = 0; p < n; ++p) { br[p] = bitrev(p, e); }
        const U ip = powmod(psi, q - 2, q);
        for (std::size_t s = 0; s < e; ++s) {
            const std::size_t blocks = std::size_t{1} << s, stride = n / (2 * blocks);
            Vec ws(blocks), wsh(blocks), iws(blocks), iwsh(blocks);
            for (std::size_t b = 0; b < blocks; ++b) {
                const U exponent = (2 * bitrev(b, s) + 1) * stride;
                ws[b] = powmod(psi, exponent, q);
                wsh[b] = static_cast<U>((static_cast<Wide>(ws[b]) << 64U) / q);
                iws[b] = powmod(ip, exponent, q);
                iwsh[b] = static_cast<U>((static_cast<Wide>(iws[b]) << 64U) / q);
            }
            roots_std.push_back(std::move(ws));
            roots_shoup.push_back(std::move(wsh));
            invroots_std.push_back(std::move(iws));
            invroots_shoup.push_back(std::move(iwsh));
        }
    }
    void ct_stage_lazy(U* __restrict a, std::size_t s) const {
        const std::size_t stride = n / (std::size_t{2} << s);
        const std::size_t blocks = roots_std[s].size();
        const U* __restrict wp = roots_std[s].data();
        const U* __restrict wsp = roots_shoup[s].data();
        const U q = m.q, q2 = m.q2;
        for (std::size_t b = 0; b < blocks; ++b) {
            const U w = wp[b], ws = wsp[b];
            U* __restrict p0 = a + 2 * stride * b;
            U* __restrict p1 = p0 + stride;
            for (std::size_t j = 0; j < stride; ++j) {
                U u = p0[j]; if (u >= q2) { u -= q2; }
                const U x = p1[j];
                const U qh = static_cast<U>((static_cast<Wide>(x) * ws) >> 64U);
                const U v = x * w - qh * q;
                p0[j] = u + v;
                p1[j] = u + q2 - v;
            }
        }
    }
    void gs_stage_lazy(U* __restrict a, std::size_t s) const {
        const std::size_t stride = n / (std::size_t{2} << s);
        const std::size_t blocks = invroots_std[s].size();
        const U* __restrict wp = invroots_std[s].data();
        const U* __restrict wsp = invroots_shoup[s].data();
        const U q = m.q, q2 = m.q2;
        for (std::size_t b = 0; b < blocks; ++b) {
            const U w = wp[b], ws = wsp[b];
            U* __restrict p0 = a + 2 * stride * b;
            U* __restrict p1 = p0 + stride;
            for (std::size_t j = 0; j < stride; ++j) {
                const U u = p0[j], v = p1[j];
                U t = u + v; if (t >= q2) { t -= q2; }
                p0[j] = t;
                const U diff = u + q2 - v;
                const U qh = static_cast<U>((static_cast<Wide>(diff) * ws) >> 64U);
                p1[j] = diff * w - qh * q;
            }
        }
    }
    template<size_t width> inline void short_ct(U* __restrict buf,size_t s)const{
        const U q=m.q,qq=2*q;
        for(size_t b=0;b<n/(2*width);++b){
            const U w=roots_std[s][b],ws=roots_shoup[s][b];
            U* v=buf+2*b*width;
            for(size_t i=0;i<width;++i){
                const U x=v[i+width],t=x*w-U((Wide(x)*ws)>>64)*q;
                const U y=v[i],u=y>=qq?y-qq:y;
                v[i]=u+t;v[i+width]=u+qq-t;
            }
        }
    }
    void raw_forward(Vec& a) const {
        require(n>=16 && a.size()==n&&m.q<(U(1)<<60),"raw forward");
        ++tl_hw.ntt_calls;precision_event("NTT");
        U* p=a.data();
        for(size_t j=0;j+4<e;++j)ct_stage_lazy(p,j);
        short_ct<8>(p,e-4);short_ct<4>(p,e-3);short_ct<2>(p,e-2);short_ct<1>(p,e-1);
    }
    void forward(Vec& a) const {
        require(a.size() == n, "NTT length");
        ++tl_hw.ntt_calls; precision_event("NTT");
        U* __restrict p = a.data();
        for (std::size_t s = 0; s < e; ++s) { ct_stage_lazy(p, s); }
        const U q = m.q, R = m.R, rs = m.r_shoup;
        for (std::size_t j = 0; j < n; ++j) {
            const U x = p[j];
            const U qh = static_cast<U>((static_cast<Wide>(x) * rs) >> 64U);
            U r = x * R - qh * q;
            if (r >= q) { r -= q; }
            p[j] = r;
        }
    }
    void inverse(Vec& a) const {
        require(a.size() == n, "iNTT length");
        ++tl_hw.intt_calls; precision_event("iNTT");
        U* __restrict p = a.data();
        for (std::size_t s = e; s > 0; --s) { gs_stage_lazy(p, s - 1); }
        const U q = m.q, w = inv_n_std, ws = inv_n_shoup;
        for (std::size_t j = 0; j < n; ++j) {
            const U x = p[j];
            const U qh = static_cast<U>((static_cast<Wide>(x) * ws) >> 64U);
            U r = x * w - qh * q;
            if (r >= q) { r -= q; }
            p[j] = r;
        }
    }
    Vec fwd(Vec a) const { forward(a); return a; }
    Vec inv(Vec a) const { inverse(a); return a; }
};

struct Big {
    static constexpr std::size_t CAP = 16;
    std::array<U, CAP> a{};
    std::size_t len = 1;
    explicit Big(U x = 0) { a[0] = x; len = 1; }
    void trim() { while (len > 1 && a[len - 1] == 0) { --len; } }
    U mod(U q) const {
        U r = 0;
        for (std::size_t i = len; i > 0; --i) { r = static_cast<U>(((static_cast<Wide>(r) << 64U) + a[i - 1]) % q); }
        return r;
    }
    void scale(U v) {
        U carry = 0;
        for (std::size_t i = 0; i < len; ++i) {
            const Wide z = static_cast<Wide>(a[i]) * v + carry;
            a[i] = static_cast<U>(z);
            carry = static_cast<U>(z >> 64U);
        }
        if (carry != 0) { require(len < CAP, "Big overflow"); a[len++] = carry; }
        trim();
    }
    void add_scaled(const Big& b, U v) {
        if (v == 0) { return; }
        const std::size_t m = std::max(len, b.len);
        for (std::size_t i = len; i < m; ++i) { a[i] = 0; }
        len = m;
        Wide carry = 0;
        for (std::size_t i = 0; i < m; ++i) {
            const U bi = i < b.len ? b.a[i] : 0;
            const Wide z = static_cast<Wide>(a[i]) + static_cast<Wide>(bi) * v + carry;
            a[i] = static_cast<U>(z);
            carry = z >> 64U;
        }
        while (carry != 0) { require(len < CAP, "Big overflow"); a[len++] = static_cast<U>(carry); carry >>= 64U; }
        trim();
    }
    bool greater(const Big& b) const {
        if (len != b.len) { return len > b.len; }
        for (std::size_t i = len; i > 0; --i) {
            if (a[i - 1] != b.a[i - 1]) { return a[i - 1] > b.a[i - 1]; }
        }
        return false;
    }
    Big minus(const Big& b) const {
        require(!b.greater(*this), "negative unsigned bigint");
        Big c = *this; U borrow = 0;
        for (std::size_t i = 0; i < len; ++i) {
            const U bi = i < b.len ? b.a[i] : 0;
            const Wide sub = static_cast<Wide>(bi) + borrow;
            c.a[i] = static_cast<U>(static_cast<Wide>(a[i]) - sub);
            borrow = static_cast<Wide>(a[i]) < sub ? 1 : 0;
        }
        require(borrow == 0, "bigint borrow");
        c.trim();
        return c;
    }
    Real real() const {
        Real x = 0;
        for (std::size_t i = len; i > 0; --i) { x = std::ldexp(x, 64) + static_cast<Real>(a[i - 1]); }
        return x;
    }
};
struct Crt {
    Vec q, inv;
    std::vector<Mont> mods;
    std::vector<Big> prefixes;
    Big product;
    explicit Crt(Vec qs) : q(std::move(qs)), product(1) {
        for (U p : q) {
            mods.emplace_back(p);
            prefixes.push_back(product);
            inv.push_back(mods.back().in(powmod(product.mod(p), p - 2, p)));
            product.scale(p);
        }
    }
    U mod_fast(const Big& x, std::size_t j) const {
        const auto& m = mods[j];
        U r = 0;
        for (std::size_t i = x.len; i > 0; --i) {
            const U hi = m.mul(r, m.r2);
            const U lo = m.barrett(x.a[i - 1]);
            r = m.add(hi, lo);
        }
        return r;
    }
    Big reconstruct(const Vec& residues) const {
        require(residues.size() == q.size(), "CRT shape mismatch");
        Big x;
        for (std::size_t j = 0; j < q.size(); ++j) {
            const auto& m = mods[j];
            const U v = mod_fast(x, j);
            const U diff = m.sub(residues[j], v);
            const U coeff = m.mul(diff, inv[j]);
            x.add_scaled(prefixes[j], coeff);
        }
        return x;
    }
    Real centered(const Vec& residues) const {
        const Big x = reconstruct(residues);
        Big twice = x; twice.scale(2);
        return twice.greater(product) ? -product.minus(x).real() : x.real();
    }
};

struct Context {
    std::size_t n, L;
    std::vector<Ntt> nt;
    Vec inv_p_mont;
    std::vector<Vec> inv_q_mont;
    Context(std::size_t degree, const std::vector<unsigned>& bits, unsigned pbits) : n(degree), L(bits.size()) {
        require(n == 1024 || n == 2048 || n == 8192 || n == 16384 || n == 32768,
                "N must be 1024/2048 TEST_ONLY, or 8192/16384/32768");
        require(L >= 2 && L <= 14, "Q requires 2..14 limbs");
        std::set<U> used;
        const U p = pick_primes_below(pbits, n, 1, used)[0];
        U previous = p;
        Real logpq = std::log2(static_cast<Real>(p));
        for (unsigned b : bits) {
            const U q = pick_primes_below(b, n, 1, used)[0];
            require(q < previous, "prime order P>q0>q1>... violated");
            previous = q;
            logpq += std::log2(static_cast<Real>(q));
            nt.emplace_back(n, q);
        }
        // Small N is an explicitly insecure algebra/precision regression configuration.
        require(n < 8192 || logpq <= static_cast<Real>(n == 8192 ? 214 : n == 16384 ? 430 : 868), "modulus budget");
        nt.emplace_back(n, p);
        inv_p_mont.resize(L);
        for (std::size_t l = 0; l < L; ++l) {
            const auto& m = nt[l].m;
            inv_p_mont[l] = m.in(powmod(p % m.q, m.q - 2, m.q));
        }
        inv_q_mont.assign(L, Vec(L, 0));
        for (std::size_t last = 1; last < L; ++last) {
            const U pl = nt[last].m.q;
            for (std::size_t l = 0; l < last; ++l) {
                const auto& m = nt[l].m;
                inv_q_mont[last][l] = m.in(powmod(pl % m.q, m.q - 2, m.q));
            }
        }
    }
};

struct Poly {
    std::vector<Vec> v;
    Poly() = default;
    Poly(std::size_t limbs, std::size_t n) : v(limbs, Vec(n, 0)) {}
};
struct Ct { Poly b, a; Real scale = 1; };
Poly zero(const Context& c, std::size_t limbs = 0) { return Poly(limbs == 0 ? c.L : limbs, c.n); }
void add_into(const Context& c, Poly& a, const Poly& b) {
    require(a.v.size() == b.v.size(), "polynomial level mismatch");
    for (std::size_t l = 0; l < a.v.size(); ++l) {
        const auto& m = c.nt[l].m;
        for (std::size_t j = 0; j < c.n; ++j) { a.v[l][j] = m.add(a.v[l][j], b.v[l][j]); }
    }
}
void add_into(const Context& c, Ct& a, const Ct& b) {
    require(a.scale == b.scale, "addition requires identical scales");
    add_into(c, a.b, b.b);
    add_into(c, a.a, b.a);
}
Poly multiply(const Context& c, const Poly& a, const Poly& b) {
    require(a.v.size() == b.v.size(), "polynomial level mismatch");
    Poly r(a.v.size(), c.n);
    for (std::size_t l = 0; l < a.v.size(); ++l) {
        for (std::size_t j = 0; j < c.n; ++j) { r.v[l][j] = c.nt[l].m.mul(a.v[l][j], b.v[l][j]); }
    }
    return r;
}
// New single-thread driver timers. These four spans do not nest.
struct FmmMeters { double raw=0, ks=0, rescale=0, gemm=0; U calls=0; };
inline thread_local FmmMeters meters;
inline size_t leaf_width=16;
struct FmmSpan {
    double &dst;
    Clock::time_point t=Clock::now();
    explicit FmmSpan(double &x):dst(x){}
    ~FmmSpan(){dst+=elapsed(t);}
};
Poly raw(const Context& c, const Poly& a, U g) {
    FmmSpan span(meters.raw);
    precision_event("RawPolynomial", g, a.v.size());
    require((g & 1U) != 0 && g < 2 * c.n, "invalid Galois element");
    Poly r(a.v.size(), c.n);
    for (std::size_t j = 0; j < c.n; ++j) {
        const std::size_t source = c.nt[0].br[static_cast<std::size_t>(((2 * c.nt[0].br[j] + 1) * g) % (2 * c.n) - 1) / 2];
        for (std::size_t l = 0; l < a.v.size(); ++l) { r.v[l][j] = a.v[l][source]; }
    }
    return r;
}
Ct raw(const Context& c, const Ct& a, U g) { return {raw(c, a.b, g), raw(c, a.a, g), a.scale}; }
U sigma(const Context& c, S exponent) {
    const S order = static_cast<S>(c.n / 2);
    const S e = (exponent % order + order) % order;
    return powmod(5, static_cast<U>(e), 2 * c.n);
}
Poly coefficients(const Context& c, const std::vector<S>& x, std::size_t limbs) {
    require(x.size() == c.n && limbs <= c.nt.size(), "coefficient shape mismatch");
    Poly r(limbs, c.n);
    for (std::size_t l = 0; l < limbs; ++l) {
        Vec v(c.n);
        for (std::size_t j = 0; j < c.n; ++j) { v[j] = signed_mod(x[j], c.nt[l].m.q); }
        r.v[l] = c.nt[l].fwd(v);
    }
    return r;
}
Poly random_poly(const Context& c, Rng& rng, std::size_t limbs, bool divisible_p = false) {
    Poly r(limbs, c.n);
    for (std::size_t l = 0; l < limbs; ++l) {
        if (divisible_p && l == c.L) { continue; }
        for (U& x : r.v[l]) { x = c.nt[l].m.in(rng.uniform(c.nt[l].m.q)); }
    }
    return r;
}
struct Secret { Poly full; };
Secret client_secret(const Context& c, U seed) {
    Rng rng{seed};
    std::vector<S> coeff(c.n);
    for (S& x : coeff) { x = static_cast<S>(rng.uniform(3)) - 1; }
    return {coefficients(c, coeff, c.L + 1)};
}
struct Key { std::vector<Ct> digits; };
struct KeyPlan { std::set<U> autos, products; };
struct Keys { std::map<U, Key> autos, products; bool k_format=false; };
Key client_key(const Context& c, const Secret& s, const Poly& target, bool exact, Rng& rng) {
    Key key;
    const U p = c.nt[c.L].m.q;
    for (std::size_t digit = 0; digit < c.L; ++digit) {
        Ct d{zero(c, c.L + 1), random_poly(c, rng, c.L + 1, exact)};
        std::vector<S> ec(c.n, 0);
        if (!exact) { for (S& e : ec) { e = rng.error(); } }
        const Poly err = coefficients(c, ec, c.L + 1);
        for (std::size_t l = 0; l <= c.L; ++l) {
            const auto& m = c.nt[l].m;
            const U factor = m.in(l == digit ? p % m.q : 0);
            for (std::size_t j = 0; j < c.n; ++j) {
                d.b.v[l][j] = m.add(m.sub(m.mul(factor, target.v[l][j]), m.mul(d.a.v[l][j], s.full.v[l][j])), err.v[l][j]);
            }
        }
        key.digits.push_back(std::move(d));
    }
    return key;
}
Keys client_keys(const Context& c, const Secret& s, const KeyPlan& plan, bool exact, U seed) {
    Keys k;
    for (U g : plan.autos) { if (g != 1) { Rng rng{mix(seed ^ (2*g))}; k.autos.emplace(g, client_key(c, s, raw(c, s.full, g), exact, rng)); } }
    for (U g : plan.products) { Rng rng{mix(seed ^ (2*g+1))}; k.products.emplace(g, client_key(c, s, multiply(c, s.full, raw(c, s.full, g)), exact, rng)); }
    return k;
}
Ct client_encrypt(const Context& c, const Secret& s, const Poly& message, bool exact, Rng& rng) {
    require(message.v.size() == c.L, "encryption level mismatch");
    Ct ct{message, random_poly(c, rng, c.L)};
    std::vector<S> e(c.n, 0);
    if (!exact) { for (S& x : e) { x = rng.error(); } }
    const Poly noise = coefficients(c, e, c.L);
    for (std::size_t l = 0; l < c.L; ++l) {
        const auto& m = c.nt[l].m;
        for (std::size_t j = 0; j < c.n; ++j) {
            ct.b.v[l][j] = m.add(m.sub(ct.b.v[l][j], m.mul(ct.a.v[l][j], s.full.v[l][j])), noise.v[l][j]);
        }
    }
    return ct;
}
Poly client_decrypt(const Context& c, const Secret& s, const Ct& ct) {
    ExtraTimer elapsed_decrypt(extra.decrypt_poly);
    Poly p = ct.b;
    for (std::size_t l = 0; l < p.v.size(); ++l) {
        const auto& m = c.nt[l].m;
        for (std::size_t j = 0; j < c.n; ++j) { p.v[l][j] = m.add(p.v[l][j], m.mul(ct.a.v[l][j], s.full.v[l][j])); }
    }
    return p;
}

template<class T> std::string str(T value) { std::ostringstream os; os << std::setprecision(18) << value; return os.str(); }
std::string sha256_bytes(const std::vector<std::uint8_t>& data) {
    static constexpr std::array<std::uint32_t, 64> K = {
        0x428a2f98U,0x71374491U,0xb5c0fbcfU,0xe9b5dba5U,0x3956c25bU,0x59f111f1U,0x923f82a4U,0xab1c5ed5U,
        0xd807aa98U,0x12835b01U,0x243185beU,0x550c7dc3U,0x72be5d74U,0x80deb1feU,0x9bdc06a7U,0xc19bf174U,
        0xe49b69c1U,0xefbe4786U,0x0fc19dc6U,0x240ca1ccU,0x2de92c6fU,0x4a7484aaU,0x5cb0a9dcU,0x76f988daU,
        0x983e5152U,0xa831c66dU,0xb00327c8U,0xbf597fc7U,0xc6e00bf3U,0xd5a79147U,0x06ca6351U,0x14292967U,
        0x27b70a85U,0x2e1b2138U,0x4d2c6dfcU,0x53380d13U,0x650a7354U,0x766a0abbU,0x81c2c92eU,0x92722c85U,
        0xa2bfe8a1U,0xa81a664bU,0xc24b8b70U,0xc76c51a3U,0xd192e819U,0xd6990624U,0xf40e3585U,0x106aa070U,
        0x19a4c116U,0x1e376c08U,0x2748774cU,0x34b0bcb5U,0x391c0cb3U,0x4ed8aa4aU,0x5b9cca4fU,0x682e6ff3U,
        0x748f82eeU,0x78a5636fU,0x84c87814U,0x8cc70208U,0x90befffaU,0xa4506cebU,0xbef9a3f7U,0xc67178f2U
    };
    const auto rotr = [](std::uint32_t x, unsigned r) -> std::uint32_t { return (x >> r) | (x << (32U - r)); };
    std::array<std::uint32_t, 8> H = {
        0x6a09e667U,0xbb67ae85U,0x3c6ef372U,0xa54ff53aU,0x510e527fU,0x9b05688cU,0x1f83d9abU,0x5be0cd19U
    };
    std::vector<std::uint8_t> msg = data;
    const std::uint64_t bitlen = static_cast<std::uint64_t>(msg.size()) * 8ULL;
    msg.push_back(0x80U);
    while ((msg.size() % 64U) != 56U) { msg.push_back(0U); }
    for (int sh = 56; sh >= 0; sh -= 8) { msg.push_back(static_cast<std::uint8_t>((bitlen >> static_cast<unsigned>(sh)) & 0xffU)); }
    for (std::size_t off = 0; off < msg.size(); off += 64U) {
        std::array<std::uint32_t, 64> W{};
        for (std::size_t i = 0; i < 16U; ++i) {
            W[i] = (static_cast<std::uint32_t>(msg[off + 4U * i]) << 24U) |
                   (static_cast<std::uint32_t>(msg[off + 4U * i + 1U]) << 16U) |
                   (static_cast<std::uint32_t>(msg[off + 4U * i + 2U]) << 8U) |
                   static_cast<std::uint32_t>(msg[off + 4U * i + 3U]);
        }
        for (std::size_t i = 16U; i < 64U; ++i) {
            const std::uint32_t s0 = rotr(W[i - 15U], 7U) ^ rotr(W[i - 15U], 18U) ^ (W[i - 15U] >> 3U);
            const std::uint32_t s1 = rotr(W[i - 2U], 17U) ^ rotr(W[i - 2U], 19U) ^ (W[i - 2U] >> 10U);
            W[i] = W[i - 16U] + s0 + W[i - 7U] + s1;
        }
        std::uint32_t a = H[0], b = H[1], c = H[2], d = H[3], e = H[4], f = H[5], g = H[6], h = H[7];
        for (std::size_t i = 0; i < 64U; ++i) {
            const std::uint32_t S1 = rotr(e, 6U) ^ rotr(e, 11U) ^ rotr(e, 25U);
            const std::uint32_t ch = (e & f) ^ ((~e) & g);
            const std::uint32_t t1 = h + S1 + ch + K[i] + W[i];
            const std::uint32_t S0 = rotr(a, 2U) ^ rotr(a, 13U) ^ rotr(a, 22U);
            const std::uint32_t maj = (a & b) ^ (a & c) ^ (b & c);
            const std::uint32_t t2 = S0 + maj;
            h = g; g = f; f = e; e = d + t1; d = c; c = b; b = a; a = t1 + t2;
        }
        H[0] += a; H[1] += b; H[2] += c; H[3] += d; H[4] += e; H[5] += f; H[6] += g; H[7] += h;
    }
    std::ostringstream os;
    os << std::hex << std::setfill('0');
    for (std::uint32_t v : H) { os << std::setw(8) << v; }
    return os.str();
}
std::string sha256_file(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in.good()) { return ""; }
    std::vector<std::uint8_t> buf((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    return sha256_bytes(buf);
}

// Exact FLINT 3.6.0 LP64 ABI + window API.
struct nmod_t { uint64_t n; uint64_t ninv; uint64_t norm; };
struct nmod_mat_struct { uint64_t* entries; int64_t r; int64_t c; int64_t stride; nmod_t mod; };
using nmod_mat_t = nmod_mat_struct[1];
static_assert(sizeof(nmod_t) == 24 && sizeof(nmod_mat_struct) == 56 &&
    offsetof(nmod_mat_struct, entries) == 0 && offsetof(nmod_mat_struct, r) == 8 &&
    offsetof(nmod_mat_struct, c) == 16 && offsetof(nmod_mat_struct, stride) == 24 &&
    offsetof(nmod_mat_struct, mod) == 32 && offsetof(nmod_t, norm) == 16, "FLINT LP64 ABI");
static_assert(sizeof(long) == 8 && sizeof(void*) == 8, "Linux LP64 required");
static_assert(std::numeric_limits<Real>::digits >= 64, "80-bit long double required");

inline std::string resolve_flint_path() {
    if (const char* value = std::getenv("R2_FLINT")) {
        if (*value) return value;
    }
    auto root = std::filesystem::read_symlink("/proc/self/exe").parent_path().parent_path();
    return (root / ".deps" / "python_flint.libs" / "libflint-6839011d.so.24.0.0").string();
}
constexpr const char* pinned_flint_sha = "871a4132fd1e9f3638391b2208e07088f8e3e72a10e41d45f58b150a60c2a1a9";

#include "fmm_kernel.hpp"
// Both inputs Montgomery. Keep accumulators wide until an entire leaf dot is complete.
template<int K> inline void tile_mm(nmod_mat_struct* C,const nmod_mat_struct* A,const nmod_mat_struct* B,const Mont& m){
    const auto ar=A->stride, br=B->stride, cr=C->stride;
    for(int i=0;i<2*K;++i){
        const U* __restrict row=A->entries+i*ar;
        U* __restrict out=C->entries+i*cr;
        for(int j=0;j<2*K;j+=4){
            Wide a=0,b=0,c=0,d=0;
            for(int k=0;k<K;++k){
                Wide x=row[k];const U* __restrict r=B->entries+k*br+j;
                a+=x*r[0]; b+=x*r[1];c+=x*r[2];d+=x*r[3];
            }
            out[j]=m.reduce(a);out[j+1]=m.reduce(b);out[j+2]=m.reduce(c);out[j+3]=m.reduce(d);
        }
    }
}
#include "r2_fmm.hpp"
inline thread_local const Mont* tile_mod=nullptr;
inline void montgomery_leaf(nmod_mat_struct* C,const nmod_mat_struct* A,const nmod_mat_struct* B){
    const auto k=A->c;
    if(!tile_mod||tile_mod->q!=A->mod.n||A->r!=2*k||B->r!=k||B->c!=2*k||C->c!=2*k||C->r!=2*k||tile_mod->q>=(U(1)<<60))
        throw std::logic_error("dot product contract");
    ++actual_tiles;
    if(k==8)tile_mm<8>(C,A,B,*tile_mod);
    else if(k==16)tile_mm<16>(C,A,B,*tile_mod);
    else throw std::logic_error("unverified leaf");
}
struct Flint {
    void* handle = nullptr;
    using Init = void(*)(nmod_mat_struct*, int64_t, int64_t, uint64_t);
    using Clear = void(*)(nmod_mat_struct*);
    using Mul = void(*)(nmod_mat_struct*, const nmod_mat_struct*, const nmod_mat_struct*);
    using WinInit = void(*)(nmod_mat_struct*, const nmod_mat_struct*, int64_t, int64_t, int64_t, int64_t);
    using WinClear = void(*)(nmod_mat_struct*);
    Init init = nullptr;
    Clear clear = nullptr;
    Mul mul = nullptr;
    WinInit win_init = nullptr;
    WinClear win_clear = nullptr;
    template<class T> T symbol(const char* name) {
        dlerror();
        void* sym = dlsym(handle, name);
        const char* err = dlerror();
        require(err == nullptr && sym != nullptr, std::string("FLINT symbol: ") + name);
        return reinterpret_cast<T>(sym);
    }
    explicit Flint(const std::string& path) {
        require(sha256_file(path) == pinned_flint_sha, "FLINT SHA-256 mismatch");
        handle = dlopen(path.c_str(), RTLD_NOW | RTLD_LOCAL);
        if (!handle) { const char* e = dlerror(); throw std::runtime_error(e ? e : "dlopen failed"); }
        require(std::string(symbol<const char*>("flint_version")) == "3.6.0", "FLINT version mismatch");
        symbol<void(*)(int)>("flint_set_num_threads")(1);
        init = symbol<Init>("nmod_mat_init");
        clear = symbol<Clear>("nmod_mat_clear");
        mul = symbol<Mul>("nmod_mat_mul_classical");
        win_init = symbol<WinInit>("nmod_mat_window_init");
        win_clear = symbol<WinClear>("nmod_mat_window_clear");
    }
    ~Flint() { if (handle) { dlclose(handle); } }
    Flint(const Flint&) = delete;
    Flint& operator=(const Flint&) = delete;
    double gemm(nmod_mat_t out, const nmod_mat_t left, const nmod_mat_t right) const {
        const auto t0 = Clock::now();
        if(r2_fmm_enabled){
            require(mont_tile,"R2 FMM requires Montgomery operands on both sides");
            Mont mod(left->mod.n);r2_fmm(out,left,right,mod);
        }else if(mont_tile){
            Mont mod(left->mod.n);tile_mod=&mod;
            r1_fmm(out,left,right,montgomery_leaf,leaf_width);tile_mod=nullptr;
        }else r1_fmm(out,left,right,mul,leaf_width);
        const double dt = elapsed(t0);
        meters.gemm+=dt; ++meters.calls;
        ++tl_hw.flint_gemm_calls; precision_event("PPMM_ORBIT");
        tl_hw.nominal_flint_mults += static_cast<U>(left->r) * static_cast<U>(left->c) * static_cast<U>(right->c);
        return dt;
    }
};

struct FlintMatrix {
    const Flint& f;
    nmod_mat_t a{};
    FlintMatrix(const Flint& flint, std::size_t r, std::size_t c, U q) : f(flint) {
        f.init(a, static_cast<int64_t>(r), static_cast<int64_t>(c), q);
        require(a->r == static_cast<int64_t>(r) && a->c == static_cast<int64_t>(c) &&
                a->stride == static_cast<int64_t>(c) && a->mod.n == q &&
                a->mod.norm == static_cast<U>(__builtin_clzll(q)), "FLINT runtime ABI layout");
    }
    ~FlintMatrix() { f.clear(a); }
    FlintMatrix(const FlintMatrix&) = delete;
    FlintMatrix& operator=(const FlintMatrix&) = delete;
    U& at(std::size_t i, std::size_t j) { return a->entries[i * static_cast<std::size_t>(a->stride) + j]; }
    U at(std::size_t i, std::size_t j) const { return a->entries[i * static_cast<std::size_t>(a->stride) + j]; }
    void zero() { std::fill(a->entries, a->entries + a->r * a->stride, 0); }
};

struct FlintWindow {
    const Flint& f;
    nmod_mat_t a{};
    FlintWindow(const Flint& flint, const nmod_mat_t parent, std::size_t r1, std::size_t c1, std::size_t r2, std::size_t c2) : f(flint) {
        f.win_init(a, parent, static_cast<int64_t>(r1), static_cast<int64_t>(c1), static_cast<int64_t>(r2), static_cast<int64_t>(c2));
    }
    ~FlintWindow() { f.win_clear(a); }
    FlintWindow(const FlintWindow&) = delete;
    FlintWindow& operator=(const FlintWindow&) = delete;
};

struct FlintScratch {
    FlintMatrix a, b, c;
    FlintScratch(const Flint& f, std::size_t r, std::size_t k, std::size_t cols, U q)
        : a(f, r, k, q), b(f, k, cols, q), c(f, r, cols, q) {
        a.zero();
        b.zero();
    }
    double run() { return a.f.gemm(c.a, a.a, b.a); }
};

void flint_selftest(const Flint& f) {
    for (unsigned bits : {28U, 60U}) {
        std::set<U> used;
        const U q = pick_primes_below(bits, 8192, 1, used)[0];
        const Mont m(q);
        Rng rng{bits};
        // Dense + strided window GEMM oracle
        FlintMatrix A(f, 8, 12, q), B(f, 12, 20, q), C(f, 4, 10, q);
        for (std::size_t i = 0; i < 8; ++i) {
            for (std::size_t k = 0; k < 12; ++k) { A.at(i, k) = m.in(rng.uniform(q)); }
        }
        for (std::size_t k = 0; k < 12; ++k) {
            for (std::size_t j = 0; j < 20; ++j) { B.at(k, j) = rng.uniform(q); }
        }
        // Strided window: A[2..6, 3..10] (4x7) * B[3..10, 4..14] (7x10)
        FlintWindow Aw(f, A.a, 2, 3, 6, 10);
        FlintWindow Bw(f, B.a, 3, 4, 10, 14);
        require(Bw.a->stride == 20 && Bw.a->c == 10, "FLINT window stride contract");
        f.gemm(C.a, Aw.a, Bw.a);
        for (std::size_t i = 0; i < 4; ++i) {
            for (std::size_t j = 0; j < 10; ++j) {
                U expect = 0;
                for (std::size_t k = 0; k < 7; ++k) {
                    expect = m.add(expect, mulmod(m.out(A.at(2 + i, 3 + k)), B.at(3 + k, 4 + j), q));
                }
                require(C.at(i, j) == m.in(expect), "FLINT strided window Montgomery GEMM oracle");
            }
        }
    }
    tl_hw = {};
}

inline void lift2(const U* __restrict x,U from,const Mont& m,U* __restrict out,size_t n) {
    const U h=from>>1, p=m.q;
    if(from<=p){
        const U delta=p-from;
        for(size_t j=0;j<n;++j)out[j]=x[j]+(x[j]>h?delta:0);
    }else{
        const U k=m.barrett(from);
        for(size_t j=0;j<n;++j){
            const U z=x[j],r=m.barrett(z), g=k & (U(0)-U(z>h));
            out[j]=r-g+(p & (U(0)-U(r<g)));
        }
    }
}
inline void lift_centered_mod(const U* __restrict src, U src_q, const Mont& dst_m, U* __restrict dst, std::size_t n) {
    const U half = src_q >> 1U;
    const U dq = dst_m.q;
    if (src_q <= dq) {
        const U shift = dq - src_q;
        for (std::size_t j = 0; j < n; ++j) {
            const U x = src[j];
            dst[j] = x <= half ? x : x + shift;
        }
    } else {
        for (std::size_t j = 0; j < n; ++j) {
            const U x = src[j];
            if (x <= half) { dst[j] = dst_m.barrett(x); }
            else { const U r = dst_m.barrett(src_q - x); dst[j] = r == 0 ? 0 : dq - r; }
        }
    }
}

struct Evaluator {
    const Context& c;
    const Keys& keys;
    Poly moddown(const Poly& x, std::size_t ell) const {
        const U p = c.nt[c.L].m.q;
        const Vec aux = c.nt[c.L].inv(x.v[ell]);
        if(lazy_keys) {
            Poly out(ell,c.n);
            for(size_t l=0;l<ell;++l){
                const auto& nt=c.nt[l]; const auto& m=nt.m;
                auto& z=out.v[l];
                lift2(aux.data(),p,m,z.data(),c.n); nt.raw_forward(z);
                const U w=c.inv_p_mont[l], ws=U((Wide(w)<<64)/m.q);
                for(size_t j=0;j<c.n;++j) {
                    const U a=z[j]; U t=a*w-U((Wide(a)*ws)>>64)*m.q;
                    if(t>=m.q)t-=m.q;
                    z[j]=m.sub(x.v[l][j],t);
                }
            }
            return out;
        }
        Poly out(ell, c.n);
        Vec lifted(c.n);
        for (std::size_t l = 0; l < ell; ++l) {
            const auto& nt = c.nt[l];
            const auto& m = nt.m;
            lift_centered_mod(aux.data(), p, m, lifted.data(), c.n);
            nt.forward(lifted);
            const U ip = c.inv_p_mont[l];
            const U* __restrict xv = x.v[l].data();
            const U* __restrict lv = lifted.data();
            U* __restrict ov = out.v[l].data();
            for (std::size_t j = 0; j < c.n; ++j) { ov[j] = m.mul(m.sub(xv[j], lv[j]), ip); }
        }
        return out;
    }
    Ct ks(const Poly& a, const Key& key) const {
        FmmSpan span(meters.ks);
        bool found = false;
        for (const auto& kv : keys.autos) if (&kv.second == &key) {
            precision_event("GaloisKeyRequest", kv.first, a.v.size()); found = true; break;
        }
        if (!found) for (const auto& kv : keys.products) if (&kv.second == &key) {
            precision_event(kv.first == 1 ? "RelinKeyRequest" : "ProductKeyRequest", kv.first, a.v.size()); found = true; break;
        }
        require(found, "audit: KS key not in resident key maps");
        precision_event("KS.begin", 0, a.v.size());
        const auto old = tl_hw;
        const std::size_t ell = a.v.size();
        require(ell >= 2 && ell <= c.L && key.digits.size() == c.L, "KS level/digit contract");
        Ct acc{Poly(ell + 1, c.n), Poly(ell + 1, c.n)};
        Vec lift(c.n);
        for (std::size_t digit = 0; digit < ell; ++digit) {
            const U qd = c.nt[digit].m.q;
            const Vec coeff = c.nt[digit].inv(a.v[digit]);
            for (std::size_t l = 0; l <= ell; ++l) {
                const std::size_t kl = l == ell ? c.L : l;
                const auto& nt = c.nt[kl];
                const auto& m = nt.m;
                const U* __restrict lp = nullptr;
                if (l == digit) { lp = a.v[digit].data(); }
                else {
                    lift_centered_mod(coeff.data(), qd, m, lift.data(), c.n);
                    nt.forward(lift);
                    lp = lift.data();
                }
                const U* __restrict kb = key.digits[digit].b.v[kl].data();
                const U* __restrict ka = key.digits[digit].a.v[kl].data();
                U* __restrict ab = acc.b.v[l].data();
                U* __restrict aa = acc.a.v[l].data();
                for (std::size_t j = 0; j < c.n; ++j) {
                    const U lv = lp[j];
                    ab[j] = m.add(ab[j], m.mul(lv, kb[j]));
                    aa[j] = m.add(aa[j], m.mul(lv, ka[j]));
                }
            }
        }
        Ct out{moddown(acc.b, ell), moddown(acc.a, ell)};
        ++tl_hw.ks_count; precision_event("KS.end", 0, ell);
        require(tl_hw.intt_calls - old.intt_calls == ell + 2 &&
                tl_hw.ntt_calls - old.ntt_calls == ell * ell + 2 * ell, "KS transform counter contract");
        return out;
    }
    Ct untwist(const Ct& x, U g) const {
        precision_event("Untwist", g, x.b.v.size());
        if (g == 1) { return x; }
        const auto it = keys.autos.find(g);
        require(it != keys.autos.end(), "missing automorphism key");
        Ct out = ks(x.a, it->second);
        add_into(c, out.b, x.b);
        out.scale = x.scale;
        return out;
    }
    Ct relin(const Ct& b, const Ct& a) const {
        precision_event("Relinearize", 1, a.b.v.size());
        require(b.scale == a.scale, "relin scale mismatch");
        Ct r = ks(a.a, keys.products.at(1));
        add_into(c, r.b, b.b);
        add_into(c, r.a, b.a);
        add_into(c, r.a, a.b);
        r.scale = b.scale;
        return r;
    }
};

Poly rescale_poly(const Context& c, const Poly& a) {
    require(a.v.size() >= 2, "cannot rescale last prime");
    const std::size_t last = a.v.size() - 1;
    const U p = c.nt[last].m.q;
    const Vec tail = c.nt[last].inv(a.v[last]);
    Poly r(last, c.n);
    Vec lift(c.n);
    for (std::size_t l = 0; l < last; ++l) {
        const auto& nt = c.nt[l];
        const auto& m = nt.m;
        const U iv = c.inv_q_mont[last][l];
        lift_centered_mod(tail.data(), p, m, lift.data(), c.n);
        nt.forward(lift);
        const U* __restrict av = a.v[l].data();
        const U* __restrict lv = lift.data();
        U* __restrict rv = r.v[l].data();
        for (std::size_t j = 0; j < c.n; ++j) { rv[j] = m.mul(m.sub(av[j], lv[j]), iv); }
    }
    return r;
}
Ct rescale(const Context& c, const Ct& a) {
        FmmSpan span(meters.rescale);
    precision_event("Rescale.begin", 0, a.b.v.size());
    const auto old = tl_hw;
    const std::size_t ell = a.b.v.size();
    Ct out{rescale_poly(c, a.b), rescale_poly(c, a.a), a.scale / static_cast<Real>(c.nt[ell - 1].m.q)};
    ++tl_hw.rescale_count; precision_event("Rescale.end", 0, ell);
    require(tl_hw.intt_calls - old.intt_calls == 2 &&
            tl_hw.ntt_calls - old.ntt_calls == 2 * (ell - 1), "Rescale transform counter contract");
    return out;
}
void scalar_multiply(const Context& c, Poly& x, const std::function<U(U)>& value) {
    for (std::size_t l = 0; l < x.v.size(); ++l) {
        const auto& m = c.nt[l].m;
        const U z = m.in(value(m.q));
        for (U& v : x.v[l]) { v = m.mul(v, z); }
    }
}


// Read-only public constants, allocated afresh in each timed repetition.
struct ClientTables {
    std::size_t n;
    Real scale;
    std::vector<Complex> enc,dec,fw,bw;
    ClientTables(std::size_t n_,Real scale_): n(n_),scale(scale_),enc(n),dec(n),fw(n),bw(n) {
        for(std::size_t j=0;j<n;++j) {
            enc[j]=std::polar(scale,-pi*static_cast<Real>(j)/static_cast<Real>(n));
            dec[j]=std::polar(1.0L,pi*static_cast<Real>(j)/static_cast<Real>(n));
        }
        for(bool inverse:{false,true}){
            auto& tab=inverse?bw:fw;
            for(std::size_t len=2;len<=n;len*=2){
                const Real angle=(inverse?-2:2)*pi/static_cast<Real>(len);
                const auto step=std::polar(1.0L,angle);
                Complex z=1;
                for(std::size_t j=0;j<len/2;++j){tab[len/2+j]=z;z*=step;}
            }
        }
    }
};
inline thread_local const ClientTables* client_tables=nullptr;
inline thread_local double* client_fft_seconds=nullptr;
void fft(std::vector<Complex>& x, bool inverse) {
    const auto fft_start=Clock::now();
    const std::size_t n = x.size();
    require(power2(n), "FFT size");
    for (std::size_t i = 1, j = 0; i < n; ++i) {
        std::size_t b = n / 2;
        for (; (j & b) != 0; b /= 2) { j ^= b; }
        j ^= b;
        if (i < j) { std::swap(x[i], x[j]); }
    }
    if(client_tables) {
        require(client_tables->n==n,"public plan length");
        const auto& tab=inverse?client_tables->bw:client_tables->fw;
        for(std::size_t len=2; len<=n;len*=2) {
            for(std::size_t i=0;i<n;i+=len)for(std::size_t j=0;j<len/2;++j) {
                const Complex a=x[i+j],b=tab[len/2+j]*x[i+j+len/2];
                x[i+j]=a+b;
                x[i+j+len/2]=a-b;
            }
        }
    } else for (std::size_t len = 2; len <= n; len *= 2) {
        const Real angle = (inverse ? -2 : 2) * pi / static_cast<Real>(len);
        const Complex step = std::polar(1.0L, angle);
        for (std::size_t i = 0; i < n; i += len) {
            Complex w = 1;
            for (std::size_t j = 0; j < len / 2; ++j) {
                const Complex a = x[i + j], b = w * x[i + j + len / 2];
                x[i + j] = a + b;
                x[i + j + len / 2] = a - b;
                w *= step;
            }
        }
    }
    if (inverse) { for (auto& v : x) { v /= static_cast<Real>(n); } }
    if(client_fft_seconds)*client_fft_seconds+=elapsed(fft_start);
}
std::vector<S> client_encode_coefficients(std::size_t n, const std::vector<Complex>& slots, Real scale) {
    ExtraTimer elapsed_encode(extra.encode_coeff);
    require(slots.size() == n / 2 && scale > 0, "encoding shape/scale");
    std::vector<Complex> x(n);
    U g = 1;
    for (std::size_t j = 0; j < n / 2; ++j) {
        x[static_cast<std::size_t>((g - 1) / 2)] = slots[j];
        x[static_cast<std::size_t>((2 * n - g - 1) / 2)] = std::conj(slots[j]);
        g = (g * 5) % (2 * n);
    }
    if(client_tables)require(scale==client_tables->scale,"public plan scale");
    fft(x, true);
    std::vector<S> coeff(n);
    for (std::size_t j = 0; j < n; ++j) {
        const Complex a = x[j] * (client_tables?client_tables->enc[j]:std::polar(scale, -pi * static_cast<Real>(j) / static_cast<Real>(n)));
        require(std::isfinite(a.real()) && std::abs(a.real()) < std::ldexp(1.0L, 62), "encoding coeff range");
        require(std::abs(a.imag()) < 1e-7L * std::max(1.0L, std::abs(a.real())) + 1.0L, "nonreal CKKS coeff");
        coeff[j] = static_cast<S>(std::llround(a.real()));
    }
    return coeff;
}
Poly client_encode(const Context& c, const std::vector<Complex>& slots, Real scale) {
    return coefficients(c,client_encode_coefficients(c.n,slots,scale),c.L);
}
std::vector<Complex> client_decode(const Context& c, const Poly& a, Real scale) {
    Vec qs;
    std::vector<Vec> coeff;
    for (std::size_t l = 0; l < a.v.size(); ++l) {
        qs.push_back(c.nt[l].m.q);
        coeff.push_back(c.nt[l].inv(a.v[l]));
    }
    const Crt crt(qs);
    Vec residues(qs.size());
    std::vector<Complex> x(c.n);
    for (std::size_t j = 0; j < c.n; ++j) {
        for (std::size_t l = 0; l < qs.size(); ++l) { residues[l] = coeff[l][j]; }
        x[j] = (crt.centered(residues) / scale) * (client_tables?client_tables->dec[j]:std::polar(1.0L, pi * static_cast<Real>(j) / static_cast<Real>(c.n)));
    }
    fft(x, false);
    std::vector<Complex> slots(c.n / 2);
    U g = 1;
    for (std::size_t j = 0; j < c.n / 2; ++j) {
        slots[j] = x[static_cast<std::size_t>((g - 1) / 2)];
        g = (g * 5) % (2 * c.n);
    }
    return slots;
}

struct Shape {
    std::size_t N, d, fold, batch, cols, D, C, c2, b, B0;
    std::vector<std::vector<std::size_t>> orbit_idx;
    Shape(std::size_t n, std::size_t dim, std::size_t h, std::size_t batches, std::size_t columns)
        : N(n), d(dim), fold(h), batch(batches), cols(columns), D(0), C(0), c2(0), b(0), B0(0) {
        require(power2(d) && power2(h) && h <= d && power2(cols) && cols <= d && batch > 0, "invalid matrix dims");
        require((N / 2) % d == 0, "d does not divide n");
        D = d / h; c2 = std::min(h, cols); C = cols / c2; b = N / 2 / d;
        require(D % C == 0 && b % (h * c2) == 0, "invalid subfield/capacity");
        B0 = b / (h * c2);
        require(batch <= B0, "infeasible batch/fold capacity");
        const U tg = powmod(5, b, 2 * N);
        std::vector<bool> seen(N, false);
        for (std::size_t start = 0; start < N; ++start) {
            if (seen[start]) { continue; }
            std::vector<std::size_t> orbit;
            std::size_t j = start;
            do {
                require(!seen[j], "overlapping orbits");
                seen[j] = true;
                orbit.push_back(bitrev(j, log2_exact(N)));
                j = static_cast<std::size_t>(((2 * j + 1) * tg) % (2 * N) - 1) / 2;
            } while (j != start);
            require(orbit.size() == d, "orbit length");
            orbit_idx.push_back(std::move(orbit));
        }
    }
    U tau(const Context& c, S k) const { return sigma(c, static_cast<S>(b) * k); }
};

struct Matrix {
    std::size_t batches, rows, cols;
    std::vector<Real> x;
    Matrix(std::size_t bs, std::size_t r, std::size_t cl) : batches(bs), rows(r), cols(cl), x(bs * r * cl, 0) {}
    Real& at(std::size_t bs, std::size_t r, std::size_t cl) { return x[(bs * rows + r) * cols + cl]; }
    Real at(std::size_t bs, std::size_t r, std::size_t cl) const { return x[(bs * rows + r) * cols + cl]; }
};
Matrix input_matrix(std::size_t bs, std::size_t r, std::size_t cl, U seed) {
    Matrix a(bs, r, cl);
    Rng rng{seed};
    for (Real& x : a.x) { x = static_cast<S>(rng.uniform(9)) - 4; }
    return a;
}
Matrix noisy_matrix(std::size_t bs, std::size_t rows, std::size_t cols, U seed) {
    Matrix a = input_matrix(bs, rows, cols, seed);
    for (Real& x : a.x) { x /= 8; }
    return a;
}
Real max_abs(const Matrix& a) {
    Real result = 0;
    for (Real x : a.x) { result = std::max(result, std::abs(x)); }
    return result;
}
Matrix reference_product(const Matrix& a, const Matrix& b) {
    require(a.cols == b.rows && a.batches == b.batches, "reference dimensions");
    Matrix r(a.batches, a.rows, b.cols);
    for (std::size_t bs = 0; bs < a.batches; ++bs) {
        for (std::size_t i = 0; i < a.rows; ++i) {
            for (std::size_t k = 0; k < a.cols; ++k) {
                for (std::size_t j = 0; j < b.cols; ++j) {
                    r.at(bs, i, j) += a.at(bs, i, k) * b.at(bs, k, j);
                }
            }
        }
    }
    return r;
}

enum class Role { Left, Right, Output };
std::size_t component_count(const Shape& sh, Role role) { return role == Role::Left ? sh.D : sh.C; }
std::vector<Complex> packed_slots(const Shape& sh, const Matrix& a, Role role, std::size_t k) {
    std::vector<Complex> v(sh.N / 2);
    U g = 1;
    const U tg = powmod(5, sh.b * k, 2 * sh.N);
    for (std::size_t j = 0; j < sh.N / 2; ++j, g = (g * 5) % (2 * sh.N)) {
        const std::size_t ell = j % sh.B0;
        if (ell >= sh.batch) { continue; }
        const std::size_t I = (j / sh.b) % sh.D, J = (I + k) % (role == Role::Left ? sh.D : sh.C);
        const Complex root = std::polar(1.0L, pi * static_cast<Real>(g) / static_cast<Real>(sh.N));
        const Complex z = std::polar(1.0L, pi * static_cast<Real>((g * sh.d) % (2 * sh.N)) / static_cast<Real>(sh.N));
        const Complex u = std::polar(1.0L, pi * static_cast<Real>((g * tg) % (2 * sh.N)) / static_cast<Real>(sh.N));
        const std::size_t nc = role == Role::Left ? sh.fold : sh.c2;
        for (std::size_t r = 0; r < sh.fold; ++r) {
            for (std::size_t t = 0; t < nc; ++t) {
                Complex basis;
                if (role == Role::Left) { basis = std::pow(z, static_cast<int>(r)) * std::pow(u, static_cast<int>(t)); }
                else if (role == Role::Right) { basis = std::pow(root, -static_cast<int>(r)) * std::pow(z, static_cast<int>(sh.fold * t)); }
                else { basis = std::pow(z, static_cast<int>(r + sh.fold * t)); }
                const Real denom = role == Role::Right ? static_cast<Real>(sh.fold) : 1.0L;
                v[j] += static_cast<Real>(a.at(ell, I * sh.fold + r, J * nc + t)) / denom * basis;
            }
        }
    }
    return v;
}
Poly exact_pack(const Context& c, const Shape& sh, const Matrix& a, Role role, std::size_t k) {
    Poly p = zero(c);
    const U tg = powmod(5, sh.b * k, 2 * sh.N);
    for (std::size_t l = 0; l < c.L; ++l) {
        const auto& nt = c.nt[l];
        const U q = nt.m.q, ih = powmod(sh.fold, q - 2, q);
        U g = 1;
        for (std::size_t j = 0; j < sh.N / 2; ++j, g = (g * 5) % (2 * sh.N)) {
            const std::size_t ell = j % sh.B0;
            if (ell >= sh.batch) { continue; }
            const std::size_t I = (j / sh.b) % sh.D, J = (I + k) % (role == Role::Left ? sh.D : sh.C);
            for (unsigned sign = 0; sign < 2; ++sign) {
                const U exponent = sign == 0 ? g : 2 * sh.N - g;
                const U root = powmod(nt.psi, exponent, q), z = powmod(root, sh.d, q), u = powmod(root, tg, q);
                U sum = 0;
                const std::size_t nc = role == Role::Left ? sh.fold : sh.c2;
                for (std::size_t r = 0; r < sh.fold; ++r) {
                    for (std::size_t t = 0; t < nc; ++t) {
                        U basis = 0;
                        if (role == Role::Left) { basis = mulmod(powmod(z, r, q), powmod(u, t, q), q); }
                        else if (role == Role::Right) { basis = mulmod(mulmod(powmod(root, r == 0 ? 0 : 2 * sh.N - r, q), powmod(z, sh.fold * t, q), q), ih, q); }
                        else { basis = powmod(z, r + sh.fold * t, q); }
                        sum = nt.m.add(sum, mulmod(signed_mod(static_cast<S>(a.at(ell, I * sh.fold + r, J * nc + t)), q), basis, q));
                    }
                }
                p.v[l][nt.br[static_cast<std::size_t>((exponent - 1) / 2)]] = nt.m.in(sum);
            }
        }
    }
    return p;
}
Real matrix_error(const Context& c, const Shape& sh, const Secret& sk, const std::vector<Ct>& out, Real scale, const Matrix& expected) {
    Real maxerr = 0;
    for (std::size_t k = 0; k < sh.C; ++k) {
        const auto slots = client_decode(c, client_decrypt(c, sk, out[k]), scale);
        for (std::size_t I = 0; I < sh.D; ++I) {
            for (std::size_t ell = 0; ell < sh.batch; ++ell) {
                const std::size_t J = (I + k) % sh.C;
                for (std::size_t a = 0; a < sh.fold; ++a) {
                    for (std::size_t e = 0; e < sh.c2; ++e) {
                        Complex sum = 0;
                        const std::size_t M = sh.fold * sh.c2;
                        for (std::size_t t = 0; t < M; ++t) {
                            const std::size_t j = I * sh.b + ell + t * sh.B0;
                            const U g = powmod(5, j, 2 * sh.N);
                            const U exponent = (g * sh.d * (a + sh.fold * e)) % (2 * sh.N);
                            sum += slots[j] * std::polar(1.0L, -pi * static_cast<Real>(exponent) / static_cast<Real>(sh.N));
                        }
                        sum /= static_cast<Real>(M);
                        const Real target = static_cast<Real>(expected.at(ell, I * sh.fold + a, J * sh.c2 + e));
                        const Real err = std::abs(sum - Complex(target, 0));
                        require(std::isfinite(err), "nonfinite decrypted error");
                        maxerr = std::max(maxerr, err);
                    }
                }
            }
        }
    }
    return maxerr;
}

// PPMM Accumulator. When beta_merged=true (Candidate E slab_e), w[t].hi[0..1] are omitted (-25% RAM).
struct Branch { std::array<Poly, 4> lo, hi; };
using Products = std::vector<Branch>;
Products empty_products(const Context& c, const Shape& sh, std::size_t ell, bool beta_merged) {
    Products w(sh.D);
    for (std::size_t t = 0; t < sh.D; ++t) {
        for (auto& p : w[t].lo) { p = zero(c, ell); }
        if (sh.fold > 1 && t + 1 < sh.D) {
            for (std::size_t pq = (beta_merged ? 2 : 0); pq < 4; ++pq) { w[t].hi[pq] = zero(c, ell); }
        }
    }
    return w;
}
const Poly& part(const Ct& c, std::size_t p) { return p == 0 ? c.b : c.a; }
Poly& product_at(Products& w, const Shape& sh, std::size_t sum, std::size_t pq) {
    if (sh.fold == 1) { return w[sum & (sh.D - 1)].lo[pq]; }
    require(sum < 2 * sh.D - 1, "PPMM output outside noncyclic support");
    return sum < sh.D ? w[sum].lo[pq] : w[sum - sh.D].hi[pq];
}

// Unified parallel-ready PPMM supporting: direct, staircase (v3), stair_d (Cand D), slab_b (Cand B), slab_e (Cand E).
Products ppmm_parallel(const Flint& flint, const Context& c, const Shape& sh,
                       const std::vector<Ct>& a, const std::vector<Ct>& b,
                       const std::string& kernel, std::size_t slab_m, int threads,
                       Counters& total_hw, PhaseTimings& pt) {
    require(a.size() == sh.D && b.size() == sh.D && sh.C == sh.D, "square PPMM input shape");
    require(kernel == "direct" || kernel == "staircase" || kernel == "stair_d" ||
            kernel == "slab_b" || kernel == "slab_e", "unknown PPMM kernel");
    const bool beta_merged = (sh.fold > 1 && kernel == "slab_e");
    const std::size_t ell = a.at(0).b.v.size();
    const std::size_t m_param = std::min(slab_m, sh.D);
    require(m_param >= 1 && (sh.D % m_param == 0), "slab_m must divide d1");

    const auto wall0 = Clock::now();
    Products w = empty_products(c, sh, ell, beta_merged);
    const auto& oo = sh.orbit_idx;
    const std::size_t num_orbits = oo.size();
    const std::size_t total_tasks = ell * num_orbits;
    const std::size_t d_mask = sh.d - 1;
    const std::size_t D_mask = sh.D - 1;

    double sum_flint_cpu = 0.0, sum_pack_cpu = 0.0;
    Counters ppmm_hw;

#ifdef _OPENMP
#pragma omp parallel num_threads(threads) if(threads > 1)
#endif
    {
        tl_hw = {};
        double my_flint = 0.0, my_pack = 0.0;

        // Per-thread per-prime scratch cache (lazily allocated per prime l encountered by this thread)
        using Size = std::tuple<std::size_t, std::size_t, std::size_t>;
        std::vector<std::map<Size, std::unique_ptr<FlintScratch>>> scratch_by_l(ell);
        // For stair_d: per-prime master Q (w x 2H) and per-h left/out buffers
        std::vector<std::unique_ptr<FlintMatrix>> qmaster_by_l(ell);
        std::vector<std::unique_ptr<FlintMatrix>> a_main_by_l(ell), c_main_by_l(ell);
        std::vector<std::vector<std::unique_ptr<FlintMatrix>>> a_fringe_by_l(ell), c_fringe_by_l(ell);

        const auto ensure_scratch = [&](std::size_t l, std::size_t r, std::size_t k, std::size_t cols) -> FlintScratch& {
            auto& mp = scratch_by_l[l];
            const Size key{r, k, cols};
            auto it = mp.find(key);
            if (it == mp.end()) {
                it = mp.emplace(key, std::make_unique<FlintScratch>(flint, r, k, cols, c.nt[l].m.q)).first;
            }
            return *it->second;
        };

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (std::size_t task = 0; task < total_tasks; ++task) {
            const std::size_t l = task / num_orbits;
            const std::size_t o = task % num_orbits;
            const auto& orbit = oo[o];
            const auto& m = c.nt[l].m;
            const auto t_task0 = Clock::now();
            double task_flint = 0.0;

            if (kernel == "direct") {
                for (std::size_t qb = 0; qb < sh.fold; ++qb) {
                    for (std::size_t i = 0; i < sh.D; ++i) {
                        const std::size_t r = qb * sh.D + i, pos = orbit[r];
                        for (std::size_t side = 0; side < 2; ++side) {
                            const std::size_t begin = side == 0 ? i : 0, end = side == 0 ? sh.D : i;
                            for (std::size_t mid = begin; mid < end; ++mid) {
                                const std::size_t k = side == 0 ? mid - i : sh.D + mid - i;
                                const std::size_t midpos = orbit[(r + k) & d_mask];
                                for (std::size_t t = 0; t < sh.D; ++t) {
                                    for (std::size_t ap = 0; ap < 2; ++ap) {
                                        for (std::size_t bp = 0; bp < 2; ++bp) {
                                            Poly& dst = product_at(w, sh, k + t, 2 * ap + bp);
                                            dst.v[l][pos] = m.add(dst.v[l][pos], m.mul(part(a[k], ap).v[l][pos], part(b[t], bp).v[l][midpos]));
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            } else if (sh.fold == 1) {
                auto& temp = ensure_scratch(l, 2 * sh.D, sh.D, 2 * sh.D);
                U* left = temp.a.a->entries;
                U* right = temp.b.a->entries;
                for (std::size_t r = 0; r < sh.D; ++r) {
                    const std::size_t pos = orbit[r];
                    for (std::size_t s = 0; s < sh.D; ++s) {
                        const std::size_t k = (s + sh.D - r) & D_mask;
                        left[r * sh.D + s] = a[k].b.v[l][pos];
                        left[(sh.D + r) * sh.D + s] = a[k].a.v[l][pos];
                        right[r * (2 * sh.D) + s] = (mont_tile?b[k].b.v[l][read_column?orbit[s]:pos]:m.out(b[k].b.v[l][pos]));
                        right[r * (2 * sh.D) + sh.D + s] = (mont_tile?b[k].a.v[l][read_column?orbit[s]:pos]:m.out(b[k].a.v[l][pos]));
                    }
                }
                task_flint += temp.run();
                const U* out = temp.c.a->entries;
                for (std::size_t r = 0; r < sh.D; ++r) {
                    const std::size_t pos = orbit[r];
                    const U* row0 = out + r * (2 * sh.D);
                    const U* row1 = out + (sh.D + r) * (2 * sh.D);
                    for (std::size_t v = 0; v < sh.D; ++v) {
                        const std::size_t idx = (v + sh.D - r) & D_mask;
                        w[idx].lo[0].v[l][pos] = row0[v];
                        w[idx].lo[1].v[l][pos] = row0[sh.D + v];
                        w[idx].lo[2].v[l][pos] = row1[v];
                        w[idx].lo[3].v[l][pos] = row1[sh.D + v];
                    }
                }
            } else if (kernel == "slab_e") {
                // Candidate E: Pre-PPMM beta-merged Zero-Fringe m-Slab Pure-Dense PPMM.
                // P in F_q^{(d1 + H) x w}, Q in F_q^{w x 2H}, C in F_q^{(d1 + H) x 2H}.
                // Fixed zero patterns in P (bottom H x w) and Q (w x 2H) are zeroed ONCE on scratch init.
                const std::size_t w_slab = sh.D / m_param;
                const std::size_t H = sh.D + w_slab - 1;
                const std::size_t M_slabs = sh.fold * m_param;
                auto& temp = ensure_scratch(l, sh.D + H, w_slab, 2 * H);
                U* left = temp.a.a->entries;
                U* right = temp.b.a->entries;
                const std::size_t stride_q = 2 * H;

                for (std::size_t slab = 0; slab < M_slabs; ++slab) {
                    const std::size_t s0 = slab * w_slab;
                    for (std::size_t cs = 0; cs < w_slab; ++cs) {
                        const std::size_t j = s0 + cs;
                        const std::size_t mid = j & d_mask;
                        const std::size_t pos_mid = orbit[mid];
                        // Top d1 x w block (beta): 100% dense, zero padding, zero merge additions
                        for (std::size_t i = 0; i < sh.D; ++i) {
                            const std::size_t k = (j + sh.D - i) & D_mask;
                            const std::size_t r = (j + sh.d - k) & d_mask;
                            left[i * w_slab + cs] = a[k].b.v[l][orbit[r]];
                        }
                        // Bottom H x w block (alpha): exact raw support
                        for (std::size_t k = 0; k < sh.D; ++k) {
                            const std::size_t ia = (sh.D - 1) + cs - k;
                            const std::size_t r = (mid + sh.d - k) & d_mask;
                            left[(sh.D + ia) * w_slab + cs] = a[k].a.v[l][orbit[r]];
                        }
                        // Right Q: 1x m.out packing
                        U* qrow = right + cs * stride_q;
                        for (std::size_t u = 0; u < sh.D; ++u) {
                            const std::size_t col = cs + u;
                            qrow[col] = m.out(b[u].b.v[l][pos_mid]);
                            qrow[H + col] = m.out(b[u].a.v[l][pos_mid]);
                        }
                    }
                    task_flint += temp.run();
                    const U* out = temp.c.a->entries;
                    // Scatter merged beta directly into w[t].lo[0..1]
                    for (std::size_t i = 0; i < sh.D; ++i) {
                        const U* crow = out + i * stride_q;
                        for (std::size_t col = 0; col < H; ++col) {
                            const std::size_t dest_c = s0 + col;
                            const std::size_t t_idx = (dest_c + sh.D - i) & D_mask;
                            const std::size_t r_out = (dest_c + sh.d - t_idx) & d_mask;
                            const std::size_t pos = orbit[r_out];
                            U& dst0 = w[t_idx].lo[0].v[l][pos];
                            U& dst1 = w[t_idx].lo[1].v[l][pos];
                            dst0 = m.add(dst0, crow[col]);
                            dst1 = m.add(dst1, crow[H + col]);
                        }
                    }
                    // Scatter raw alpha into w[v].lo[2..3] and w[v-D].hi[2..3]
                    for (std::size_t ia = 0; ia < H; ++ia) {
                        const std::size_t r = (s0 + sh.d - (sh.D - 1) + ia) & d_mask;
                        const std::size_t pos = orbit[r];
                        const U* crow = out + (sh.D + ia) * stride_q;
                        const std::size_t c_lo = ia >= sh.D ? (ia - (sh.D - 1)) : 0;
                        const std::size_t c_hi = std::min(H - 1, ia + (sh.D - 1));
                        for (std::size_t col = c_lo; col <= c_hi; ++col) {
                            const std::size_t v = (sh.D - 1) + col - ia;
                            U& dst0 = (v < sh.D ? w[v].lo[2] : w[v - sh.D].hi[2]).v[l][pos];
                            U& dst1 = (v < sh.D ? w[v].lo[3] : w[v - sh.D].hi[3]).v[l][pos];
                            dst0 = m.add(dst0, crow[col]);
                            dst1 = m.add(dst1, crow[H + col]);
                        }
                    }
                }
            } else if (kernel == "slab_b") {
                // Candidate B: Raw Zero-Fringe m-Slab Pure-Dense PPMM.
                // P in F_q^{2H x w}, Q in F_q^{w x 2H}, C in F_q^{2H x 2H}.
                const std::size_t w_slab = sh.D / m_param;
                const std::size_t H = sh.D + w_slab - 1;
                const std::size_t M_slabs = sh.fold * m_param;
                auto& temp = ensure_scratch(l, 2 * H, w_slab, 2 * H);
                U* left = temp.a.a->entries;
                U* right = temp.b.a->entries;
                const std::size_t stride_q = 2 * H;

                for (std::size_t slab = 0; slab < M_slabs; ++slab) {
                    const std::size_t s0 = slab * w_slab;
                    for (std::size_t cs = 0; cs < w_slab; ++cs) {
                        const std::size_t mid = (s0 + cs) & d_mask;
                        const std::size_t pos_mid = orbit[mid];
                        for (std::size_t k = 0; k < sh.D; ++k) {
                            const std::size_t ia = (sh.D - 1) + cs - k;
                            const std::size_t r = (mid + sh.d - k) & d_mask;
                            const std::size_t pos_r = orbit[r];
                            left[ia * w_slab + cs] = a[k].b.v[l][pos_r];
                            left[(H + ia) * w_slab + cs] = a[k].a.v[l][pos_r];
                        }
                        U* qrow = right + cs * stride_q;
                        for (std::size_t u = 0; u < sh.D; ++u) {
                            const std::size_t col = cs + u;
                            qrow[col] = m.out(b[u].b.v[l][pos_mid]);
                            qrow[H + col] = m.out(b[u].a.v[l][pos_mid]);
                        }
                    }
                    task_flint += temp.run();
                    const U* out = temp.c.a->entries;
                    for (std::size_t ia = 0; ia < H; ++ia) {
                        const std::size_t r = (s0 + sh.d - (sh.D - 1) + ia) & d_mask;
                        const std::size_t pos = orbit[r];
                        const U* row0 = out + ia * stride_q;
                        const U* row1 = out + (H + ia) * stride_q;
                        const std::size_t c_lo = ia >= sh.D ? (ia - (sh.D - 1)) : 0;
                        const std::size_t c_hi = std::min(H - 1, ia + (sh.D - 1));
                        for (std::size_t col = c_lo; col <= c_hi; ++col) {
                            const std::size_t v = (sh.D - 1) + col - ia;
                            if (v < sh.D) {
                                w[v].lo[0].v[l][pos] = m.add(w[v].lo[0].v[l][pos], row0[col]);
                                w[v].lo[1].v[l][pos] = m.add(w[v].lo[1].v[l][pos], row0[H + col]);
                                w[v].lo[2].v[l][pos] = m.add(w[v].lo[2].v[l][pos], row1[col]);
                                w[v].lo[3].v[l][pos] = m.add(w[v].lo[3].v[l][pos], row1[H + col]);
                            } else {
                                const std::size_t vh = v - sh.D;
                                w[vh].hi[0].v[l][pos] = m.add(w[vh].hi[0].v[l][pos], row0[col]);
                                w[vh].hi[1].v[l][pos] = m.add(w[vh].hi[1].v[l][pos], row0[H + col]);
                                w[vh].hi[2].v[l][pos] = m.add(w[vh].hi[2].v[l][pos], row1[col]);
                                w[vh].hi[3].v[l][pos] = m.add(w[vh].hi[3].v[l][pos], row1[H + col]);
                            }
                        }
                    }
                }
            } else if (kernel == "stair_d") {
                // Candidate D: One-Time-Pack Interleaved-Column Strided-View Staircase.
                const std::size_t w_slab = sh.D / m_param;
                const std::size_t H = sh.D + w_slab - 1;
                const std::size_t R_main = sh.D - w_slab + 1;
                const std::size_t M_slabs = sh.fold * m_param;
                if (!qmaster_by_l[l]) {
                    qmaster_by_l[l] = std::make_unique<FlintMatrix>(flint, w_slab, 2 * H, m.q);
                    qmaster_by_l[l]->zero();
                    a_main_by_l[l] = std::make_unique<FlintMatrix>(flint, 2 * R_main, w_slab, m.q);
                    c_main_by_l[l] = std::make_unique<FlintMatrix>(flint, 2 * R_main, 2 * H, m.q);
                    a_fringe_by_l[l].resize(w_slab);
                    c_fringe_by_l[l].resize(w_slab);
                    for (std::size_t h = 1; h < w_slab; ++h) {
                        a_fringe_by_l[l][h] = std::make_unique<FlintMatrix>(flint, 2, h, m.q);
                        c_fringe_by_l[l][h] = std::make_unique<FlintMatrix>(flint, 2, 2 * (sh.D + h - 1), m.q);
                    }
                }
                auto& Qm = *qmaster_by_l[l];
                auto& Am = *a_main_by_l[l];
                auto& Cm = *c_main_by_l[l];
                U* q_ent = Qm.a->entries;
                const std::size_t q_stride = 2 * H;

                for (std::size_t slab = 0; slab < M_slabs; ++slab) {
                    const std::size_t s0 = slab * w_slab;
                    // Pack interleaved Q ONCE per slab (1x m.out!)
                    for (std::size_t cs = 0; cs < w_slab; ++cs) {
                        const std::size_t pos_mid = orbit[(s0 + cs) & d_mask];
                        U* qrow = q_ent + cs * q_stride;
                        for (std::size_t u = 0; u < sh.D; ++u) {
                            const std::size_t col = cs + u;
                            qrow[2 * col] = m.out(b[u].b.v[l][pos_mid]);
                            qrow[2 * col + 1] = m.out(b[u].a.v[l][pos_mid]);
                        }
                    }
                    // Main rectangle: rows s0 + w_slab - D .. s0
                    U* am_ent = Am.a->entries;
                    for (std::size_t rr = 0; rr < R_main; ++rr) {
                        const std::size_t row_idx = (s0 + w_slab + sh.d - sh.D + rr) & d_mask;
                        const std::size_t pos_r = orbit[row_idx];
                        for (std::size_t cs = 0; cs < w_slab; ++cs) {
                            const std::size_t k = sh.D - w_slab + cs - rr;
                            am_ent[rr * w_slab + cs] = a[k].b.v[l][pos_r];
                            am_ent[(R_main + rr) * w_slab + cs] = a[k].a.v[l][pos_r];
                        }
                    }
                    task_flint += flint.gemm(Cm.a, Am.a, Qm.a);
                    const U* cm_ent = Cm.a->entries;
                    for (std::size_t rr = 0; rr < R_main; ++rr) {
                        const std::size_t pos_r = orbit[(s0 + w_slab + sh.d - sh.D + rr) & d_mask];
                        const U* row0 = cm_ent + rr * q_stride;
                        const U* row1 = cm_ent + (R_main + rr) * q_stride;
                        for (std::size_t v = 0; v < H; ++v) {
                            const std::size_t diff = sh.D - w_slab + v - rr;
                            if (diff < sh.D) {
                                w[diff].lo[0].v[l][pos_r] = m.add(w[diff].lo[0].v[l][pos_r], row0[2 * v]);
                                w[diff].lo[1].v[l][pos_r] = m.add(w[diff].lo[1].v[l][pos_r], row0[2 * v + 1]);
                                w[diff].lo[2].v[l][pos_r] = m.add(w[diff].lo[2].v[l][pos_r], row1[2 * v]);
                                w[diff].lo[3].v[l][pos_r] = m.add(w[diff].lo[3].v[l][pos_r], row1[2 * v + 1]);
                            } else {
                                const std::size_t dh = diff - sh.D;
                                w[dh].hi[0].v[l][pos_r] = m.add(w[dh].hi[0].v[l][pos_r], row0[2 * v]);
                                w[dh].hi[1].v[l][pos_r] = m.add(w[dh].hi[1].v[l][pos_r], row0[2 * v + 1]);
                                w[dh].hi[2].v[l][pos_r] = m.add(w[dh].hi[2].v[l][pos_r], row1[2 * v]);
                                w[dh].hi[3].v[l][pos_r] = m.add(w[dh].hi[3].v[l][pos_r], row1[2 * v + 1]);
                            }
                        }
                    }
                    // Prefix & Suffix Fringes via zero-copy strided FLINT windows on Qm
                    for (std::size_t h = 1; h < w_slab; ++h) {
                        auto& Af = *a_fringe_by_l[l][h];
                        auto& Cf = *c_fringe_by_l[l][h];
                        const std::size_t colcnt = sh.D + h - 1;
                        // Prefix fringe: row = s0 + h - D, middle = [s0, s0 + h), cols = [0, 2*colcnt)
                        {
                            const std::size_t pos_r = orbit[(s0 + h + sh.d - sh.D) & d_mask];
                            U* af = Af.a->entries;
                            for (std::size_t cs = 0; cs < h; ++cs) {
                                const std::size_t k = sh.D - h + cs;
                                af[cs] = a[k].b.v[l][pos_r];
                                af[h + cs] = a[k].a.v[l][pos_r];
                            }
                            FlintWindow Qw(flint, Qm.a, 0, 0, h, 2 * colcnt);
                            task_flint += flint.gemm(Cf.a, Af.a, Qw.a);
                            const U* row0 = Cf.a->entries;
                            const U* row1 = row0 + 2 * colcnt;
                            for (std::size_t v = 0; v < colcnt; ++v) {
                                const std::size_t diff = sh.D - h + v;
                                if (diff < sh.D) {
                                    w[diff].lo[0].v[l][pos_r] = m.add(w[diff].lo[0].v[l][pos_r], row0[2 * v]);
                                    w[diff].lo[1].v[l][pos_r] = m.add(w[diff].lo[1].v[l][pos_r], row0[2 * v + 1]);
                                    w[diff].lo[2].v[l][pos_r] = m.add(w[diff].lo[2].v[l][pos_r], row1[2 * v]);
                                    w[diff].lo[3].v[l][pos_r] = m.add(w[diff].lo[3].v[l][pos_r], row1[2 * v + 1]);
                                } else {
                                    const std::size_t dh = diff - sh.D;
                                    w[dh].hi[0].v[l][pos_r] = m.add(w[dh].hi[0].v[l][pos_r], row0[2 * v]);
                                    w[dh].hi[1].v[l][pos_r] = m.add(w[dh].hi[1].v[l][pos_r], row0[2 * v + 1]);
                                    w[dh].hi[2].v[l][pos_r] = m.add(w[dh].hi[2].v[l][pos_r], row1[2 * v]);
                                    w[dh].hi[3].v[l][pos_r] = m.add(w[dh].hi[3].v[l][pos_r], row1[2 * v + 1]);
                                }
                            }
                        }
                        // Suffix fringe: row = s0 + w_slab - h, middle = [s0 + w_slab - h, s0 + w_slab), cols = [2*(w_slab-h), 2*H)
                        {
                            const std::size_t shift_s = w_slab - h;
                            const std::size_t pos_r = orbit[(s0 + shift_s) & d_mask];
                            U* af = Af.a->entries;
                            for (std::size_t cs = 0; cs < h; ++cs) {
                                af[cs] = a[cs].b.v[l][pos_r];
                                af[h + cs] = a[cs].a.v[l][pos_r];
                            }
                            FlintWindow Qw(flint, Qm.a, shift_s, 2 * shift_s, w_slab, 2 * H);
                            task_flint += flint.gemm(Cf.a, Af.a, Qw.a);
                            const U* row0 = Cf.a->entries;
                            const U* row1 = row0 + 2 * colcnt;
                            for (std::size_t v = 0; v < colcnt; ++v) {
                                const std::size_t diff = v;
                                if (diff < sh.D) {
                                    w[diff].lo[0].v[l][pos_r] = m.add(w[diff].lo[0].v[l][pos_r], row0[2 * v]);
                                    w[diff].lo[1].v[l][pos_r] = m.add(w[diff].lo[1].v[l][pos_r], row0[2 * v + 1]);
                                    w[diff].lo[2].v[l][pos_r] = m.add(w[diff].lo[2].v[l][pos_r], row1[2 * v]);
                                    w[diff].lo[3].v[l][pos_r] = m.add(w[diff].lo[3].v[l][pos_r], row1[2 * v + 1]);
                                } else {
                                    const std::size_t dh = diff - sh.D;
                                    w[dh].hi[0].v[l][pos_r] = m.add(w[dh].hi[0].v[l][pos_r], row0[2 * v]);
                                    w[dh].hi[1].v[l][pos_r] = m.add(w[dh].hi[1].v[l][pos_r], row0[2 * v + 1]);
                                    w[dh].hi[2].v[l][pos_r] = m.add(w[dh].hi[2].v[l][pos_r], row1[2 * v]);
                                    w[dh].hi[3].v[l][pos_r] = m.add(w[dh].hi[3].v[l][pos_r], row1[2 * v + 1]);
                                }
                            }
                        }
                    }
                }
            } else {
                // Original v3 staircase (retained for exact apple-to-apple regression reference).
                const std::size_t blocks = m_param;
                const S orbit_size = static_cast<S>(sh.d);
                const auto cyclic = [orbit_size](S x) { return static_cast<std::size_t>((x % orbit_size + orbit_size) % orbit_size); };
                const auto rectangle = [&](S row0, std::size_t rowcount, S middle0, std::size_t width) {
                    const std::size_t colcount = sh.D + width - 1;
                    auto& temp = ensure_scratch(l, 2 * rowcount, width, 2 * colcount);
                    U* left = temp.a.a->entries;
                    U* right = temp.b.a->entries;
                    temp.b.zero();
                    for (std::size_t r = 0; r < rowcount; ++r) {
                        for (std::size_t s = 0; s < width; ++s) {
                            const S row = row0 + static_cast<S>(r), mid = middle0 + static_cast<S>(s);
                            const auto k = static_cast<std::size_t>(mid - row);
                            for (std::size_t p = 0; p < 2; ++p) { left[(p * rowcount + r) * width + s] = part(a[k], p).v[l][orbit[cyclic(row)]]; }
                        }
                    }
                    for (std::size_t s = 0; s < width; ++s) {
                        for (std::size_t v = 0; v < colcount; ++v) {
                            if (v < s || v - s >= sh.D) { continue; }
                            for (std::size_t p = 0; p < 2; ++p) {
                                right[s * (2 * colcount) + p * colcount + v] = m.out(part(b[v - s], p).v[l][orbit[cyclic(middle0 + static_cast<S>(s))]]);
                            }
                        }
                    }
                    task_flint += temp.run();
                    const U* out = temp.c.a->entries;
                    for (std::size_t r = 0; r < rowcount; ++r) {
                        for (std::size_t v = 0; v < colcount; ++v) {
                            const S row = row0 + static_cast<S>(r);
                            const S diff = middle0 + static_cast<S>(v) - row;
                            for (std::size_t ap = 0; ap < 2; ++ap) {
                                for (std::size_t bp = 0; bp < 2; ++bp) {
                                    U& dst = product_at(w, sh, static_cast<std::size_t>(diff), 2 * ap + bp).v[l][orbit[cyclic(row)]];
                                    dst = m.add(dst, out[(ap * rowcount + r) * (2 * colcount) + bp * colcount + v]);
                                }
                            }
                        }
                    }
                };
                for (std::size_t qb = 0; qb < sh.fold; ++qb) {
                    std::size_t offset = 0;
                    for (std::size_t chunk = 0; chunk < blocks; ++chunk) {
                        const std::size_t width = sh.D / blocks + (chunk < sh.D % blocks ? 1 : 0);
                        const S s0 = static_cast<S>(qb * sh.D + offset), D = static_cast<S>(sh.D);
                        rectangle(s0 + static_cast<S>(width) - D, sh.D - width + 1, s0, width);
                        for (std::size_t r = 1; r < width; ++r) {
                            rectangle(s0 + static_cast<S>(r) - D, 1, s0, r);
                            rectangle(s0 + static_cast<S>(width - r), 1, s0 + static_cast<S>(width - r), r);
                        }
                        offset += width;
                    }
                }
            }

            const double task_total = elapsed(t_task0);
            my_flint += task_flint;
            my_pack += std::max(0.0, task_total - task_flint);
        }

#ifdef _OPENMP
#pragma omp critical
#endif
        {
            sum_flint_cpu += my_flint;
            sum_pack_cpu += my_pack;
            ppmm_hw.add(tl_hw);
        }
    }

    const double ppmm_wall = elapsed(wall0);
    const double cpu_sum = sum_flint_cpu + sum_pack_cpu;
    const double flint_wall = (threads == 1) ? std::min(ppmm_wall, sum_flint_cpu)
                                             : (cpu_sum > 0.0 ? ppmm_wall * (sum_flint_cpu / cpu_sum) : 0.0);
    pt.flint_gemm_s += flint_wall;
    pt.ppmm_pack_s += std::max(0.0, ppmm_wall - flint_wall);
    pt.flint_cpu_s += sum_flint_cpu;
    pt.pack_cpu_s += sum_pack_cpu;
    total_hw.add(ppmm_hw);
    return w;
}

// Fully parallel, cache-local, equal-footing square CCMM + Rescale for BOTH LHJ26 (d2=1) and Folded-CCMM (d2>=2).
std::vector<Ct> ccmm_and_rescale_parallel(const Flint& f, const Evaluator& ev, const Shape& sh,
                                          const std::vector<Ct>& a, const std::vector<Ct>& b,
                                          const std::string& kernel, std::size_t slab_m, bool prod,
                                          std::size_t lambda, bool do_rescale, int threads,
                                          Counters& total_hw, PhaseTimings& pt, bool native_twisted = false,
                                          std::vector<Ct>* audit_pre_rescale = nullptr) {
    const auto& c = ev.c;
    const Real scale = a.at(0).scale * b.at(0).scale;
    const U ks_before = total_hw.ks_count;
    const bool beta_merged = (sh.fold > 1 && kernel == "slab_e");
    if(audit_pre_rescale)audit_pre_rescale->resize(sh.D);

    // Stage 1: Cache-local parallel Twist right inputs (zero bulk raw_neg allocation!)
    std::vector<Ct> twisted(sh.D);
    twisted[0] = b[0];
    if (native_twisted) { twisted = b; }
    else {
        const auto wall0 = Clock::now();
        double sum_ks = 0.0, sum_raw = 0.0;
        Counters stage_hw;
#ifdef _OPENMP
#pragma omp parallel num_threads(threads) if(threads > 1)
#endif
        {
            tl_hw = {};
            double my_ks = 0.0, my_raw = 0.0;
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
            for (std::size_t k = 1; k < sh.D; ++k) {
                auto t0 = Clock::now();
                Ct tmp = raw(c, b[k], sh.tau(c, -static_cast<S>(k)));
                my_raw += elapsed(t0);
                t0 = Clock::now();
                tmp = ev.untwist(tmp, sh.tau(c, -static_cast<S>(k)));
                my_ks += elapsed(t0);
                t0 = Clock::now();
                twisted[k] = raw(c, tmp, sh.tau(c, static_cast<S>(k)));
                my_raw += elapsed(t0);
            }
#ifdef _OPENMP
#pragma omp critical
#endif
            { sum_ks += my_ks; sum_raw += my_raw; stage_hw.add(tl_hw); }
        }
        const double wall = elapsed(wall0);
        const double denom = sum_ks + sum_raw;
        if (denom > 0.0) {
            pt.ks_nontrace_s += wall * (sum_ks / denom);
            pt.other_s += wall * (sum_raw / denom);
        } else {
            pt.other_s += wall;
        }
        total_hw.add(stage_hw);
    }

    // Stage 2: Parallel PPMM
    Products w = ppmm_parallel(f, c, sh, a, twisted, kernel, slab_m, threads, total_hw, pt);
    // Release twisted immediately before post-PPMM outputs to keep Peak RSS minimal (matches v3!)
    { std::vector<Ct> drop; drop.swap(twisted); }

    // Stage 3: Fused cache-local parallel Untwist + Relin + InnerTrace + Rescale per t (zero extra bulk buffers!)
    std::vector<Ct> out(sh.D);
    {
        const auto wall0 = Clock::now();
        double sum_ks = 0.0, sum_tr_ks = 0.0, sum_tr_raw = 0.0, sum_resc = 0.0, sum_oth = 0.0;
        Counters stage_hw;
#ifdef _OPENMP
#pragma omp parallel num_threads(threads) if(threads > 1)
#endif
        {
            tl_hw = {};
            double my_ks = 0.0, my_tr_ks = 0.0, my_tr_raw = 0.0, my_resc = 0.0, my_oth = 0.0;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
            for (std::size_t t = 0; t < sh.D; ++t) {
                const bool wrap = sh.fold > 1 && t + 1 < sh.D;
                auto t0 = Clock::now();
                Ct beta{std::move(w[t].lo[0]), std::move(w[t].lo[1]), scale};
                if (wrap && !beta_merged) {
                    add_into(c, beta, raw(c, Ct{std::move(w[t].hi[0]), std::move(w[t].hi[1]), scale}, sh.tau(c, -static_cast<S>(sh.D))));
                }
                my_oth += elapsed(t0);

                t0 = Clock::now();
                beta = ev.untwist(beta, sh.tau(c, static_cast<S>(t)));
                if (prod) {
                    for (unsigned nu = 0; nu < (wrap ? 2U : 1U); ++nu) {
                        auto& z = nu == 0 ? w[t].lo : w[t].hi;
                        const U g = sh.tau(c, static_cast<S>(t + nu * sh.D));
                        add_into(c, beta.a, z[2]);
                        Ct r = ev.ks(z[3], ev.keys.products.at(g));
                        r.scale = scale;
                        add_into(c, beta, r);
                    }
                } else {
                    Ct alpha = ev.untwist(Ct{std::move(w[t].lo[2]), std::move(w[t].lo[3]), scale}, sh.tau(c, static_cast<S>(t)));
                    if (wrap) {
                        add_into(c, alpha, ev.untwist(Ct{std::move(w[t].hi[2]), std::move(w[t].hi[3]), scale}, sh.tau(c, static_cast<S>(t + sh.D))));
                    }
                    beta = ev.relin(beta, alpha);
                }
                my_ks += elapsed(t0);

                if (sh.fold > 1) {
                    for (std::size_t j = 1; j < sh.fold; j *= 2) {
                        const U g = sigma(c, static_cast<S>(c.n / 2 / sh.fold * j));
                        t0 = Clock::now();
                        Ct rbuf = raw(c, beta, g);
                        my_tr_raw += elapsed(t0);
                        t0 = Clock::now();
                        rbuf = ev.untwist(rbuf, g);
                        my_tr_ks += elapsed(t0);
                        t0 = Clock::now();
                        add_into(c, beta, rbuf);
                        my_tr_raw += elapsed(t0);
                    }
                }

                if (do_rescale) {
                    t0 = Clock::now();
                    beta.scale *= static_cast<Real>(lambda);
                    if(audit_pre_rescale)(*audit_pre_rescale)[t]=beta;
                    beta = rescale(c, beta);
                    my_resc += elapsed(t0);
                }
                out[t] = std::move(beta);
            }
#ifdef _OPENMP
#pragma omp critical
#endif
            {
                sum_ks += my_ks;
                sum_tr_ks += my_tr_ks;
                sum_tr_raw += my_tr_raw;
                sum_resc += my_resc;
                sum_oth += my_oth;
                stage_hw.add(tl_hw);
            }
        }
        const double wall = elapsed(wall0);
        const double denom = sum_ks + sum_tr_ks + sum_tr_raw + sum_resc + sum_oth;
        if (denom > 0.0) {
            pt.ks_nontrace_s += wall * (sum_ks / denom);
            pt.trace_ks_s += wall * (sum_tr_ks / denom);
            pt.trace_addraw_s += wall * (sum_tr_raw / denom);
            pt.rescale_s += wall * (sum_resc / denom);
            pt.other_s += wall * (sum_oth / denom);
        } else {
            pt.other_s += wall;
        }
        total_hw.add(stage_hw);
    }

    const U expected = sh.fold == 1 ? (prod ? 3 * sh.d - 2 : 4 * sh.d - 3)
                                    : sh.D * ((prod ? 4 : 5) + log2_exact(sh.fold)) - (prod ? 3 : 4);
    require(total_hw.ks_count - ks_before == expected - (native_twisted ? sh.D - 1 : 0),
            "square exact KS count (native ColRow twist accounted separately)");
    return out;
}

std::set<U> required_auto_keys(const Context& c, const Shape& sh) {
    std::set<U> exps;
    for (std::size_t j = 1; j < sh.D; ++j) { exps.insert(sh.tau(c, -static_cast<S>(j))); }
    for (std::size_t j = 1; j < (sh.fold == 1 ? sh.D : 2 * sh.D - 1); ++j) { exps.insert(sh.tau(c, static_cast<S>(j))); }
    for (std::size_t j = 1; j < sh.fold; j *= 2) { exps.insert(sigma(c, static_cast<S>(c.n / 2 / sh.fold * j))); }
    exps.erase(1);
    return exps;
}
KeyPlan square_keys(const Context& c, const Shape& sh, bool prod) {
    KeyPlan p;
    if (!prod) {
        p.autos = required_auto_keys(c, sh);
        p.products.insert(1);
    } else {
        for (std::size_t j = 1; j < sh.D; ++j) {
            p.autos.insert(sh.tau(c, -static_cast<S>(j)));
            p.autos.insert(sh.tau(c, static_cast<S>(j)));
        }
        for (std::size_t j = 0; j < (sh.fold == 1 ? sh.D : 2 * sh.D - 1); ++j) {
            p.products.insert(sh.tau(c, static_cast<S>(j)));
        }
        for (std::size_t j = 1; j < sh.fold; j *= 2) {
            p.autos.insert(sigma(c, static_cast<S>(c.n / 2 / sh.fold * j)));
        }
    }
    p.autos.erase(1);
    return p;
}
U resident_square_keys(const Shape& sh, bool prod) {
    if (sh.fold == 1) { return prod ? 2 * sh.d - 1 : sh.d; }
    const auto s2 = log2_exact(sh.fold);
    if (sh.D == 1) { return 1 + s2; }
    if (sh.fold == 2) { return prod ? 4 * sh.D - 2 : 2 * sh.D; }
    return (prod ? 4 : 3) * sh.D + s2 - 3;
}

std::vector<Ct> encrypt_matrix(const Context& c, const Shape& sh, const Secret& secret, const Matrix& a,
                               Role role, Real scale, bool exact, Rng& rng, std::size_t lambda = 1) {
    std::vector<Ct> out;
    const std::size_t count = component_count(sh, role);
    for (std::size_t k = 0; k < count; ++k) {
        Poly message;
        if (exact) { message = exact_pack(c, sh, a, role, k); }
        else {
            auto slots = packed_slots(sh, a, role, k);
            if (role == Role::Right) { for (Complex& z : slots) { z *= static_cast<Real>(lambda); } }
            message = client_encode(c, slots, scale);
        }
        if (exact && role == Role::Right && lambda != 1) {
            scalar_multiply(c, message, [lambda](U) { return static_cast<U>(lambda); });
        }
        Ct x = client_encrypt(c, secret, message, exact, rng);
        x.scale = exact ? 1 : scale;
        out.push_back(std::move(x));
    }
    return out;
}
void exact_matrix_check(const Context& c, const Shape& sh, const Secret& secret, const std::vector<Ct>& out,
                        const Matrix& expected, std::size_t lambda = 1) {
    require(out.size() == sh.C, "exact output shape");
    for (std::size_t k = 0; k < sh.C; ++k) {
        Poly want = exact_pack(c, sh, expected, Role::Output, k);
        want.v.resize(out[k].b.v.size());
        if (lambda != 1) { scalar_multiply(c, want, [lambda](U) { return static_cast<U>(lambda); }); }
        require(client_decrypt(c, secret, out[k]).v == want.v, "exact noiseless RNS mismatch");
    }
}
Poly reference_rescale(const Context& c, const Poly& p) {
    const std::size_t ell = p.v.size(), last = ell - 1;
    const U dropped = c.nt[last].m.q;
    const Vec tail = c.nt[last].inv(p.v[last]);
    Poly out(last, c.n);
    for (std::size_t l = 0; l < last; ++l) {
        const U q = c.nt[l].m.q, iv = powmod(dropped % q, q - 2, q);
        Vec v = c.nt[l].inv(p.v[l]);
        for (std::size_t j = 0; j < c.n; ++j) {
            const U r = tail[j] <= dropped / 2 ? tail[j] % q : signed_mod(-static_cast<S>(dropped - tail[j]), q);
            v[j] = mulmod(v[j] >= r ? v[j] - r : q - (r - v[j]), iv, q);
        }
        c.nt[l].forward(v);
        out.v[l] = std::move(v);
    }
    return out;
}
void exact_rescale_check(const Context& c, const std::vector<Ct>& out) {
    for (const Ct& x : out) {
        const auto y = rescale(c, x);
        require(y.b.v == reference_rescale(c, x.b).v && y.a.v == reference_rescale(c, x.a).v, "exact Rescale oracle");
    }
}

bool ct_vec_equal(const std::vector<Ct>& x, const std::vector<Ct>& y) {
    if (x.size() != y.size()) { return false; }
    for (std::size_t i = 0; i < x.size(); ++i) {
        if (x[i].b.v != y[i].b.v || x[i].a.v != y[i].a.v) { return false; }
    }
    return true;
}

void all_selftests(const Flint& f) {
    flint_selftest(f);
    // Bit-exact equivalence across ALL kernels (direct, staircase, stair_d, slab_b, slab_e),
    // BOTH standard & product keys, d2 in {1,2,4,8}, AND threads in {1,2,4,8}!
    const Context c(8192, {60, 40, 40}, 60);
    for (bool prod : {false, true}) {
        for (std::size_t fold : {std::size_t{1}, std::size_t{2}, std::size_t{4}, std::size_t{8}}) {
            const std::size_t d = 16;
            const Shape sh(8192, d, fold, 1, d);
            const auto kp = square_keys(c, sh, prod);
            require(kp.autos.size() + kp.products.size() == resident_square_keys(sh, prod), "resident key count");
            const auto sk = client_secret(c, 100 + fold + (prod ? 50 : 0));
            const auto keys = client_keys(c, sk, kp, true, 200 + fold);
            const Evaluator ev{c, keys};
            Rng rng{300 + fold};
            const auto ma = input_matrix(1, d, d, 400 + fold);
            const auto mb = input_matrix(1, d, d, 500 + fold);
            const auto target = reference_product(ma, mb);
            const auto ca = encrypt_matrix(c, sh, sk, ma, Role::Left, 1, true, rng);
            const auto cb = encrypt_matrix(c, sh, sk, mb, Role::Right, 1, true, rng);

            Counters hw_ref; PhaseTimings pt_ref;
            const auto ref = ccmm_and_rescale_parallel(f, ev, sh, ca, cb, "direct", 1, prod, 1, false, 1, hw_ref, pt_ref);
            exact_matrix_check(c, sh, sk, ref, target);
            exact_rescale_check(c, ref);

            const std::vector<std::pair<std::string, std::size_t>> configs =
                fold == 1 ? std::vector<std::pair<std::string, std::size_t>>{{"slab_e", 1}}
                          : std::vector<std::pair<std::string, std::size_t>>{
                                {"staircase", std::min<std::size_t>(4, sh.D)},
                                {"stair_d", std::min<std::size_t>(2, sh.D)},
                                {"slab_b", std::min<std::size_t>(2, sh.D)},
                                {"slab_e", std::min<std::size_t>(2, sh.D)},
                                {"slab_e", sh.D}
                            };
            for (const auto& cfg : configs) {
                for (int th : {1, 2, 4, 8}) {
                    Counters hw_k; PhaseTimings pt_k;
                    const auto got = ccmm_and_rescale_parallel(f, ev, sh, ca, cb, cfg.first, cfg.second, prod, 1, false, th, hw_k, pt_k);
                    require(ct_vec_equal(got, ref),
                            "BIT-EXACT MISMATCH kernel=" + cfg.first + " m=" + std::to_string(cfg.second) +
                            " fold=" + std::to_string(fold) + " prod=" + std::to_string(prod) + " T=" + std::to_string(th));
                }
            }
            // Also verify noisy multi-thread determinism & bit-exact equality between slab_e and staircase!
            if (fold >= 2 && !prod) {
                const auto sk_n = client_secret(c, 700 + fold);
                const auto keys_n = client_keys(c, sk_n, kp, false, 710 + fold);
                const Evaluator ev_n{c, keys_n};
                Rng rng_n{720 + fold};
                const Real sc = std::ldexp(1.0L, 40);
                const auto ma_n = noisy_matrix(1, d, d, 730 + fold);
                const auto mb_n = noisy_matrix(1, d, d, 740 + fold);
                const auto ca_n = encrypt_matrix(c, sh, sk_n, ma_n, Role::Left, sc, false, rng_n);
                const auto cb_n = encrypt_matrix(c, sh, sk_n, mb_n, Role::Right, sc, false, rng_n, fold);
                Counters hw1, hw2, hw3; PhaseTimings pt1, pt2, pt3;
                const auto o_st = ccmm_and_rescale_parallel(f, ev_n, sh, ca_n, cb_n, "staircase", std::min<std::size_t>(2, sh.D), false, fold, true, 1, hw1, pt1);
                const auto o_e1 = ccmm_and_rescale_parallel(f, ev_n, sh, ca_n, cb_n, "slab_e", std::min<std::size_t>(2, sh.D), false, fold, true, 1, hw2, pt2);
                const auto o_e4 = ccmm_and_rescale_parallel(f, ev_n, sh, ca_n, cb_n, "slab_e", std::min<std::size_t>(2, sh.D), false, fold, true, 4, hw3, pt3);
                require(ct_vec_equal(o_st, o_e1) && ct_vec_equal(o_e1, o_e4), "noisy bit-exact parity across kernels & threads");
            }
            std::cerr << "v4 selftest prod=" << prod << " d2=" << fold << " PASS (bit-exact across all kernels & T=1,2,4,8)\n";
        }
    }
}


} // namespace unified
