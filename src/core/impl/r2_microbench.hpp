#pragma once
#include "unified_decode.hpp"

namespace r2 {
namespace micro_detail {
using pj::J;
using Sink = void (*)(J);
inline constexpr U seed = UINT64_C(0x4d4943524f434b4b);

// A sample is one elapsed interval, normalized by the number of calls.
// Quartiles of five sorted observations are elements 1, 2, 3 (type 7).
inline void measure(Sink sink, const Context& c, const char* primitive,
                    const char* unit, size_t calls, const std::function<double(size_t)>& observe,
                    J row = J::obj(), const v5::ErrorStats* square = nullptr) {
    row["kind"] = J("microbench");
    row["primitive"] = J(primitive);
    row["unit"] = J(unit);
    row["N"] = v5::num(c.n);
    row["L"] = v5::num(c.L);
    row["seed"] = v5::num(seed);
    row["calls_per_sample"] = v5::num(calls);
    row["warmups_ms"] = J::arr();
    row["runs_ms"] = J::arr();
    std::array<double,5> runs{};
    for (size_t rep = 0; rep < 2 + runs.size(); ++rep) {
        const double ms = 1000 * observe(rep) / calls;
        require(std::isfinite(ms) && ms > 0, "invalid primitive timing");
        row[rep < 2 ? "warmups_ms" : "runs_ms"].a.push_back(v5::real(ms));
        if (rep >= 2) runs[rep - 2] = ms;
    }
    std::sort(runs.begin(), runs.end());
    row["min_ms"] = v5::real(runs[0]);
    row["median_ms"] = v5::real(runs[2]);
    row["max_ms"] = v5::real(runs[4]);
    row["iqr_ms"] = v5::real(runs[3] - runs[1]);
    if (square) {
        row["check"] = J("slotwise_square");
        row["max_abs_err"] = v5::real(square->maximum);
        row["gate_pass"] = J::boolean(square->maximum < 1e-6L);
    }
    sink(std::move(row));
    if (square) require(square->maximum < 1e-6L, "microbench square CKKS precision gate");
}

// One logical (2m,Km)*(Km,2m) product per orbit and prime. For m=1
// the backend returns the three coefficients of the Karatsuba product.
inline void orbit(Sink sink, const Context& c, const Flint& fl, size_t m, size_t K) {
    const U ops = m == 1 ? 3*K : (K/2)*F(2*m) + (K%2)*4*F(m);
    const size_t loops = std::max<size_t>(1, 65536 / ops);
    const size_t calls = loops * c.L;
    Rng rng{mix(seed ^ mix(m) ^ mix(1024 + K))};
    J meta = J::obj();
    meta["m"] = v5::num(m);
    meta["K"] = v5::num(K);
    meta["rows"] = meta["cols"] = v5::num(2*m);
    meta["inner"] = v5::num(K*m);
    meta["ppmm_ops"] = v5::num(ops);
    meta["kernel"] = J(m == 1 ? "karatsuba" : "r2_fmm");
    if (m == 1) {
        std::vector<std::array<Vec,4>> data(c.L);
        std::vector<std::array<U,3>> out(calls);
        for (size_t l = 0; l < c.L; ++l) {
            const auto& mod = c.nt[l].m;
            for (auto& v : data[l]) {
                v.resize(loops*K);
                for (U& x : v) x = mod.in(rng.uniform(mod.q));
            }
        }
        measure(sink, c, "ppmm", "orbit_limb", calls, [&](size_t rep) {
            const U before = r2_fmm_counts.multiplications;
            const auto start = Clock::now();
            for (size_t l = 0; l < c.L; ++l) {
                const auto& v = data[l];
                for (size_t i = 0; i < loops; ++i)
                    out[l*loops+i] = r2_karatsuba(&v[0][i*K], &v[1][i*K],
                                                  &v[2][i*K], &v[3][i*K], K, c.nt[l].m);
            }
            const double dt = elapsed(start);
            require(r2_fmm_counts.multiplications - before == ops*calls, "Karatsuba count");
            for (size_t l = 0; l < c.L; ++l) {
                const auto& mod = c.nt[l].m;
                const auto& v = data[l];
                const size_t i = rep % loops;
                std::array<U,3> ref{};
                for (size_t t = i*K; t < (i+1)*K; ++t)
                    for (size_t a = 0; a < 2; ++a)
                        for (size_t b = 0; b < 2; ++b)
                            ref[a+b] = mod.add(ref[a+b], mod.mul(v[a][t], v[b+2][t]));
                require(ref == out[l*loops+i], "Karatsuba calibration oracle");
            }
            return dt;
        }, meta);
        return;
    }

    std::vector<std::unique_ptr<FlintScratch>> matrices;
    for (size_t l = 0; l < c.L; ++l) {
        const auto& mod = c.nt[l].m;
        matrices.push_back(std::make_unique<FlintScratch>(fl, 2*m, K*m, 2*m, mod.q));
        auto& mm = *matrices.back();
        for (size_t i = 0; i < 2*m; ++i)
            for (size_t j = 0; j < K*m; ++j) {
                mm.a.at(i,j) = mod.in(rng.uniform(mod.q));
                mm.b.at(j,i) = mod.in(rng.uniform(mod.q));
            }
    }
    measure(sink, c, "ppmm", "orbit_limb", calls, [&](size_t rep) {
        const U before = r2_fmm_counts.multiplications;
        const auto start = Clock::now();
        for (const auto& mm : matrices)
            for (size_t i = 0; i < loops; ++i) mm->run();
        const double dt = elapsed(start);
        require(r2_fmm_counts.multiplications - before == ops*calls, "FMM calibration count");
        for (size_t l = 0; l < c.L; ++l) {
            const auto& mm = *matrices[l];
            const auto& mod = c.nt[l].m;
            const size_t i = (rep + l*m) % (2*m), j = (2*m - 1 - i);
            U ref = 0;
            for (size_t t = 0; t < K*m; ++t)
                ref = mod.add(ref, mod.mul(mm.a.at(i,t), mm.b.at(t,j)));
            require(mm.c.at(i,j) == ref, "FMM calibration dot product");
        }
        return dt;
    }, meta);
}

// Independent client and KS inputs. A slotwise ciphertext square connects
// the primitives for a precision check, with no matrix-product labels.
inline void primitives(Sink sink, const Context& c, const Flint& fl) {
    Client client(c, mix(seed + 1));
    ClientTableScope tables(client.tables);
    ClientFftScope fft(client.times.fft_s);
    const U g = sigma(c, 1);
    KeyPlan plan;
    plan.autos.insert(g);
    plan.products.insert(1);
    auto keys = client_keys(c, client.secret, plan, false, mix(seed + 2));
    reformat(c, keys);
    Engine engine(c, fl, keys);
    auto& ws = engine.workspace(c.L);
    const auto& perm = engine.perm(1);
    const auto& relin = keys.products.at(1);
    const auto& rot = keys.autos.at(g);
    Rng rng{mix(seed + 3)};
    std::vector<Complex> slots(c.n/2);
    for (auto& z : slots) z = {(rng.unit() - 0.5L)/8, (rng.unit() - 0.5L)/8};
    std::vector<S> encoded;
    Ct x;
    measure(sink, c, "encode", "slot_vector", 1, [&](size_t) {
        const auto start = Clock::now();
        encoded = client_encode_coefficients(c.n, slots, delta);
        return elapsed(start);
    });
    measure(sink, c, "encrypt", "ciphertext", 1, [&](size_t rep) {
        auto copy = encoded;
        const auto start = Clock::now();
        x = client.encrypt_coeffs(std::move(copy), mix(seed + 4 + rep));
        return elapsed(start);
    });
    Ct base{multiply(c, x.b, x.b), multiply(c, x.a, x.b), x.scale*x.scale};
    add_into(c, base.a, base.a);
    const Poly quadratic = multiply(c, x.a, x.a);
    measure(sink, c, "modup", "polynomial", 1, [&](size_t) {
        const auto start = Clock::now();
        ws.modup(quadratic);
        return elapsed(start);
    });
    measure(sink, c, "evkmac", "mac", 1, [&](size_t) {
        ws.clear(ws.B);
        ws.clear(ws.A);
        const auto start = Clock::now();
        ws.mac(ws.B, ws.A, relin, 1);
        return elapsed(start);
    });
    Poly down;
    measure(sink, c, "moddown", "separate_polynomial", 1, [&](size_t) {
        const auto start = Clock::now();
        down = ws.pmd(ws.A);
        return elapsed(start);
    });
    require(down.v.size() == c.L, "ModDown calibration level");
    Ct y;
    measure(sink, c, "c2", "ciphertext_including_two_fused_moddowns", 1, [&](size_t) {
        Ct tmp = base;
        Poly b = ws.B, a = ws.A;
        const auto start = Clock::now();
        y = s12_tail(c, std::move(tmp), b, a, ws.coeff);
        return elapsed(start);
    });
    require(y.b.v.size() == c.L-1 && y.a.v.size() == c.L-1, "C2 calibration level");
    // Cross-check the joint tail against the two separate pMDs and rescale.
    add_into(c, base.b, ws.pmd(ws.B));
    add_into(c, base.a, down);
    const auto separate = rescale(c, base);
    require(y.a.v == separate.a.v && y.b.v == separate.b.v && y.scale == separate.scale,
            "microbench fused and separate tails differ");
    Poly plain;
    J low = J::obj();
    low["active_limbs"] = v5::num(c.L-1);
    measure(sink, c, "decrypt", "ciphertext", 1, [&](size_t) {
        const auto start = Clock::now();
        plain = client_decrypt(c, client.secret, y);
        return elapsed(start);
    }, low);
    v5::ErrorStats err;
    measure(sink, c, "decode", "slot_vector", 1, [&](size_t) {
        Poly work=plain;
        const auto start = Clock::now();
        const auto decoded = decode_primitive(client, work, y.scale);
        const double dt = elapsed(start);
        require(decoded.size() == slots.size(), "microbench square slot count");
        for (size_t j = 0; j < slots.size(); ++j) err.add(decoded[j], slots[j]*slots[j]);
        return dt;
    }, low, &err);

    // Compare the two Galois-key kernels against individual Montgomery
    // products outside their timers. Each timed call starts at zero.
    auto check_mac = [&](const Poly& b, const Poly& a, const std::vector<Poly>& digits,
                         bool permuted) {
        for (size_t l = 0; l <= c.L; ++l) {
            const auto& mod = c.nt[l].m;
            for (size_t j = 0; j < c.n; ++j) {
                const size_t index = permuted ? perm.src[j] : j;
                U db = 0, da = 0;
                for (size_t d = 0; d < c.L; ++d) {
                    const U z = digits[d].v[l][index];
                    db = mod.add(db, mod.mul(z, rot.digits[d].b.v[l][j]));
                    da = mod.add(da, mod.mul(z, rot.digits[d].a.v[l][j]));
                }
                require(b.v[l][j] == db && a.v[l][j] == da, "microbench MAC parity");
            }
        }
    };
    measure(sink, c, "evkmac_perm", "mac", 1, [&](size_t) {
        ws.clear(ws.B);
        ws.clear(ws.A);
        const auto start = Clock::now();
        ws.mac(ws.B, ws.A, rot, g, &perm);
        return elapsed(start);
    });
    check_mac(ws.B, ws.A, ws.digits, true);
    ws.modup_second(x.a);
    measure(sink, c, "evkmac_pair", "two_macs_shared_key", 1, [&](size_t) {
        ws.clear(ws.B);
        ws.clear(ws.A);
        ws.clear(ws.Btmp);
        ws.clear(ws.Atmp);
        const auto start = Clock::now();
        ws.mac_pair(ws.B, ws.A, ws.Btmp, ws.Atmp, rot, g);
        return elapsed(start);
    });
    check_mac(ws.B, ws.A, ws.digits, false);
    check_mac(ws.Btmp, ws.Atmp, ws.digits2, false);
}
} // namespace micro_detail

inline void run_microbench(const Flint& fl, size_t N, micro_detail::Sink sink) {
    require(N == 8192 || N == 16384 || N == 32768, "unsupported microbench N");
    backend_mode();
    Context c(N, {60,40,40}, 60);
    micro_detail::primitives(sink, c, fl);
    std::set<std::pair<size_t,size_t>> shapes;
    for (size_t d : {64u, 128u, 256u}) {
        if ((d == 64 && N != 8192) || (d == 128 && N == 32768) ||
            (d == 256 && N != 32768)) continue;
        shapes.emplace(d, 1);
        for (size_t m = 1; m < d; m *= 2) {
            const size_t d2 = d/m;
            for (size_t k = 1; k <= d2 && d2*k <= N/d; ++k)
                shapes.emplace(m, (d2+k-1)/k);
        }
    }
    for (const auto& shape : shapes)
        micro_detail::orbit(sink, c, fl, shape.first, shape.second);
}
} // namespace r2
