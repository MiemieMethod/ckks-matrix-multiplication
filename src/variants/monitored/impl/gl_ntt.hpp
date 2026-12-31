#pragma once
// Include inside v5 after "using namespace unified". All vector entries are
// canonical Montgomery residues on both sides of every transform. I alone
// is public in ordinary (non-Montgomery) form.
struct GLNT {
    Mont m;
    U I;

    explicit GLNT(U p) : m(p), I(0) {
        require(p < (U(1) << 60) && (p-1) % (17*16384) == 0 && unified::prime(p),
                "GLNT: require a splitting prime below 2^60");
        U r = 0, eta = 0;
        for (U b = 2; r == 0 || eta == 0; ++b) {
            if (!r) {
                U x = powmod(b, (p-1)/1024, p);
                if (powmod(x, 512, p) == p-1) r = x;
            }
            if (!eta) {
                U x = powmod(b, (p-1)/17, p);
                if (x != 1) eta = x;
            }
        }
        I = powmod(r, 256, p);
        i_m = m.in(I);
        half_m = m.in((p+1)/2);
        half_over_i_m = m.mul(half_m, m.in(p-I));
        scale_m = m.in(powmod(plane, p-2, p));
        for (int j = 0; j < dim; ++j) {
            int k = 0;
            for (int bit = 0; bit < 8; ++bit) k = 2*k + ((j >> bit) & 1);
            rev[j] = k;
        }
        // First split by parity of k, then by the next bit, and so on.
        // At stage t, block b fixes k mod 2^t to reverse_t(b). Inside it
        // x^h takes two opposite values, h = 128/2^t. The lower branch
        // uses r^((1+4*reverse_t(b))*h). Sign 1 inverts the same roots.
        for (int t = 0; t < 8; ++t) {
            const int blocks = 1 << t, h = 128 >> t;
            for (int b = 0; b < blocks; ++b) {
                const int k0 = rev[b] >> (8-t);
                U w = powmod(r, U(1 + 4*k0)*h, p);
                roots[0][blocks+b] = m.in(w);
                roots[1][blocks+b] = m.in(powmod(w, p-2, p));
            }
        }
        const U inv17 = powmod(17, p-2, p);
        for (int a = 1; a <= 16; ++a) {
            for (int k = 0; k < 16; ++k) {
                fw[a-1][k] = m.in(powmod(eta, a*k, p));
                // In the 17-point inverse subtract the coefficient of W^16,
                // eliminating the omitted evaluation at 1 via Phi_17(W).
                U delta = m.sub(powmod(eta, (17-k)*a, p), powmod(eta, a, p));
                iw[k][a-1] = m.in(mulmod(inv17, delta, p));
            }
        }
    }

    void forward(Vec& v) const {
        require(v.size() == words, "GLNT: coefficient length");
        wi<false>(v.data());
        xy(v, false);
    }
    void inverse(Vec& v) const {
        require(v.size() == words, "GLNT: evaluation length");
        xy(v, true);
        wi<true>(v.data());
    }

    // Plane 2*(a-1)+s is evaluation at W = eta^a, i = (-1)^s I.
    // Both X and Y use roots r^((-1)^s (1+4*k)) in NATURAL order.
    // Plane 31-lane therefore inverts W,i,X,Y without moving x or y.
    void xy(Vec& v, bool inv) const {
        require(v.size() == words, "GLNT: XY length");
        Vec tmp(plane);
        for (int lane = 0; lane < 32; ++lane) {
            U* ptr = v.data() + lane*plane;
            const U* tw = roots[(lane & 1) ^ int(inv)];
            if (inv) {
                permute(tmp.data(), ptr);
                axis<true>(tmp.data(), dim, tw);
                for (int x = 0; x < dim; ++x)
                    axis<true>(tmp.data() + x*dim, 1, tw);
                for (int j = 0; j < plane; ++j) ptr[j] = m.mul(tmp[j], scale_m);
            } else {
                for (int x = 0; x < dim; ++x)
                    axis<false>(ptr + x*dim, 1, tw);
                axis<false>(ptr, dim, tw);
                permute(tmp.data(), ptr);
                std::copy_n(tmp.data(), plane, ptr);
            }
        }
    }

private:
    static constexpr int dim = 256, plane = dim*dim, words = 32*plane;
    U i_m, half_m, half_over_i_m, scale_m;
    U roots[2][dim]{}, fw[16][16]{}, iw[16][16]{};
    int rev[dim]{};

    void permute(U* dst, const U* src) const {
        for (int x = 0; x < dim; ++x) {
            const U* row = src + rev[x]*dim;
            for (int y = 0; y < dim; ++y) dst[x*dim+y] = row[rev[y]];
        }
    }

    // Contiguous butterflies. width=1 transforms one Y row. width=256
    // handles every X column of a plane in the same loop.
    template<bool inv>
    void axis(U* ptr, int width, const U* tw) const {
        for (int step = 0; step < 8; ++step) {
            const int t = inv ? 7-step : step;
            const int blocks = 1 << t, span = (128 >> t) * width;
            for (int b = 0; b < blocks; ++b) {
                U* lo = ptr + 2*b*span;
                U* hi = lo + span;
                const U w = tw[blocks+b];
                for (int j = 0; j < span; ++j) {
                    const U x = lo[j], y = hi[j];
                    if constexpr (inv) {
                        lo[j] = m.add(x, y);
                        hi[j] = m.mul(m.sub(x, y), w);
                    } else {
                        const U z = m.mul(y, w);
                        lo[j] = m.add(x, z);
                        hi[j] = m.sub(x, z);
                    }
                }
            }
        }
    }

    // Coefficient plane 2*w+im, w=0..15, im=0 (real) or 1 (imaginary).
    // Stage all 32 source slices before overwriting any of them.
    template<bool inv>
    void wi(U* ptr) const {
        constexpr int tile = 64;
        alignas(64) U buf[32][tile];
        for (int off = 0; off < plane; off += tile) {
            for (int k = 0; k < 16; ++k) {
                const U* x = ptr + 2*k*plane + off;
                const U* y = x + plane;
                for (int j = 0; j < tile; ++j) {
                    if constexpr (inv) {
                        buf[2*k][j] = m.mul(half_m, m.add(x[j], y[j]));
                        buf[2*k+1][j] = m.mul(half_over_i_m, m.sub(x[j], y[j]));
                    } else {
                        buf[2*k][j] = x[j];
                        buf[2*k+1][j] = y[j];
                    }
                }
            }
            for (int row = 0; row < 16; ++row) {
                const U* weights = inv ? iw[row] : fw[row];
                U* a = ptr + 2*row*plane + off;
                U* b = a + plane;
                for (int j = 0; j < tile; ++j) {
                    Wide re = 0, im = 0;
                    // Per dot product t <= 16*(p-1)^2 < 2^64*p for p<2^60.
                    // One REDC therefore suffices and t + m'*p fits in 128 bits.
                    for (int k = 0; k < 16; ++k) {
                        const Wide w = weights[k];
                        re += w * buf[2*k][j];
                        im += w * buf[2*k+1][j];
                    }
                    const U x = m.reduce(re), y = m.reduce(im);
                    if constexpr (inv) {
                        a[j] = x;
                        b[j] = y;
                    } else {
                        const U z = m.mul(y, i_m);
                        a[j] = m.add(x, z);
                        b[j] = m.sub(x, z);
                    }
                }
            }
        }
    }
};
